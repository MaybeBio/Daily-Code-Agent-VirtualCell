"""CPU tests of the TabICLv2 and Kumo-Tabular predictors; skipped without ``tabicl`` / ``structured-data-models``.

Small randomly initialised models stand in for the released weights, so nothing is downloaded.
"""
import json
import math

import numpy as np
import pytest
import torch


@pytest.fixture(autouse=True)
def _few_threads():
    threads = torch.get_num_threads()  # tiny models: more threads only add contention
    torch.set_num_threads(min(threads, 4))
    yield
    torch.set_num_threads(threads)


def _task(classes=3, per_class=4, query=7, features=12, seed=0):
    rng = np.random.default_rng(seed)
    centers = 2.0 * rng.normal(size=(classes, features))
    support_codes = np.repeat(np.arange(classes), per_class)
    query_codes = rng.integers(0, classes, size=query)
    support_x = np.abs(centers[support_codes] + rng.normal(size=(support_codes.size, features))).astype(np.float32)
    query_x = np.abs(centers[query_codes] + rng.normal(size=(query, features))).astype(np.float32)
    return support_x, np.array([f"c{k}" for k in support_codes]), query_x


@pytest.fixture(scope="module")
def tabicl_checkpoint(tmp_path_factory):
    pytest.importorskip("tabicl")
    from tabicl._model.tabicl import TabICL

    config = dict(max_classes=10, embed_dim=16, col_num_blocks=1, col_nhead=2, col_num_inds=8, row_num_blocks=1,
                  row_nhead=2, row_num_cls=2, icl_num_blocks=1, icl_nhead=2)
    torch.manual_seed(0)
    path = tmp_path_factory.mktemp("tabicl") / "tiny.ckpt"
    torch.save({"config": config, "state_dict": TabICL(**config).state_dict()}, path)
    return path


@pytest.fixture(scope="module")
def kumo_checkpoint(tmp_path_factory):
    sdm = pytest.importorskip("sdm")
    torch.manual_seed(0)
    model = sdm.models.KumoTabular(task="classification", size="small", pretrained=False, device="cpu")
    path = tmp_path_factory.mktemp("kumo") / "small.pt"
    torch.save(model.models["classification"].state_dict(), path)
    return path


def test_tabicl_matches_the_package_classifier(tabicl_checkpoint):
    from tabicl import TabICLClassifier

    from scpfn.adapt.tabicl import TabICLPredictor

    support_x, support_y, query_x = _task()
    predictor = TabICLPredictor(tabicl_checkpoint, device="cpu", query_chunk=3)
    proba = predictor.predict_proba(support_x, support_y, query_x)
    assert proba.shape == (len(query_x), 3) and proba.dtype == np.float64
    np.testing.assert_allclose(proba.sum(axis=1), 1.0, atol=1e-5)
    assert predictor.classes_.tolist() == ["c0", "c1", "c2"]
    # the paper's estimator: package defaults, fp32 on CPU, labels as codes of the sorted classes, chunked queries
    reference = TabICLClassifier(model_path=str(tabicl_checkpoint), allow_auto_download=False, device="cpu",
                                 use_amp=False, use_fa3=False)
    reference.fit(support_x, np.unique(support_y, return_inverse=True)[1])
    expected = np.concatenate([reference.predict_proba(query_x[i:i + 3]) for i in range(0, len(query_x), 3)])
    np.testing.assert_array_equal(proba, expected.astype(np.float64))
    assert (predictor.predict(support_x, support_y, query_x) == predictor.classes_[proba.argmax(axis=1)]).all()
    numeric = np.array([10 * int(label[1:]) for label in support_y])  # same order, other label type
    np.testing.assert_array_equal(predictor.predict_proba(support_x, numeric, query_x), proba)


def test_tabicl_through_the_evaluator(tabicl_checkpoint):
    pytest.importorskip("scipy")
    pytest.importorskip("pandas")
    from scpfn.evaluate import MODEL_KINDS

    rng = np.random.default_rng(1)
    support = rng.poisson(rng.gamma(1.0, 2.0, size=(1, 300)), size=(6, 300)).astype(np.float32)
    query = rng.poisson(rng.gamma(1.0, 2.0, size=(1, 300)), size=(5, 300)).astype(np.float32)
    model = MODEL_KINDS["tabicl"](weights=tabicl_checkpoint, device="cpu")
    labels = np.array(["b", "a", "b", "a", "c", "c"], dtype=object)
    prediction = model.predict(support, labels, query, "counts")
    assert prediction.shape == (5,) and set(prediction) <= {"a", "b", "c"}
    other = np.array(["y", "x", "y", "x", "y", "x"], dtype=object)  # the next task has other classes
    assert set(model.predict(support, other, query, "counts")) <= {"x", "y"}


def test_tabicl_refuses_bf16(tabicl_checkpoint):
    from scpfn.adapt.tabicl import TabICLPredictor

    with pytest.raises(RuntimeError):
        TabICLPredictor(tabicl_checkpoint, device="cpu", use_amp=True).predict_proba(*_task())
    with torch.autocast("cpu", dtype=torch.bfloat16), pytest.raises(RuntimeError):
        TabICLPredictor(tabicl_checkpoint, device="cpu").predict_proba(*_task())


def test_kumo_predictor(kumo_checkpoint):
    import sdm

    from scpfn.adapt.kumo import KumoPredictor

    support_x, support_y, query_x = _task()
    predictor = KumoPredictor(str(kumo_checkpoint), device="cpu", query_chunk=4, num_estimators=1)  # CPU time
    two = np.where(support_y == "c2", "c1", support_y)  # a fresh predictor, then another class set
    assert set(predictor.predict(support_x, np.char.replace(two, "c", "k"), query_x)) <= {"k0", "k1"}
    proba = predictor.predict_proba(support_x, support_y, query_x)
    assert proba.shape == (len(query_x), 3) and proba.dtype == np.float64
    np.testing.assert_allclose(proba.sum(axis=1), 1.0, atol=1e-5)
    assert predictor.classes_.tolist() == ["c0", "c1", "c2"]
    assert (predictor.predict(support_x, support_y, query_x) == predictor.classes_[proba.argmax(axis=1)]).all()
    numeric = np.array([10 * int(label[1:]) for label in support_y])
    np.testing.assert_array_equal(predictor.predict_proba(support_x, numeric, query_x), proba)
    # the paper's call: strict assigning load, sorted-label codes, fresh generator seeded 0 per query chunk
    model = sdm.models.KumoTabular(task="classification", size="small", pretrained=False, device="cpu")
    model.models["classification"].load_state_dict(torch.load(kumo_checkpoint, weights_only=True), strict=True,
                                                   assign=True)
    codes = torch.from_numpy(np.unique(support_y, return_inverse=True)[1].astype(np.int64)).unsqueeze(-1)
    out = model(x_context=torch.from_numpy(support_x), y_context=codes, x_query=torch.from_numpy(query_x[:4]),
                num_estimators=1, generator=torch.Generator("cpu").manual_seed(0))
    columns = [str(name) for name in out.columns["numerical"]]
    first = out.numerical[..., [columns.index(str(k)) for k in range(3)]].float().numpy()
    np.testing.assert_array_equal(proba[:4], first.astype(np.float64))


def test_kumo_reads_the_size_and_refuses_bf16(kumo_checkpoint, tmp_path):
    from scpfn.adapt.kumo import KumoPredictor

    predictor = KumoPredictor(kumo_checkpoint, device="cpu")
    assert (predictor.size, predictor.num_estimators, predictor.deterministic) == ("small", 8, False)
    with torch.autocast("cpu", dtype=torch.bfloat16), pytest.raises(RuntimeError):
        predictor.predict_proba(*_task())
    torch.save({"weight": torch.zeros(3)}, tmp_path / "other.pt")
    with pytest.raises(ValueError):
        KumoPredictor(tmp_path / "other.pt", device="cpu")


# ------------------------------------------------------------------------------------------------ continued training


def test_c2b_plan_law(monkeypatch):
    pytest.importorskip("pyscprior")
    from pyscprior.tasks import MAX_ELEMENTS
    from scpfn.adapt.stream import CellStream

    monkeypatch.setattr("pyscprior.load_prior", lambda path: {})  # no prior file is needed for the plans
    stream = CellStream({"prior": "unused.yaml", "task_stream_seed": 61301, "root_start": 61300000,
                         "curriculum_offset": 10000})
    plans = [stream.plan(i) for i in range(12)]
    for start in range(0, 12, 3):  # support budgets in exact thirds of every consecutive triple
        assert sorted(p.spec.support_budget for p in plans[start:start + 3]) == [1, 10, 100]
    for p in plans:
        s = p.spec
        assert s.target_num_genes <= s.requested_panel_genes
        assert s.target_num_classes * (s.support_budget + 32) * s.target_num_genes <= MAX_ELEMENTS
        assert p.view in ("hvg", "pca") and p.norm in ("none", "power") and p.members in (1, 2)
    assert [p.spec.dataset_index for p in plans[:4]] == [0, 1, 2, 3]  # four datasets round robin
    assert plans == [stream.plan(i) for i in range(12)]


def test_support_views_and_tables():
    pytest.importorskip("scipy")
    pytest.importorskip("tabicl")
    from scpfn.adapt.stream import support_views, tabicl_tables

    rng = np.random.default_rng(0)
    support = rng.poisson(rng.gamma(1.0, 2.0, size=(1, 300)), size=(6, 300)).astype(np.float32)
    query = rng.poisson(rng.gamma(1.0, 2.0, size=(1, 300)), size=(5, 300)).astype(np.float32)
    xs, xq = support_views(support, query, "hvg")
    assert xs.dtype == np.float32 and xs.shape[0] == 6 and xq.shape == (5, xs.shape[1])
    ps, pq = support_views(support, query, "pca")
    assert ps.shape == (6, 5) and pq.shape == (5, 5)  # min(100, support - 1, genes) components
    np.testing.assert_allclose(ps.mean(axis=0), 0.0, atol=1e-4)  # centred on the support cells
    ys, yq = np.array([0, 1, 2, 0, 1, 2]), np.array([2, 1, 0, 0, 1])
    x, y_support, y_query = tabicl_tables(xs, ys, xq, yq, "power", 2, seed=7)
    assert x.shape[:2] == (2, 11) and y_support.shape == (2, 6) and y_query.shape == (2, 5)
    for member in range(2):  # one cyclic class shift per member, applied to support and query alike
        shift = (y_support[member][0] - ys[0]) % 3
        assert ((ys + shift) % 3 == y_support[member]).all() and ((yq + shift) % 3 == y_query[member]).all()


def test_prior_chunk_is_deterministic():
    pytest.importorskip("tabicl")
    pytest.importorskip("pyscprior")
    from scpfn.adapt.stream import prior_chunk

    a, b = prior_chunk(0, 71301), prior_chunk(0, 71301)
    assert [t.index for t in a] == list(range(16))
    for x, y in zip(a, b):
        assert x.valid == y.valid
        if x.valid:
            np.testing.assert_array_equal(x.xs, y.xs)
            np.testing.assert_array_equal(x.yq, y.yq)
            assert x.xs.shape[0] == x.ys.shape[0] and x.xq.shape[0] == x.yq.shape[0]
    generic = prior_chunk(1, 72501, generic=True)
    assert generic[0].index == 16 and {t.members for t in generic} <= {1, 2}


def test_train_tabular_tabicl_tiny(tabicl_checkpoint, tmp_path, monkeypatch):
    from scpfn.adapt import stream as stream_module
    from scpfn.adapt import train as train_module
    from scpfn.adapt.tabicl import TabICLPredictor

    rng = np.random.default_rng(0)

    def table(kind, index):
        xs, xq = rng.normal(size=(6, 5)).astype(np.float32), rng.normal(size=(4, 5)).astype(np.float32)
        ys, yq = np.array([0, 1, 2, 0, 1, 2]), np.array([0, 1, 2, 1])
        t = stream_module.Table(kind, index, True, None, xs, ys, xq, yq, members=1, seed=index)
        if kind == "cellular":
            t.tabicl = stream_module.tabicl_tables(xs, ys, xq, yq, "none", 1, index)
        return t

    class Synthetic:  # stands in for the simulator-backed producer
        def __init__(self, *args, **kwargs):
            pass

        def __enter__(self):
            return self

        def __exit__(self, *exc):
            pass

        def stream(self, start):
            return (table("cellular", i) for i in range(start, 10**6))

        def replay(self, start):
            return (table("replay", i) for i in range(start, 10**6))
    monkeypatch.setattr(train_module, "Producer", Synthetic)
    config = {"kind": "tabicl", "output": str(tmp_path / "run"), "device": "cpu",
              "model": {"weights": str(tabicl_checkpoint)}, "stream": {"kind": "cellular", "num_tasks": 64},
              "replay": {"seed": 71301}, "optimization": {"lr": 1e-3, "seed": 42}, "milestones": [16]}
    out = train_module.train_tabular(config, max_updates=1)
    rows = [json.loads(line) for line in (out / "training.jsonl").read_text().splitlines()]
    assert len(rows) == 1 and rows[0]["update"] == 1 and math.isfinite(rows[0]["loss_cellular"])
    assert rows[0]["lr"] == pytest.approx(1e-3 * 1 / 1)  # warm-up: max(1, ceil(0.05 x 4)) = 1 update
    milestone = out / "checkpoints" / "tabicl_cpt_ep000016.ckpt"
    proba = TabICLPredictor(milestone, device="cpu").predict_proba(*_task())  # a TabICLClassifier checkpoint
    assert proba.shape == (7, 3)
    train_module.train_tabular(config, resume=out / "recovery.pt", max_updates=1)  # resumes at update 2
    assert [json.loads(line)["update"] for line in (out / "training.jsonl").read_text().splitlines()] == [1, 2]
