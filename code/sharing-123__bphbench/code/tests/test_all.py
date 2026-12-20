import io
import uuid

import numpy as np
import pandas as pd
import pytest
from fastapi.testclient import TestClient

from bphbench import BenchError, evaluate, reference_cells
from server.app import create_app


def toy(n=1200, seed=0):
    rng = np.random.default_rng(seed)
    label = rng.integers(0, 3, n)
    study = rng.integers(1, 6, n)
    X = rng.normal(size=(n, 8)) + np.eye(3, 8)[label] * 6
    meta = pd.DataFrame(dict(donor=[f"d{s}_{i % 3}" for i, s in enumerate(study)],
                             study=[f"S{s}" for s in study], label=[f"L{v}" for v in label]))
    return X, meta


def csv_bytes(X, meta):
    df = pd.concat([meta, pd.DataFrame(X, columns=[f"d{i}" for i in range(X.shape[1])])], axis=1)
    return df.to_csv(index=False).encode()


def test_separable_labels_score_high():
    r = evaluate(*toy())
    assert r["internal"]["macro_f1"] > 0.95 and r["external"]["macro_f1"] > 0.95
    assert 0 <= r["study_mixing"] <= 1


def test_ambiguous_cells_are_excluded():
    X, meta = toy()
    meta.loc[:99, "label"] = "ambiguous"
    assert evaluate(X, meta)["cells"] == 1100


@pytest.mark.parametrize("breaker", [
    lambda X, m: (X, m.drop(columns="donor")),
    lambda X, m: (X[:10], m),
    lambda X, m: (np.full_like(X, np.nan), m),
    lambda X, m: (X, m.assign(donor="one")),
])
def test_bad_input_is_rejected(breaker):
    with pytest.raises(BenchError):
        evaluate(*breaker(*toy()))


@pytest.fixture
def client(tmp_path):
    return TestClient(create_app(f"sqlite:///{tmp_path / 't.db'}"))


def test_reference_cells_follow_the_published_table():
    cells = reference_cells()
    assert len(cells) == 40354 and cells.donor.nunique() == 59
    assert {"cell_id", "donor", "study", "label"} <= set(cells.columns)


def test_detail_adds_map_and_confusion():
    r = evaluate(*toy(), detail=True)
    m = r["map"]
    assert len(m["x"]) == len(m["label"]) == len(m["correct"]) <= 3000
    assert sum(map(sum, r["confusion"]["counts"])) == r["external"]["cells"]
    assert len(m["donor"]) == len(m["confidence"]) == len(m["x"]) and max(m["confidence"]) <= 100
    assert sum(r["histogram"]["right"]) + sum(r["histogram"]["wrong"]) == r["external"]["cells"]
    assert abs(r["coverage"]["accuracy"][-1] - 1 + sum(r["histogram"]["wrong"]) / r["external"]["cells"]) < 1e-3
    assert "map" not in evaluate(*toy())


def test_baseline_is_scored_on_the_uploaded_cells(tmp_path, monkeypatch):
    from server import reference

    X, meta = toy()
    meta = meta.assign(cell_id=[f"c{i}" for i in range(len(meta))])
    np.savez(tmp_path / "ref.npz", cell_id=meta.cell_id.to_numpy(str), pca=np.asarray(X, "float16"))
    monkeypatch.setattr(reference, "FILE", tmp_path / "ref.npz")
    reference._table.cache_clear()
    reference._done.clear()
    half = meta.iloc[::2]
    got = reference.baseline(half)
    assert got["cells"] == evaluate(np.asarray(X)[::2], half)["cells"]
    assert reference.baseline(meta.assign(cell_id="x")) is None
    reference._table.cache_clear()


def test_health_and_workspace_isolation(client):
    assert client.get("/health").json()["status"] == "ok"
    a, b = {"X-Workspace": str(uuid.uuid4())}, {"X-Workspace": str(uuid.uuid4())}
    res = client.post("/api/evaluate", headers=a, files={"file": ("e.csv", io.BytesIO(csv_bytes(*toy())))})
    assert res.status_code == 200, res.text
    assert len(client.get("/api/runs", headers=a).json()) == 1
    assert client.get("/api/runs", headers=b).json() == []
    assert client.delete(f"/api/runs/{res.json()['id']}", headers=b).status_code == 404
    assert client.delete(f"/api/runs/{res.json()['id']}", headers=a).status_code == 200


@pytest.mark.parametrize("payload", [b"", b"\x00\x01binary", b"a,b\n1,2\n"])
def test_broken_upload_is_422(client, payload):
    h = {"X-Workspace": str(uuid.uuid4())}
    assert client.post("/api/evaluate", headers=h, files={"file": ("x.csv", payload)}).status_code == 422


def test_workspace_required(client):
    assert client.get("/api/runs").status_code == 400
