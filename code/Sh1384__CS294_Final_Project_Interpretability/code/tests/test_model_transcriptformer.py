"""Unit tests for the TranscriptFormer wrapper:
    PYTHONPATH=src python -m pytest tests/test_model_transcriptformer.py -q
"""
import numpy as np
import pytest
import scipy.sparse as sp
import torch

from scsteer.models import MODELS_ROOT, add_vector, load_model

TF = MODELS_ROOT / "transcriptformer"
pytestmark = pytest.mark.skipif(
    not ((TF / "tf_sapiens" / "model_weights.pt").exists() and (TF / "symbol2ensembl.tsv").exists()),
    reason="TranscriptFormer files missing",
)
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


@pytest.fixture(scope="module")
def m():
    return load_model("transcriptformer", device=DEVICE)


@pytest.fixture(scope="module")
def data(m):
    rng = np.random.default_rng(0)
    genes = list(rng.choice(m.gene_names, 1500, replace=False))
    ok = m._gene_map(genes) >= 0  # drop symbols that alias an Ensembl id already present
    genes = [g for g, o in zip(genes, ok) if o] + ["NOT_A_GENE_1"]
    lam = rng.gamma(0.3, 1.0, size=(8, len(genes))) * rng.uniform(0.3, 0.9, size=(8, 1))
    X = rng.poisson(lam).astype(np.float32)
    X[0, :5] = 100  # exercises count clipping
    return sp.csr_matrix(X), genes


def test_load(m):
    assert m.load_report["missing_keys"] == [] and m.load_report["unexpected_keys"] == []
    assert m.n_layers == 12 and m.d_model == 2048 and m.seq_len == 2047
    assert not m.model.training and not any(p.requires_grad for p in m.model.parameters())
    assert m.vocab["[PAD]"] == m.pad_id and m.vocab["[START]"] == m.start_id
    # vocabulary order: gene rows of the checkpoint's frozen ESM-2 table follow the special tokens
    assert m.model.gene_embeddings.embedding.weight.shape[0] == len(m.vocab)


def test_tokenize(m, data):
    X, genes = data
    b = m.tokenize(X, genes)
    assert b["padding_mask"].any() and not b["padding_mask"][:, 0].any()
    Xd = X.toarray()
    for i in range(X.shape[0]):
        keep = ~b["padding_mask"][i]
        ids = b["gene_ids"][i][keep].tolist()
        assert ids[0] == m.start_id and len(set(ids)) == len(ids) and min(ids[1:]) >= m.n_special
        cols = b["gene_cols"][i][keep][1:].cpu().numpy()
        assert (np.diff(cols) > 0).all()  # column order, as upstream (no sorting by expression)
        assert set(cols) == set(np.nonzero(Xd[i, :-1])[0])  # every expressed in-vocab gene, nothing else
        v = b["values"][i][keep].cpu().numpy()
        assert v[0] == 1 and np.array_equal(v[1:], np.minimum(Xd[i, cols], 30))
    # truncation: deterministic per (seed, cell_offset), a subset of the expressed genes, "head" = first N
    s1, s2 = m.tokenize(X, genes, max_len=50), m.tokenize(X, genes, max_len=50)
    assert s1["gene_ids"].shape[1] == 50 and torch.equal(s1["gene_ids"], s2["gene_ids"])
    assert not torch.equal(s1["gene_ids"], m.tokenize(X, genes, max_len=50, cell_offset=7)["gene_ids"])
    m.truncate = "head"
    try:
        h = m.tokenize(X, genes, max_len=50)
    finally:
        m.truncate = "random"
    assert torch.equal(h["gene_ids"], b["gene_ids"][:, :50])
    assert m.tokenize(X, genes, max_len=10 ** 6)["gene_ids"].shape[1] <= m.seq_len


def test_causal_and_count_bias(m, data):
    """Autoregressive model: a position's residual must not depend on later genes; counts must matter."""
    X, genes = data
    b = m.tokenize(X, genes)
    L = m.n_layers - 1
    a = m.forward(b, capture_layers=[L], return_expr=False)["acts"][L]
    b2 = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in b.items()}
    j = 20
    b2["gene_ids"][:, j] = b["gene_ids"][0, 1]  # change the gene at position j (all rows have > 20 genes)
    a2 = m.forward(b2, capture_layers=[L], return_expr=False)["acts"][L]
    assert torch.allclose(a[:, :j], a2[:, :j], atol=1e-4) and not torch.allclose(a[:, j:], a2[:, j:], atol=1e-4)
    b3 = {k: (v.clone() if torch.is_tensor(v) else v) for k, v in b.items()}
    b3["values"][:, j] = 30.0
    a3 = m.forward(b3, capture_layers=[L], return_expr=False)["acts"][L]
    assert torch.allclose(a[:, :j], a3[:, :j], atol=1e-4) and not torch.allclose(a[:, j:], a3[:, j:], atol=1e-4)


def test_steering(m, data):
    X, genes = data
    b = m.tokenize(X, genes)
    layers = list(range(m.n_layers))
    a = m.forward(b, capture_layers=layers)
    n = []
    s = m.forward(b, capture_layers=layers, steer={l: (lambda h, pad: (n.append(h.shape), h)[1]) for l in layers})
    assert len(n) == m.n_layers and all(sh == tuple(a["acts"][0].shape) for sh in n)
    assert torch.equal(a["cell_emb"], s["cell_emb"]) and torch.equal(a["expr"], s["expr"])
    assert all(torch.equal(a["acts"][l], s["acts"][l]) for l in layers)
    k = 7
    vec = torch.randn(m.d_model, generator=torch.Generator().manual_seed(0))
    s = m.forward(b, capture_layers=layers, steer={k: add_vector(vec, 3.0)})
    for l in layers:
        assert torch.equal(a["acts"][l], s["acts"][l]) == (l < k)
    assert not torch.equal(a["cell_emb"], s["cell_emb"])
    # steering at the last layer shifts the pooled embedding by exactly (n_valid / denom) * vec
    # steering every valid token of the last layer shifts the mean-pooled embedding by exactly vec
    assert m.pool == "mean"
    s = m.forward(b, steer={m.n_layers - 1: add_vector(vec, 1.0)}, return_expr=False)
    assert torch.allclose(s["cell_emb"] - a["cell_emb"], vec.to(s["cell_emb"].device).expand_as(a["cell_emb"]), atol=1e-3)


def test_prefix_cache_equivalence(m, data):
    """The single-layer steering fast path (reuse of the unsteered block-k output for the same batch
    object) must give the same result as a full recomputation, and must never skip the steering fn."""
    X, genes = data
    b = m.tokenize(X, genes)
    vec = torch.randn(m.d_model, generator=torch.Generator().manual_seed(1))
    for k in (0, 5, m.n_layers - 1):
        m.cache_prefix = False
        ref = [m.forward(b, steer={k: add_vector(vec, al)}, return_expr=False, amp=True)["cell_emb"] for al in (1.0, 4.0)]
        m.cache_prefix = True
        m._prefix_cache = None
        calls = []

        def fn(h, pad, al=1.0):
            calls.append(al)
            return add_vector(vec, al)(h, pad)

        got = [m.forward(b, steer={k: (lambda h, pad, al=al: fn(h, pad, al))}, return_expr=False, amp=True)["cell_emb"]
               for al in (1.0, 4.0)]
        assert calls == [1.0, 4.0]
        assert all(torch.equal(r, g) for r, g in zip(ref, got)), k
        assert not torch.equal(got[0], got[1])
        # a different batch object, or a different layer, must not hit the cache
        b2 = m.tokenize(X[::-1], genes)
        o2 = m.forward(b2, steer={k: add_vector(vec, 1.0)}, return_expr=False, amp=True)["cell_emb"]
        assert torch.allclose(o2.flip(0), got[0], atol=2e-2) and m._prefix_cache[0] is b2
    m._prefix_cache = None


def test_padding_invariance_and_extract(m, data):
    X, genes = data
    r = m.extract(X, genes, layers=[0, m.n_layers - 1], batch_size=3, pool="both", max_len=2047,
                  expr_genes=genes[:50])
    one = m.forward(m.tokenize(X[2:3], genes))["cell_emb"][0].cpu().numpy()
    assert np.allclose(one, r["cell_emb"][2], atol=2e-3)
    # upstream pooling = sum over non-pad positions / 2047; "mean" pooling = mean over non-pad positions
    b = m.tokenize(X, genes)
    mean = m.forward(b, return_expr=False)["cell_emb"]
    m.pool = "upstream"
    try:
        up = m.forward(b, return_expr=False)["cell_emb"]
    finally:
        m.pool = "mean"
    nv = (~b["padding_mask"]).sum(1, keepdim=True).float()
    assert torch.allclose(up * m.seq_len / nv, mean, atol=1e-3)
    assert r["expr"].shape == (X.shape[0], 50) and "pred_query" not in r
    with pytest.raises(NotImplementedError):
        m.tokenize(X, genes, query_genes=[genes[0]])
