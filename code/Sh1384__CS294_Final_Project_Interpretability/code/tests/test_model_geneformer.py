"""Unit tests for the Geneformer wrapper:
    PYTHONPATH=src python -m pytest tests/test_model_geneformer.py -q
"""
import numpy as np
import pytest
import scipy.sparse as sp
import torch

from scsteer.models import MODELS_ROOT, add_vector, load_model

pytestmark = pytest.mark.skipif(
    not (MODELS_ROOT / "geneformer" / "token_dictionary_gc104M.pkl").exists(), reason="Geneformer files missing"
)
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


@pytest.fixture(scope="module")
def m():
    return load_model("geneformer", device=DEVICE)


@pytest.fixture(scope="module")
def data(m):
    rng = np.random.default_rng(0)
    genes = list(rng.choice(m.gene_names, 2000, replace=False)) + ["NOT_A_GENE_1"]
    lam = rng.gamma(0.3, 1.0, size=(8, len(genes))) * rng.uniform(0.03, 0.6, size=(8, 1))
    return sp.csr_matrix(rng.poisson(lam).astype(np.float32)), genes


def test_load(m):
    assert m.load_report["missing_keys"] == [] and m.load_report["unexpected_keys"] == []
    assert m.n_layers == m.model.config.num_hidden_layers and m.d_model == m.model.config.hidden_size
    assert not m.model.training and not any(p.requires_grad for p in m.model.parameters())


def test_tokenize_rank_order(m, data):
    X, genes = data
    b = m.tokenize(X, genes, max_len=4096)
    assert b["padding_mask"].any()
    Xd = X.toarray()
    for i in range(X.shape[0]):
        keep = ~b["padding_mask"][i]
        ids = b["gene_ids"][i][keep].tolist()
        assert ids[0] == m.cls_id and ids[-1] == m.eos_id and len(set(ids)) == len(ids)
        v = b["values"][i][keep][1:-1].cpu().numpy()
        assert (np.diff(v) <= 1e-6).all() and (v > 0).all()
        cols = b["gene_cols"][i][keep][1:-1].cpu().numpy()
        assert (Xd[i, cols] > 0).all()
    assert m.tokenize(X, genes, max_len=50)["gene_ids"].shape[1] <= 50


def test_matches_hf_forward(m, data):
    X, genes = data
    b = m.tokenize(X, genes, max_len=4096)
    layers = list(range(m.n_layers))
    out = m.forward(b, capture_layers=layers)
    with torch.no_grad():
        ref = m.model(input_ids=b["gene_ids"], attention_mask=(~b["padding_mask"]).long(),
                      output_hidden_states=True)
    keep = ~b["padding_mask"]
    for l in layers:
        d = (out["acts"][l][keep] - ref.hidden_states[l + 1][keep]).abs().max()
        assert d < 2e-3, (l, d)
    lp = torch.log_softmax(ref.logits.float(), -1).gather(-1, b["gene_ids"][..., None]).squeeze(-1)
    assert torch.allclose(out["expr"][keep], lp[keep], atol=2e-3)


def test_steering(m, data):
    X, genes = data
    b = m.tokenize(X, genes, max_len=4096)
    layers = list(range(m.n_layers))
    a = m.forward(b, capture_layers=layers)
    n = []
    s = m.forward(b, capture_layers=layers, steer={l: (lambda h, pad: (n.append(1), h)[1]) for l in layers})
    assert len(n) == m.n_layers
    assert torch.equal(a["cell_emb"], s["cell_emb"]) and torch.equal(a["expr"], s["expr"])
    assert all(torch.equal(a["acts"][l], s["acts"][l]) for l in layers)
    k = 7
    vec = torch.randn(m.d_model, generator=torch.Generator().manual_seed(0))
    s = m.forward(b, capture_layers=layers, steer={k: add_vector(vec, 3.0)})
    for l in layers:
        assert torch.equal(a["acts"][l], s["acts"][l]) == (l < k)
    assert not torch.equal(a["cell_emb"], s["cell_emb"])


def test_padding_invariance_and_extract(m, data):
    X, genes = data
    r = m.extract(X, genes, layers=[0, m.n_layers - 1], batch_size=3, pool="both", max_len=4096,
                  expr_genes=genes[:50])
    assert np.allclose(r["cell_emb"], r["acts_cls"][m.n_layers - 1])
    one = m.forward(m.tokenize(X[2:3], genes, max_len=4096))["cell_emb"][0].cpu().numpy()
    assert np.allclose(one, r["cell_emb"][2], atol=2e-3)
    assert r["expr"].shape == (X.shape[0], 50) and "pred_query" not in r
    with pytest.raises(NotImplementedError):
        m.tokenize(X, genes, query_genes=[genes[0]])
