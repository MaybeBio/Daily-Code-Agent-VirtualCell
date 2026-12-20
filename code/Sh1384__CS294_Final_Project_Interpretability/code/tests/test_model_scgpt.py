"""Unit tests for the scGPT wrapper. Run on CPU or GPU:
    PYTHONPATH=src python -m pytest tests/test_model_scgpt.py -q
"""
import numpy as np
import pytest
import scipy.sparse as sp
import torch
from torch import nn

from scsteer.models import MODELS_ROOT, add_vector, load_model

pytestmark = pytest.mark.skipif(
    not (MODELS_ROOT / "scgpt_human" / "best_model.pt").exists(), reason="scGPT weights missing"
)
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


@pytest.fixture(scope="module")
def m():
    return load_model("scgpt", device=DEVICE)


@pytest.fixture(scope="module")
def data(m):
    rng = np.random.default_rng(0)
    genes = list(rng.choice(m.gene_names, 3000, replace=False)) + ["NOT_A_GENE_1", "NOT_A_GENE_2"]
    lam = rng.gamma(0.3, 1.0, size=(12, len(genes))) * rng.uniform(0.03, 1.5, size=(12, 1))
    X = sp.csr_matrix(rng.poisson(lam).astype(np.float32))
    return X, genes


def test_load_strict(m):
    assert m.load_report["missing_keys"] == [] and m.load_report["unexpected_keys"] == []
    assert m.n_layers == 12 and m.d_model == 512
    assert len(m.gene_names) == len(m.vocab) - 3
    assert not any(p.requires_grad for p in m.model.parameters()) and not m.model.training


def test_tokenize_basic(m, data):
    X, genes = data
    b = m.tokenize(X, genes, max_len=200, seed=0)
    B, L = b["gene_ids"].shape
    assert B == X.shape[0] and L <= 200
    assert (b["gene_ids"][:, 0] == m.cls_id).all()
    pad = b["padding_mask"]
    assert (b["values"][pad] == m.pad_value).all()
    v = b["values"][~pad & (b["gene_ids"] != m.cls_id)]
    assert v.min() >= 1 and v.max() <= m.n_bins - 1
    # every token is a distinct, expressed, in-vocab gene of that cell
    Xd = X.toarray()
    for i in range(B):
        cols = b["gene_cols"][i][~pad[i]][1:].cpu().numpy()
        assert len(set(cols)) == len(cols) and (Xd[i, cols] > 0).all()
        assert [m.vocab[genes[c]] for c in cols] == b["gene_ids"][i][~pad[i]][1:].tolist()
    # deterministic, and independent of batch composition given cell_offset
    b2 = m.tokenize(X, genes, max_len=200, seed=0)
    assert all(torch.equal(b[k], b2[k]) for k in b)
    b3 = m.tokenize(X[5:6], genes, max_len=200, seed=0, cell_offset=5)
    n = b3["gene_ids"].shape[1]
    assert torch.equal(b3["gene_ids"][0], b["gene_ids"][5, :n])
    assert torch.equal(b3["values"][0], b["values"][5, :n])
    b4 = m.tokenize(X, genes, max_len=200, seed=1)
    assert not torch.equal(b["gene_ids"], b4["gene_ids"]) or not torch.equal(b["values"], b4["values"])


def test_matches_torch_transformer_encoder(m, data):
    """Remap flash-attn keys (Wqkv -> in_proj) into a stock nn.TransformerEncoder and
    compare the final hidden states, including src_key_padding_mask handling."""
    X, genes = data
    b = m.tokenize(X, genes, max_len=4000, seed=0)
    assert b["padding_mask"].any()
    layer = nn.TransformerEncoderLayer(m.d_model, 8, 512, dropout=0.0, batch_first=True)
    ref = nn.TransformerEncoder(layer, m.n_layers, enable_nested_tensor=False)
    sd = {}
    for k, v in m.model.transformer_encoder.state_dict().items():
        k = k.replace("self_attn.Wqkv.weight", "self_attn.in_proj_weight")
        k = k.replace("self_attn.Wqkv.bias", "self_attn.in_proj_bias")
        sd[k] = v
    ref.load_state_dict(sd, strict=True)
    ref.eval().to(m.device)
    with torch.no_grad():
        h0 = m.model.embed(b["gene_ids"], b["values"])
        want = ref(h0, src_key_padding_mask=b["padding_mask"])
    out = m.forward(b, capture_layers=[m.n_layers - 1])
    got = out["acts"][m.n_layers - 1]
    keep = ~b["padding_mask"]
    assert torch.allclose(got[keep], want[keep], atol=2e-4, rtol=1e-4), (got[keep] - want[keep]).abs().max()
    assert torch.equal(out["cell_emb"], got[:, 0])


def test_identity_steer_bit_identical(m, data):
    X, genes = data
    b = m.tokenize(X, genes, max_len=150)
    layers = list(range(m.n_layers))
    a = m.forward(b, capture_layers=layers)
    calls = []

    def ident(h, pad):
        calls.append(h.shape)
        return h

    s = m.forward(b, capture_layers=layers, steer={l: ident for l in layers})
    assert len(calls) == m.n_layers
    for k in ("cell_emb", "expr", "cell_expr"):
        assert torch.equal(a[k], s[k])
    assert all(torch.equal(a["acts"][l], s["acts"][l]) for l in layers)


def test_steer_locality(m, data):
    X, genes = data
    b = m.tokenize(X, genes, max_len=150)
    layers = list(range(m.n_layers))
    k = 5
    vec = torch.randn(m.d_model, generator=torch.Generator().manual_seed(0))
    a = m.forward(b, capture_layers=layers)
    s = m.forward(b, capture_layers=layers, steer={k: add_vector(vec, alpha=2.0)})
    for l in layers:
        same = torch.equal(a["acts"][l], s["acts"][l])
        assert same == (l < k), l
    assert not torch.equal(a["cell_emb"], s["cell_emb"])
    assert not torch.equal(a["expr"], s["expr"])
    # steering output is exactly h + 2*vec at layer k on non-pad tokens
    d = (s["acts"][k] - a["acts"][k])[~b["padding_mask"]]
    assert torch.allclose(d, (2.0 * vec).to(d).expand_as(d), atol=1e-4)


def test_padding_invariance(m, data):
    X, genes = data
    full = m.forward(m.tokenize(X, genes, max_len=300))["cell_emb"]
    for i in (0, 7):
        one = m.forward(m.tokenize(X[i:i + 1], genes, max_len=300, cell_offset=i))["cell_emb"]
        assert torch.allclose(full[i], one[0], atol=2e-4, rtol=1e-4)


def test_query_genes(m, data):
    X, genes = data
    Xd = X.toarray()
    q = [genes[3], genes[10], "NOT_IN_VOCAB_X", genes[50], m.gene_names[0] if m.gene_names[0] not in genes else genes[60]]
    base = m.forward(m.tokenize(X, genes, max_len=150))
    outs = {}
    for mode in ("zero", "masked", "flag"):
        b = m.tokenize(X, genes, max_len=150, query_genes=q, query_mode=mode)
        nq = len(q)
        assert b["is_query"][:, -nq:].sum(1).eq(4).all() and not b["is_query"][:, :-nq].any()
        assert b["query_valid"].tolist() == [True, True, False, True, True]
        # no duplicated gene tokens
        for i in range(X.shape[0]):
            ids = b["gene_ids"][i][~b["padding_mask"][i]].tolist()
            assert len(ids) == len(set(ids))
        tgt = b["target_values"][:, -nq:].cpu().numpy()
        for j, g in enumerate(q):
            if g in genes and j != 2:
                assert ((tgt[:, j] > 0) == (Xd[:, genes.index(g)] > 0)).all()
        vq = b["values"][:, -nq:][:, b["query_valid"]]
        if mode == "zero":
            assert torch.equal(vq, b["target_values"][:, -nq:][:, b["query_valid"]])
        else:
            assert (vq == m.mask_value).all()
        outs[mode] = m.forward(b)
    r = m.extract(X, genes, layers=[3], batch_size=5, max_len=150, query_genes=q, query_mode="flag",
                  expr_genes=genes[:100])
    assert r["pred_query"].shape == (X.shape[0], len(q))
    assert np.isnan(r["pred_query"][:, 2]).all() and not np.isnan(r["pred_query"][:, [0, 1, 3, 4]]).any()
    assert r["expr"].shape == (X.shape[0], 100)
    exp = Xd[:, :100] > 0
    # panel genes are always present; other genes only when expressed (max_len not binding here?)
    seen = ~np.isnan(r["expr"])
    assert not (seen & ~exp)[:, [j for j in range(100) if genes[j] not in q]].any()
    assert np.allclose(r["query_target"][:, 0] > 0, Xd[:, 3] > 0)


def test_flag_mode_does_not_change_cell_emb(m, data):
    X, genes = data
    Xq = X.copy().tolil()
    q = [genes[3], genes[10], genes[50]]
    # make the panel genes unexpressed so that the ordinary block is identical
    for j in (3, 10, 50):
        Xq[:, j] = 0
    Xq = Xq.tocsr()
    base = m.extract(Xq, genes, layers=[4], max_len=4000)
    flag = m.extract(Xq, genes, layers=[4], max_len=4000, query_genes=q, query_mode="flag")
    zero = m.extract(Xq, genes, layers=[4], max_len=4000, query_genes=q, query_mode="zero")
    assert np.allclose(base["cell_emb"], flag["cell_emb"], atol=2e-4)
    assert np.allclose(base["acts"][4], flag["acts"][4], atol=2e-4)
    assert not np.allclose(base["cell_emb"], zero["cell_emb"], atol=2e-4)


def test_extract_batch_size_invariant_and_pool(m, data):
    X, genes = data
    a = m.extract(X, genes, layers=[0, 11], batch_size=4, pool="both", max_len=200)
    b = m.extract(X, genes, layers=[0, 11], batch_size=12, pool="both", max_len=200)
    for k in ("acts_cls", "acts_mean"):
        for l in (0, 11):
            assert a[k][l].shape == (X.shape[0], m.d_model)
            assert np.allclose(a[k][l], b[k][l], atol=3e-4)
    assert np.allclose(a["cell_emb"], a["acts_cls"][11])
    assert np.allclose(a["cell_emb"], b["cell_emb"], atol=3e-4)


def test_predict_from_cell_emb(m, data):
    X, genes = data
    b = m.tokenize(X, genes, max_len=150)
    out = m.forward(b)
    ids = b["gene_ids"][0, 1:20]
    p = m.predict_from_cell_emb(out["cell_emb"], ids)
    assert torch.allclose(p[0], out["cell_expr"][0, 1:20], atol=1e-4)
