"""Unit tests for the UCE wrapper:
    PYTHONPATH=src python -m pytest tests/test_model_uce.py -q
"""
import numpy as np
import pytest
import scipy.sparse as sp
import torch

from scsteer.models import MODELS_ROOT, add_vector, load_model
from scsteer.models import uce_arch as A

UCE = MODELS_ROOT / "uce"
pytestmark = pytest.mark.skipif(
    not ((UCE / "assets" / "33l_8ep_1024t_1280.torch").exists() and (UCE / "human_vocab.tsv").exists()),
    reason="UCE files missing",
)
DEVICE = "cuda" if torch.cuda.is_available() else "cpu"


@pytest.fixture(scope="module")
def m():
    return load_model("uce", device=DEVICE)


@pytest.fixture(scope="module")
def data(m):
    rng = np.random.default_rng(0)
    genes = list(rng.choice(m.gene_names, 3000, replace=False)) + ["NOT_A_GENE_1"]
    lam = rng.gamma(0.3, 1.0, size=(8, len(genes))) * rng.uniform(0.2, 0.9, size=(8, 1))
    X = rng.poisson(lam).astype(np.float32)
    X[:, -1] = 50  # an out-of-vocabulary gene with high counts must never be sampled
    X[1, 40:] = 0  # a cell with very few expressed genes (few chromosomes -> shorter sentence -> padding)
    return sp.csr_matrix(X), genes


def test_load(m):
    assert m.load_report["missing_keys"] == [] and m.load_report["unexpected_keys"] == []
    assert m.n_layers == 33 and m.d_model == 1280 and m.has_cell_decoder
    assert not m.model.training and not any(p.requires_grad for p in m.model.parameters())
    assert tuple(m.model.pe_embedding.weight.shape) == (A.N_TOKENS, 5120)
    ids = m.gene_ids(["CD3E", "cd3e", "NOT_A_GENE_1"])
    assert ids[0] == ids[1] >= 4 and ids[2] == -1 and ids[0] < A.CHROM_TOKEN_OFFSET


def test_tokenize(m, data):
    X, genes = data
    b = m.tokenize(X, genes)
    Xd = X.toarray()
    ids, pad, spec, cols, vals = (b[k].cpu().numpy() for k in ("gene_ids", "padding_mask", "special_mask", "gene_cols", "values"))
    assert pad.any() and not pad[:, 0].any() and (ids[:, 0] == A.CLS_TOKEN_IDX).all()
    gmap = m._gene_map(genes)
    for i in range(X.shape[0]):
        n = int((~pad[i]).sum())
        assert not pad[i, :n].any() and pad[i, n:].all() and (ids[i, n:] == A.PAD_TOKEN_IDX).all()
        t, c = ids[i, :n], cols[i, :n]
        gene = ~spec[i, :n]
        assert gene.sum() == m.sample_size == 1024  # constant number of gene tokens
        assert ((t >= 4) & (t < A.CHROM_TOKEN_OFFSET))[gene].all() and spec[i, 0]
        assert (Xd[i, c[gene]] > 0).all() and (c[gene] != len(genes) - 1).all()  # only expressed, in-vocab genes
        assert np.array_equal(gmap[c[gene]], t[gene])
        assert np.allclose(vals[i, :n][gene], np.log1p(Xd[i, c[gene]])) and (vals[i, :n][~gene] == 0).all()
        # block structure: CLS, then [chrom token, genes of that chromosome sorted by start, close token]*
        opens = np.nonzero(t >= A.CHROM_TOKEN_OFFSET)[0]
        closes = np.nonzero(t == A.CHROM_TOKEN_RIGHT_IDX)[0]
        assert len(opens) == len(closes) and opens[0] == 1 and closes[-1] == n - 1
        assert n == 1 + 1024 + 2 * len(opens)
        assert len(set(t[opens])) == len(opens)  # each chromosome appears once
        for o, cl in zip(opens, closes):
            g = t[o + 1:cl]
            assert len(g) > 0 and (m._tok_chrom[g] == t[o] - A.CHROM_TOKEN_OFFSET).all()
            assert (np.diff(m._tok_start[g]) >= 0).all()
    # sampling with replacement proportional to log1p(count): a cell with 40 candidate genes repeats them
    g1 = ids[1][~spec[1] & ~pad[1]]
    assert len(set(g1)) <= 40 < len(g1)
    # deterministic per (seed, cell_offset + row), independent of batching
    b2 = m.tokenize(X, genes)
    assert all(torch.equal(b[k], b2[k]) for k in b)
    one = m.tokenize(X[3:4], genes, cell_offset=3)
    n3 = one["gene_ids"].shape[1]
    assert torch.equal(one["gene_ids"][0], b["gene_ids"][3, :n3]) and b["padding_mask"][3, n3:].all()
    assert not torch.equal(m.tokenize(X, genes, seed=1)["gene_ids"], b["gene_ids"])
    assert not torch.equal(m.tokenize(X, genes, cell_offset=7)["gene_ids"], b["gene_ids"])
    with pytest.raises(NotImplementedError):
        m.tokenize(X, genes, query_genes=[genes[0]])


def test_sampling_distribution(m, data):
    """Empirical gene frequencies over many seeds follow log1p(count) / sum."""
    X, genes = data
    Xd = X.toarray()[0]
    gmap = m._gene_map(genes)
    w = np.where(gmap >= 0, np.log1p(Xd), 0.0)
    w = w / w.sum()
    cnt = np.zeros(len(genes))
    for s in range(40):
        b = m.tokenize(X[0:1], genes, seed=s)
        c = b["gene_cols"][0].cpu().numpy()
        np.add.at(cnt, c[c >= 0], 1)
    f = cnt / cnt.sum()
    assert np.corrcoef(f, w)[0, 1] > 0.97 and (cnt[w == 0] == 0).all()


def test_steering(m, data):
    X, genes = data
    b = m.tokenize(X, genes)
    layers = list(range(m.n_layers))
    a = m.forward(b, capture_layers=layers)
    n = []
    s = m.forward(b, capture_layers=layers, steer={l: (lambda h, pad: (n.append(h.shape), h)[1]) for l in layers})
    assert len(n) == m.n_layers and all(sh == tuple(a["acts"][0].shape) for sh in n)
    assert torch.equal(a["cell_emb"], s["cell_emb"])
    assert all(torch.equal(a["acts"][l], s["acts"][l]) for l in layers)
    assert torch.allclose(a["cell_emb"].norm(dim=1), torch.ones(len(a["cell_emb"]), device=a["cell_emb"].device), atol=1e-5)
    k = 16
    vec = torch.randn(m.d_model, generator=torch.Generator().manual_seed(0))
    vec = vec / vec.norm() * a["acts"][k][~b["padding_mask"]].norm(dim=-1).mean().cpu()
    s = m.forward(b, capture_layers=layers, steer={k: add_vector(vec, 1.0)})
    for l in layers:
        assert torch.equal(a["acts"][l], s["acts"][l]) == (l < k)
    assert not torch.allclose(a["cell_emb"], s["cell_emb"], atol=1e-3)
    # steering changes the direction of the embedding, never its norm
    assert torch.allclose(s["cell_emb"].norm(dim=1), torch.ones(len(a["cell_emb"]), device=a["cell_emb"].device), atol=1e-5)
    # padded positions are never steered
    d = (a["acts"][k] - s["acts"][k]).abs().amax(-1)
    assert (d[b["padding_mask"]] == 0).all() and (d[~b["padding_mask"]] > 0).all()


def test_prefix_cache_equivalence(m, data):
    """The single-layer steering fast path (reuse of the unsteered block-k output for the same batch
    object) must give the same result as a full recomputation, and must never skip the steering fn."""
    X, genes = data
    b = m.tokenize(X, genes)
    vec = 20 * torch.randn(m.d_model, generator=torch.Generator().manual_seed(1))
    for k in (0, 16, m.n_layers - 1):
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
        b2 = m.tokenize(X[::-1], genes)  # a different batch object must not hit the cache
        m.forward(b2, steer={k: add_vector(vec, 1.0)}, return_expr=False, amp=True)
        assert m._prefix_cache[0] is b2
    m._prefix_cache = None


def test_padding_invariance_and_extract(m, data):
    X, genes = data
    b = m.tokenize(X, genes)
    full = m.forward(b)["cell_emb"]
    # default pad_mode="masked": a cell's embedding does not depend on how much padding its batch adds
    for i in (1, 3):
        one = m.forward(m.tokenize(X[i:i + 1], genes, cell_offset=i))["cell_emb"][0]
        assert torch.allclose(one, full[i], atol=2e-4)
    # pad_mode="upstream" (padded keys attended with a +1 logit bias): identical for unpadded rows only
    m.pad_mode = "upstream"
    try:
        up = m.forward(b)["cell_emb"]
    finally:
        m.pad_mode = "masked"
    longest = int((~b["padding_mask"]).sum(1).argmax())
    assert torch.allclose(up[longest], full[longest], atol=2e-4)
    assert not torch.allclose(up[1], full[1], atol=2e-4)
    r = m.extract(X, genes, layers=[0, m.n_layers - 1], batch_size=3, pool="both")
    assert np.allclose(r["cell_emb"], full.cpu().numpy(), atol=2e-4)
    # mean pooling covers gene tokens only (CLS and chromosome markers excluded)
    L = m.n_layers - 1
    h = m.forward(b, capture_layers=[L])["acts"][L]
    w = (~b["padding_mask"] & ~b["special_mask"]).unsqueeze(-1).float()
    assert np.allclose(r["acts_mean"][L], ((h * w).sum(1) / w.sum(1)).cpu().numpy(), atol=2e-3)
