"""Tests for E02 components: CITE-seq simulator, multimodal data module,
modality-aware stem, looped backbone.  Run from the repo root:

    pytest experiments/E02_multimodal_looped/tests -q
"""
import sys
from pathlib import Path

import numpy as np
import pytest
import torch

EXP = Path(__file__).resolve().parents[1]
sys.path[:0] = [str(EXP.parents[1]), str(EXP)]

from mmlib import runlib as rl  # noqa: E402
from mmlib.citeseq_sim import ADTConfig, make_citeseq  # noqa: E402
from mmlib.mm_data import ADTBinner  # noqa: E402


@pytest.fixture(scope="module")
def sim():
    return make_citeseq(n_cells=600, n_genes=300, n_donors=6, seed=0)


@pytest.fixture(scope="module")
def dm():
    return rl.make_dm(seed=0, sim=dict(n_cells=600, n_genes=300, n_donors=6), mask_modality="both")


def test_simulator_shapes_and_calibration(sim):
    A = sim.obsm["adt"]
    assert A.shape == (600, 49)
    assert np.allclose(A, np.round(A)) and A.min() >= 0
    assert 1000 < np.median(A.sum(1)) < 2200          # calibrated to ~1,500
    cls = np.array(sim.uns["adt_meta"]["class"])
    assert np.percentile(A[:, cls == "isotype"], 99) < 10


def test_isotypes_carry_no_identity(sim):
    """Isotype controls must not differ between cell types beyond depth."""
    cls = np.array(sim.uns["adt_meta"]["class"])
    iso = sim.obsm["adt"][:, cls == "isotype"].sum(1)
    mk = sim.obsm["adt"][:, cls == "type_marker"]
    t = sim.obs["cell_type"].to_numpy()
    spread_iso = np.std([iso[t == x].mean() for x in np.unique(t)]) / (iso.mean() + 1e-9)
    spread_mk = np.std([mk[t == x, 0].mean() for x in np.unique(t)]) / (mk[:, 0].mean() + 1e-9)
    assert spread_mk > 3 * spread_iso


def test_switching_off_markers_removes_signal():
    """With marker fold-changes at 0, type differences shrink to what batch-
    confounded composition and depth leave (a small fraction of the signal)."""
    def spread(cfg):
        a = make_citeseq(cfg, n_cells=400, n_genes=200, n_donors=4, seed=1)
        L = np.log1p(a.obsm["adt"][:, 0])
        t = a.obs["cell_type"].to_numpy()
        return np.ptp([L[t == x].mean() for x in np.unique(t)])
    off = spread(ADTConfig(marker_log2_fc=0.0, lineage_log2_fc=0.0, weak_log2_fc=0.0))
    on = spread(ADTConfig())
    assert off < 0.2 * on


def test_binner_fit_once_and_range():
    b = ADTBinner(n_bins=21).fit(np.random.default_rng(0).poisson(5, (50, 4)))
    with pytest.raises(RuntimeError):
        b.fit(np.ones((5, 4)))
    out = b(np.array([0, 3, 50, 1000.0]))
    assert out.min() >= 1 and out.max() <= 21


def test_datamodule_tokens_and_masking(dm):
    batch = next(iter(dm.loader("train")))
    adt = batch.gene_ids >= dm.adt_base
    assert int(adt.sum(1).max()) == 49 and int(adt.sum(1).min()) == 49
    assert dm.vocab_size == dm.adt_base + 49
    assert (batch.mask_positions & adt).any() and (batch.mask_positions & ~adt & batch.pad_mask).any()
    # masked inputs are hidden, targets are not
    m = batch.mask_positions
    assert (batch.value_bins[m] == 0).all() and (batch.targets["value_bins"][m] > 0).all()
    clean = next(iter(dm.loader("train", masked=False)))
    assert not clean.mask_positions.any()


def test_mask_modality_adt_only():
    d = rl.make_dm(seed=0, sim=dict(n_cells=400, n_genes=200, n_donors=4), mask_modality="adt")
    b = next(iter(d.loader("train")))
    adt = b.gene_ids >= d.adt_base
    assert (b.mask_positions & adt).any() and not (b.mask_positions & ~adt).any()


def test_presence_stem_ignores_rna_values(dm):
    cfg = rl.model_cfg(dm, "std1", rna_values=False)
    m = rl.untrained(dm, cfg); m.eval()
    b = next(iter(dm.loader("val", masked=False)))
    x1 = m.stem(b)
    b2 = b.to("cpu"); vb = b2.value_bins.clone()
    rna = (b2.gene_ids < dm.adt_base) & b2.pad_mask
    vb[rna] = torch.randint(1, 22, (int(rna.sum()),))
    b2.value_bins = vb
    assert torch.allclose(x1, m.stem(b2))


def test_looped_backbone_params_and_loops(dm):
    std1 = rl.untrained(dm, rl.model_cfg(dm, "std1"))
    loop = rl.untrained(dm, rl.model_cfg(dm, "looped1x4"))
    assert rl.n_params(std1) == rl.n_params(loop)
    loop.eval()
    b = next(iter(dm.loader("val", masked=False)))
    z4 = loop.encode(b)
    loop.backbone.n_loops = 8
    z8 = loop.encode(b)
    assert z4.shape == z8.shape and not torch.allclose(z4, z8)


def test_looped_backbone_permutation_equivariant(dm):
    loop = rl.untrained(dm, rl.model_cfg(dm, "looped1x4")); loop.eval()
    x = torch.randn(2, 10, 64)
    pm = torch.ones(2, 10, dtype=torch.bool)
    perm = torch.randperm(10)
    with torch.no_grad():
        y = loop.backbone(x, pm)
        yp = loop.backbone(x[:, perm], pm)
    assert torch.allclose(y[:, perm], yp, atol=1e-5)
