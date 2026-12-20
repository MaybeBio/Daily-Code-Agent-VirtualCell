"""Tests for eppt.splits.build_perturbation_stratified_split + loader wiring."""

import numpy as np
import torch

from eppt.data import EPPTDataLoader, LoaderConfig, SplitConfig
from eppt.splits import build_perturbation_stratified_split


def _synthetic(n_perts=6, samples_per=2, ctypes=2, cells_per=60):
    rows = [
        (f"pert{p}", f"pert{p}_s{s}", f"ct{c}", f"bc_{p}_{s}_{c}_{i}")
        for p in range(n_perts)
        for s in range(samples_per)
        for c in range(ctypes)
        for i in range(cells_per)
    ]
    arr = np.array(rows, dtype="<U32")
    return arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]


def test_every_pert_in_all_splits_with_target_shares():
    pert, samp, ct, cid = _synthetic()
    labels = build_perturbation_stratified_split(pert, samp, ct, cid, seed=42)
    for p in np.unique(pert):
        mask = pert == p
        counts = np.array([(labels[mask] == s).sum() for s in ("train", "val", "test")])
        assert (counts > 0).all(), f"{p} missing from a split: {counts}"
        share = counts / counts.sum()
        assert np.allclose(share, (0.7, 0.15, 0.15), atol=0.05), f"{p}: {share}"


def test_subset_invariance():
    """Dropping whole strata (LODO-style) must not relabel remaining cells."""
    pert, samp, ct, cid = _synthetic()
    full = build_perturbation_stratified_split(pert, samp, ct, cid, seed=42)
    keep = pert != "pert0"  # hold out one perturbation entirely
    sub = build_perturbation_stratified_split(
        pert[keep], samp[keep], ct[keep], cid[keep], seed=42
    )
    assert np.array_equal(full[keep], sub)


def test_deterministic_and_seed_sensitive():
    pert, samp, ct, cid = _synthetic()
    a = build_perturbation_stratified_split(pert, samp, ct, cid, seed=42)
    b = build_perturbation_stratified_split(pert, samp, ct, cid, seed=42)
    c = build_perturbation_stratified_split(pert, samp, ct, cid, seed=7)
    assert np.array_equal(a, b)
    assert not np.array_equal(a, c)


def test_small_stratum_gets_one_cell_per_split():
    labels = build_perturbation_stratified_split(
        ["p"] * 3, ["s"] * 3, ["ct"] * 3, ["a", "b", "c"], seed=0
    )
    assert sorted(labels.tolist()) == ["test", "train", "val"]


def test_loader_honors_cell_split_labels():
    n = 60
    pert, samp, ct, cid = _synthetic(n_perts=2, samples_per=1, ctypes=1, cells_per=30)
    labels = build_perturbation_stratified_split(pert, samp, ct, cid, seed=42)
    cell_x = torch.randn(n, 8)
    cell_y = torch.randn(n, 5)
    perturb_idx = torch.zeros(n, dtype=torch.long)
    loader = EPPTDataLoader(
        cell_x,
        cell_y,
        perturb_idx,
        samp,
        SplitConfig(train_split=0.7, batch_size=16, seed=42),
        LoaderConfig(pin_mem=False, num_workers=0),
        cell_split_labels=labels,
    )
    assert np.array_equal(loader._sample_split, labels)
    assert len(loader.train_dataset) == int((labels == "train").sum())
    assert len(loader.val_dataset) == int((labels == "val").sum())
    assert len(loader.test_dataset) == int((labels == "test").sum())


def test_control_holdout_sequesters_block_to_test_only():
    rows = [
        ("CONTROL", f"ctrl_s{s}", f"ct{c}", f"cc_{s}_{c}_{i}")
        for s in range(2)
        for c in range(2)
        for i in range(50)
    ] + [
        ("drugA", "drugA_s0", f"ct{c}", f"dd_{c}_{i}")
        for c in range(2)
        for i in range(100)
    ]
    arr = np.array(rows, dtype="<U32")
    pert, samp, ct, cid = arr[:, 0], arr[:, 1], arr[:, 2], arr[:, 3]
    base = build_perturbation_stratified_split(pert, samp, ct, cid, seed=42)
    hold = build_perturbation_stratified_split(
        pert, samp, ct, cid, seed=42, control_value="CONTROL", control_test_holdout=0.5
    )
    ctrl = pert == "CONTROL"
    # Non-control cells are unaffected by the control holdout.
    assert np.array_equal(base[~ctrl], hold[~ctrl])
    # ~50% of each control stratum is sequestered to test on top of the normal
    # test share; train keeps controls for the train-only control reference.
    assert (hold[ctrl] == "test").mean() >= 0.5
    assert (hold[ctrl] == "train").sum() > 0
    # Drugs still appear in all three splits.
    assert set(hold[~ctrl]) == {"train", "val", "test"}
