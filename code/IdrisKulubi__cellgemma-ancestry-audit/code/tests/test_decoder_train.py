"""Offline unit tests for Arm C decoder training and end-to-end arm/report pipeline."""

from __future__ import annotations

import importlib.util
from pathlib import Path

import numpy as np
import torch

from cellgemma_audit import baseline, decoder


def test_train_decoder_reduces_loss_and_preserves_non_negativity():
    rng = np.random.default_rng(123)
    n = 120
    feats = np.zeros((n, 4 + decoder.N_TASKS), dtype=np.float32)
    is_up = rng.integers(0, 2, size=n).astype(np.float32)
    feats[:, 0] = is_up
    feats[:, 1] = rng.integers(0, 20, size=n).astype(np.float32)
    feats[:, 2] = 10.0
    feats[:, 3] = 10.0
    feats[:, -1] = 1.0

    base = rng.uniform(0.5, 4.0, size=n).astype(np.float32)
    targets = np.where(is_up > 0.5, 0.8, -0.4).astype(np.float32)
    run_ids = np.repeat(np.arange(6), n // 6)

    model, hist = decoder.train_decoder(
        feats,
        targets,
        base,
        hidden_dims=[32, 32, 32],
        run_ids=run_ids,
        epochs=60,
        seed=123,
    )
    assert hist["n_runs_cosine"] == 6
    assert hist["final_loss"] < 0.25

    with torch.no_grad():
        preds = model(torch.from_numpy(feats), torch.from_numpy(base)).numpy().flatten()
    assert np.isfinite(preds).all()
    assert (base + preds >= -1e-5).all()
    # Up-regulated genes should get higher predicted deltas than down-regulated genes.
    assert preds[is_up > 0.5].mean() > preds[is_up < 0.5].mean()


def test_msigdb_hallmark_gmt_has_all_preregistered_pathways():
    gmt_path = Path("data/msigdb/h.all.v2024.1.Hs.symbols.gmt")
    if not gmt_path.exists():
        return
    sets = baseline.load_gmt(gmt_path)
    assert len(sets) == 50
    for pw in baseline.PREREGISTERED_HALLMARK_PATHWAYS:
        assert pw in sets, f"Missing preregistered pathway {pw}"
        assert len(sets[pw]) >= 50


def test_run_arms_and_report_smoke():
    root = Path(__file__).resolve().parents[1]

    def _load_script(name: str):
        spec = importlib.util.spec_from_file_location(name, root / "scripts" / f"{name}.py")
        mod = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(mod)
        return mod

    run_arms = _load_script("03_run_arms")
    report = _load_script("04_report")

    rng = np.random.default_rng(7)
    n_donors, n_genes = 10, 30
    genes = [f"G{i}" for i in range(n_genes)]
    donors = np.array([f"D{i}" for i in range(n_donors)])
    run_ids = np.array([f"R{i}" for i in range(n_donors)])
    cell_types = np.full(n_donors, "CD4_T")
    control = rng.uniform(0.5, 3.0, size=(n_donors, n_genes)).astype(np.float32)
    true_shift = rng.normal(0.0, 0.5, size=(1, n_genes)).astype(np.float32)
    perturbed = np.maximum(0.0, control + true_shift + rng.normal(0.0, 0.05, size=(n_donors, n_genes))).astype(np.float32)

    west_model = decoder.build_decoder(4 + decoder.N_TASKS, [32, 32, 32]).eval()
    bundle = decoder.DecoderBundle(
        name="synthetic",
        model=west_model,
        mean_deltas={g: 0.0 for g in genes},
        config={"input_dim": 4 + decoder.N_TASKS, "hidden_dims": [32, 32, 32]},
    )

    df = run_arms.run_all_arms(
        run_ids=run_ids,
        donors=donors,
        cell_types=cell_types,
        genes=genes,
        control=control,
        perturbed=perturbed,
        western_bundle=bundle,
        cache_df=None,
        n_folds=5,
        seed=7,
    )
    assert set(df["arm"].unique()) == {"A0", "B0"}
    summary = report.summarise_arms(df, n_bootstrap=200, seed=7)
    assert not summary.empty
