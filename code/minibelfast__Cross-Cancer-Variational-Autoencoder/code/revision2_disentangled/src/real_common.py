"""Shared donor-aware splitting and matched scVI training for revision 2."""
from __future__ import annotations

import json
import re
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
import torch


def real_input(cohort: str) -> Path:
    base = Path("/mnt/data3/STrnaseq/script/SCbatch")
    if cohort == "validation":
        return base / "revision2_disentangled" / "real" / "validation" / "validation_zinb_valid.h5ad"
    return base / "revision1_final" / "real50k" / "discovery" / "discovery_50k.h5ad"


def donor_ids(cohort: str, batches: pd.Series) -> pd.Series:
    """Conservatively merge known technical replicates into biological donors."""
    values = batches.astype(str)
    donors = values.copy()
    if cohort == "validation":
        # wna_5363_SR_1/SR_2 are repeated libraries from the same GBM donor.
        extracted = values.str.extract(r"(wna_\d+)", expand=False)
        donors = extracted.fillna(values)
    elif cohort == "discovery":
        # BLCA P01_R1/R2 (and analogous pairs) are technical replicates.
        extracted = values.str.extract(r"Bladder_[^_]+_(P\d+)", expand=False)
        donors = extracted.fillna(values)
    return donors.astype(str)


def grouped_split(adata: ad.AnnData, cohort: str, seed: int = 0,
                  train_fraction: float = 0.6, val_fraction: float = 0.2):
    """Allocate whole donors within each cancer; test donors are never used for fitting."""
    rng = np.random.default_rng(seed)
    batch = adata.obs["Batch"].astype(str)
    donor = donor_ids(cohort, batch)
    cancer = adata.obs["Cancer_Type"].astype(str)
    partition = pd.Series("train", index=adata.obs_names, dtype="object")
    assignments = []
    for ct in sorted(cancer.unique()):
        donors = sorted(donor[cancer == ct].unique())
        rng.shuffle(donors)
        n = len(donors)
        if n >= 3:
            n_test = max(1, int(round((1.0 - train_fraction - val_fraction) * n)))
            n_val = max(1, int(round(val_fraction * n)))
            while n_test + n_val > n - 1:
                if n_val >= n_test and n_val > 1:
                    n_val -= 1
                elif n_test > 1:
                    n_test -= 1
                else:
                    n_val, n_test = 0, 1
            test_donors = donors[:n_test]
            val_donors = donors[n_test:n_test + n_val]
        elif n == 2:
            test_donors, val_donors = donors[:1], []
        else:
            test_donors, val_donors = [], []
        for d in donors:
            part = "test" if d in test_donors else "val" if d in val_donors else "train"
            mask = (cancer == ct) & (donor == d)
            partition.loc[mask] = part
            assignments.append({"Cancer_Type": ct, "Donor": d, "partition": part,
                                "Batches": ";".join(sorted(batch[donor == d].unique())),
                                "n_cells": int(mask.sum())})
    indices = {part: np.flatnonzero(partition.values == part).astype(np.int64)
               for part in ["train", "val", "test"]}
    if min(len(indices["train"]), len(indices["val"]), len(indices["test"])) == 0:
        raise ValueError(f"Grouped split has an empty partition: { {k: len(v) for k, v in indices.items()} }")
    return indices, pd.DataFrame(assignments), donor


def save_split(adata: ad.AnnData, cohort: str, outdir: Path, seed: int = 0):
    outdir.mkdir(parents=True, exist_ok=True)
    indices, assignments, donor = grouped_split(adata, cohort, seed)
    for part, idx in indices.items():
        np.save(outdir / f"{part}_indices.npy", idx)
    assignments.to_csv(outdir / "donor_assignments.csv", index=False)
    frame = adata.obs[["Batch", "Cancer_Type", "Reference_CellType"]].copy()
    frame["Donor"] = donor.values
    frame["partition"] = "train"
    for part, idx in indices.items():
        frame.iloc[idx, frame.columns.get_loc("partition")] = part
    frame.to_csv(outdir / "cell_partitions.csv")
    summary = {"cohort": cohort, "seed": seed, "n_cells": int(adata.n_obs),
               "partition_cells": {k: int(len(v)) for k, v in indices.items()},
               "partition_donors": assignments.groupby("partition")["Donor"].nunique().to_dict(),
               "partition_cancers": {part: sorted(adata.obs.iloc[idx]["Cancer_Type"].unique().tolist())
                                     for part, idx in indices.items()}}
    (outdir / "split_summary.json").write_text(json.dumps(summary, indent=2))
    return indices, assignments


def set_seed(seed: int):
    np.random.seed(seed)
    torch.manual_seed(seed)
    torch.cuda.manual_seed_all(seed)
    try:
        import scvi
        scvi.settings.seed = seed
    except ImportError:
        pass


def run_scvi_external(adata: ad.AnnData, indices, seed: int = 0, epochs: int = 100,
                      n_hidden: int = 128, n_layers: int = 2, n_latent: int = 20,
                      dropout_rate: float = 0.1, lr: float = 1e-3,
                      weight_decay: float = 1e-5, batch_size: int = 128):
    """Matched scVI with explicitly identical external donor-level partitions."""
    import scvi
    set_seed(seed)
    work = adata.copy()
    scvi.model.SCVI.setup_anndata(work, layer="counts", batch_key="Batch")
    model = scvi.model.SCVI(work, n_hidden=n_hidden, n_layers=n_layers, n_latent=n_latent,
                            dropout_rate=dropout_rate, dispersion="gene", gene_likelihood="zinb")
    model.train(max_epochs=epochs, batch_size=batch_size, early_stopping=True,
                early_stopping_patience=20, check_val_every_n_epoch=1,
                datasplitter_kwargs={"external_indexing": [indices["train"], indices["val"],
                                                          indices["test"]]},
                plan_kwargs={"lr": lr, "weight_decay": weight_decay})
    latent = model.get_latent_representation(work)
    history = {}
    for key, values in model.history.items():
        history[key] = [float(x) for x in np.asarray(values).reshape(-1)]
    return np.asarray(latent), model, history
