"""Semi-supervised scANVI baseline on the exact WP3 human-utricle schemes."""

from __future__ import annotations

import json
import argparse
import pathlib
import time
import warnings

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp
import scvi
import torch
from sklearn.metrics import accuracy_score, balanced_accuracy_score, f1_score
from sklearn.model_selection import GroupKFold, StratifiedKFold


ROOT = pathlib.Path(__file__).resolve().parents[2]
WP3 = ROOT / "work" / "wp3"
OUT = ROOT / "work" / "wp6" / "baselines"
OUT.mkdir(parents=True, exist_ok=True)


def metrics(yt, yp):
    return {
        "accuracy": accuracy_score(yt, yp),
        "balanced_accuracy": balanced_accuracy_score(yt, yp),
        "macro_f1": f1_score(yt, yp, average="macro"),
    }


def run_mapping(
    counts, genes, cells, y, groups, train_idx, test_idx, scheme, train_test,
    seed=0, n_layers=2, n_latent=10, vae_epochs=70, scanvi_epochs=60, patience=12
):
    train_idx = np.asarray(train_idx)
    test_idx = np.asarray(test_idx)
    idx = np.concatenate([train_idx, test_idx])
    labels = np.concatenate(
        [y[train_idx].astype(str), np.repeat("Unknown", len(test_idx))]
    )
    batch = groups[idx].astype(str)
    adata = ad.AnnData(
        X=counts[idx].astype(np.float32),
        obs=pd.DataFrame(
            {"labels": pd.Categorical(labels), "batch": pd.Categorical(batch)},
            index=cells[idx].astype(str),
        ),
        var=pd.DataFrame(index=genes.astype(str)),
    )
    adata.layers["counts"] = adata.X.copy()
    scvi.settings.seed = seed
    scvi.model.SCVI.setup_anndata(
        adata,
        layer="counts",
        batch_key="batch",
        labels_key="labels",
    )
    vae = scvi.model.SCVI(
        adata,
        n_layers=n_layers,
        n_latent=n_latent,
        gene_likelihood="nb",
        dispersion="gene",
    )
    vae.train(
        max_epochs=vae_epochs,
        batch_size=256,
        early_stopping=True,
        early_stopping_patience=patience,
        enable_progress_bar=False,
        plan_kwargs={"lr": 1e-3, "weight_decay": 1e-4},
        check_val_every_n_epoch=1,
    )
    scanvi_model = scvi.model.SCANVI.from_scvi_model(
        vae,
        unlabeled_category="Unknown",
        labels_key="labels",
    )
    scanvi_model.train(
        max_epochs=scanvi_epochs,
        batch_size=256,
        early_stopping=True,
        early_stopping_patience=patience,
        enable_progress_bar=False,
        plan_kwargs={"lr": 1e-3, "weight_decay": 1e-4},
        check_val_every_n_epoch=1,
    )
    pred_all = scanvi_model.predict(adata)
    predictions = np.asarray(pred_all)[len(train_idx):]
    row = {
        "model": "scanvi_unsupervised_target",
        "scheme": scheme,
        "train_test": train_test,
        "n_test": len(test_idx),
        "vae_epochs": int(vae.history["elbo_train"].shape[0]),
        "scanvi_epochs": int(scanvi_model.history["elbo_train"].shape[0]),
        **metrics(y[test_idx], predictions),
    }
    pred = pd.DataFrame(
        {
            "model": "scanvi_unsupervised_target",
            "scheme": scheme,
            "train_test": train_test,
            "cell": cells[test_idx].astype(str),
            "true_label": y[test_idx],
            "predicted_label": predictions,
            "correct": y[test_idx] == predictions,
        }
    )
    return row, pred


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--n-layers", type=int, default=2)
    parser.add_argument("--n-latent", type=int, default=10)
    parser.add_argument("--vae-epochs", type=int, default=70)
    parser.add_argument("--scanvi-epochs", type=int, default=60)
    parser.add_argument("--patience", type=int, default=12)
    parser.add_argument("--tag", default="scanvi")
    args = parser.parse_args()
    warnings.filterwarnings("ignore")
    torch.set_num_threads(min(16, torch.get_num_threads()))
    x_log = sp.load_npz(WP3 / "utricle_subset_counts.npz").tocsr()
    # scVI/scANVI expect counts-like non-negative values; use the same expm1 back-transform
    # used before foundation-model normalization and disclose the processed-matrix limitation.
    counts = x_log.copy()
    counts.data = np.expm1(counts.data).astype(np.float32)
    obs = pd.read_csv(WP3 / "utricle_subset_obs.csv", index_col=0)
    var = pd.read_csv(WP3 / "utricle_subset_var.csv", index_col=0)
    y = obs["cell_type"].astype(str).to_numpy()
    groups = obs["Sample"].astype(str).to_numpy()
    condition = obs["condition"].astype(str).to_numpy()
    cells = obs.index.astype(str).to_numpy()
    genes = var["gene_symbol"].astype(str).to_numpy()

    jobs = []
    for k, (tr, te) in enumerate(
        StratifiedKFold(5, shuffle=True, random_state=0).split(counts, y)
    ):
        jobs.append(("stratified5", "random_cell_5fold", tr, te, 100 + k))
    for k, (tr, te) in enumerate(GroupKFold(8).split(counts, y, groups=groups)):
        jobs.append(("leave_one_sample", "GroupKFold_8_samples", tr, te, 200 + k))
    for train_c, test_c in [("od", "vs"), ("vs", "od")]:
        tr = np.flatnonzero(condition == train_c)
        te = np.flatnonzero(condition == test_c)
        jobs.append(("cross_condition", f"{train_c}_to_{test_c}", tr, te, 300 if train_c == "od" else 301))

    rows, preds = [], []
    for i, (scheme, tt, tr, te, seed) in enumerate(jobs, 1):
        started = time.time()
        print(f"scANVI {i}/{len(jobs)} {scheme} {tt} train={len(tr)} test={len(te)}", flush=True)
        row, pred = run_mapping(
            counts, genes, cells, y, groups, tr, te, scheme, tt, seed=seed,
            n_layers=args.n_layers, n_latent=args.n_latent,
            vae_epochs=args.vae_epochs, scanvi_epochs=args.scanvi_epochs,
            patience=args.patience,
        )
        row["elapsed_s"] = time.time() - started
        rows.append(row)
        preds.append(pred)
        pd.DataFrame(rows).to_csv(OUT / "scanvi_metrics_by_fold.csv", index=False)
        pd.concat(preds, ignore_index=True).to_csv(
            OUT / "scanvi_predictions.partial.csv.gz", index=False
        )

    metrics_df = pd.DataFrame(rows)
    pred_df = pd.concat(preds, ignore_index=True)
    metrics_df.to_csv(OUT / "scanvi_metrics_by_fold.csv", index=False)
    pred_df.to_csv(OUT / "scanvi_predictions.csv.gz", index=False)
    summary_rows = []
    for scheme, part in pred_df.groupby("scheme"):
        yt = part.true_label.to_numpy()
        yp = part.predicted_label.to_numpy()
        summary_rows.append(
            {
                "model": "scanvi_unsupervised_target",
                "scheme": scheme,
                "train_test": "combined" if scheme != "cross_condition" else "both_directions",
                "n": len(part),
                **metrics(yt, yp),
            }
        )
    summary = pd.DataFrame(summary_rows)
    summary.to_csv(OUT / "scanvi_metrics.csv", index=False)
    meta = {
        "model": "scvi-tools scANVI; SCVI initialized then semi-supervised SCANVI",
        "tag": args.tag,
        "n_layers": args.n_layers,
        "n_latent": args.n_latent,
        "vae_max_epochs": args.vae_epochs,
        "scanvi_max_epochs": args.scanvi_epochs,
        "early_stopping_patience": args.patience,
        "semi_supervised_rule": "target cells included without labels as Unknown; target expression used, target labels never used",
        "input": "GSE207817 WP3 subset after expm1 back-transform of processed log-normalized values",
        "scvi": scvi.__version__,
        "torch": torch.__version__,
        "random_seed_policy": "fixed by mapping/fold; data-derived split identical to frozen foundation evaluation",
    }
    (OUT / "scanvi_metadata.json").write_text(json.dumps(meta, indent=2), encoding="utf-8")
    print(summary.to_string(index=False), flush=True)


if __name__ == "__main__":
    main()
