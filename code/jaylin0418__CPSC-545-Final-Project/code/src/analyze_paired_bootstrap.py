"""Paired bootstrap comparisons on the fixed split, quoted in the text (no data, embeddings or GPU needed).

probe.py scores every representation on the same 200 bootstrap resamples of the scored cells (results*/boot/<rep>.npz),
so the difference between two representations on each resample gives a paired 95% interval. For each dataset, pooling
(mean in both datasets, <cls> token in blood), model and target this script compares
  last layer - layer 0
  best layer - last layer         (best: the layer with the highest validation score for that target)
  layer l - strongest baseline    (for every layer l: PCA-50 in blood, HVG-2000 in bone marrow)
  last layer - each baseline      (PCA-50, HVG-2000, scVI-30, scVI-30 with donor as batch)
and scVI-30 with donor as batch - scVI-30. Targets: cell type (macro-F1), within-type protein (mean Pearson r) and
sequencing depth (R^2) on held-out cells, and donor identity (accuracy) on test cells of the training donors.
Writes results/paired_bootstrap.csv: one row per comparison, with the difference on all scored cells and the 2.5 and
97.5 percentiles of the paired differences.
"""
import numpy as np
import pandas as pd

MODELS = {"scgpt": 12, "geneformer": 12, "uce33": 33}
DATASETS = {"results": "pca50", "results_bmmc": "hvg2000"}  # result folder -> strongest standard baseline
BASELINES = ["pca50", "hvg2000", "scvi30", "scvi30_donor"]
TARGETS = [("celltype_l2", "macro_f1", "test_ood"), ("protein_resid", "pearson", "test_ood"),
           ("log_ncounts", "r2", "test_ood"), ("donor", "accuracy", "test_id")]

rows = []
for root, strongest in DATASETS.items():
    pr = pd.read_csv(f"{root}/probe_results.csv")
    score = pr.set_index(["rep", "task", "split", "metric"]).value

    def compare(a, b, task, metric, split, **info):
        ba, bb = (np.load(f"{root}/boot/{r}.npz")[f"{task}|{split}|{metric}"] for r in (a, b))
        d = ba - bb
        rows.append(dict(dataset=root, task=task, metric=metric, split=split, a=a, b=b, **info,
                         diff=score[(a, task, split, metric)] - score[(b, task, split, metric)],
                         ci_lo=np.percentile(d, 2.5), ci_hi=np.percentile(d, 97.5)))

    for task, metric, split in TARGETS:
        for pool in ["mean", "cls"] if root == "results" else ["mean"]:
            for m, L in MODELS.items():
                rep = lambda l: f"{m}_{pool}_L{l}"
                info = dict(pooling=pool, model=m)
                val = pr[(pr.model == m) & (pr.pooling == pool) & (pr.task == task) & (pr.split == "val") & (pr.metric == metric)]
                best = int(val.set_index("layer").value.idxmax())
                first = 0 if pool == "mean" else 1  # the <cls> token before any block is the same for every cell
                if pool == "mean":
                    compare(rep(L), rep(0), task, metric, split, comparison="last layer - layer 0", **info)
                compare(rep(best), rep(L), task, metric, split, comparison="best layer - last layer", layer=best, **info)
                for l in range(first, L + 1):
                    compare(rep(l), f"base_{strongest}", task, metric, split, comparison="layer - strongest baseline",
                            layer=l, **info)
                for b in BASELINES:
                    compare(rep(L), f"base_{b}", task, metric, split, comparison=f"last layer - {b}", **info)
        compare("base_scvi30_donor", "base_scvi30", task, metric, split, comparison="scvi30_donor - scvi30")
d = pd.DataFrame(rows)
d.to_csv("results/paired_bootstrap.csv", index=False)
print(f"wrote results/paired_bootstrap.csv ({len(d)} comparisons)")
