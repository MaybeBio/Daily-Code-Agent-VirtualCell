"""
Stage 6 -- where does a public model land against our own measurements?

The reference public model for this task is Arc's STATE. The checkpoints
trained on Replogle (`arcinstitute/ST-SE-Replogle`) publish, for each cell
line, both a ZEROSHOT split (the model never saw that line) and a FEWSHOT one,
together with per-perturbation metrics from `cell-eval`. Those are exactly the
two regimes Stage 5 measured, so they can be put side by side.

Metric mapping, read from the installed cell-eval source rather than assumed
(`cell_eval/metrics/_anndata.py`): `discrimination_score_* = 1 - rank/n_perts`,
so higher is better and 0.5 is chance. Our pdisc is the rank itself, so

    our pdisc  ~=  1 - their discrimination_score

Caveats kept in front of the numbers, not in a footnote:
  - their score ranks by L1 distance between perturbation effects, ours by
    correlation after z-scoring each profile; different geometry, same object
  - their predictions are per-cell and scored through cell-eval's own bulking,
    ours are pseudobulk on the centred c=5 target
  - their "zeroshot" holds out a CELL LINE while the same genes are perturbed
    in the training lines; our cross-line setting additionally removes every
    shared gene from training, which is strictly harder

With `--rescore` and the published prediction h5ads on disk, the same
predictions are re-scored with OUR metric on OUR target, which removes the
first two caveats.

Run: python -m src.stage6_public
"""
import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("data/raw/state_eval")
REPORTS = Path("reports")

# what Stage 5 and the reliability work measured, for the same table
OURS = [
    ("Stage 5, within-line, held-out genes", "K562", 0.217, 0.351),
    ("Stage 5, within-line, held-out genes", "RPE1", 0.258, 0.390),
    ("Stage 5, cross-line (K562 -> RPE1), genes never trained on", "RPE1", 0.358, 0.111),
    ("mean-profile baseline", "both", 0.500, None),
    ("replicate ceiling (same perturbation, disjoint cells)", "K562", 0.033, 0.553),
    ("replicate ceiling (same perturbation, disjoint cells)", "RPE1", 0.024, 0.779),
]


def published() -> pd.DataFrame:
    rows = []
    for split in ("zeroshot", "fewshot"):
        for line in ("k562", "rpe1"):
            f = RAW / f"{split}_{line}_{line}_agg_results.csv"
            if not f.exists():
                continue
            a = pd.read_csv(f).set_index("statistic")
            rows.append({
                "model": f"STATE ST-SE-Replogle, {split}",
                "line": line.upper(),
                "n_perturbations": int(a.loc["count", "pearson_delta"]),
                "pdisc_equivalent": round(1 - float(a.loc["mean", "discrimination_score_l1"]), 4),
                "their_discrimination_l1": round(float(a.loc["mean", "discrimination_score_l1"]), 4),
                "their_pearson_delta": round(float(a.loc["mean", "pearson_delta"]), 4),
                "their_overlap_at_100": round(float(a.loc["mean", "overlap_at_100"]), 4),
                "their_de_direction_match": round(float(a.loc["mean", "de_direction_match"]), 4),
            })
    return pd.DataFrame(rows)


def _bulk(path: Path, chunk: int = 20_000):
    """Per-perturbation mean of the stored (log-normalised) expression."""
    import anndata as ad
    import h5py
    with h5py.File(path, "r") as h:
        obs = ad.io.read_elem(h["obs"])
        lab = obs["gene"].astype(str).to_numpy()
        perts = np.array(sorted(set(lab)))
        code = {p: i for i, p in enumerate(perts)}
        idx = np.array([code[x] for x in lab])
        X = h["X"]
        n, g = X.shape
        sums = np.zeros((len(perts), g), dtype=np.float64)
        cnt = np.zeros(len(perts), dtype=np.int64)
        for i in range(0, n, chunk):
            blk = np.asarray(X[i:i + chunk], dtype=np.float64)
            np.add.at(sums, idx[i:i + chunk], blk)
            np.add.at(cnt, idx[i:i + chunk], 1)
    return perts, sums / np.maximum(cnt, 1)[:, None], cnt


def rescore(line: str, split: str = "zeroshot", ctrl: str = "non-targeting") -> list[dict] | None:
    """Re-score the published predictions under every geometry Stage 7 uses.

    Their evaluation space is 2,000 anonymous log-normalised genes (var carries
    no names), so this runs in THEIR space, not ours: the comparison isolates
    the geometry, not the target transform. Two deviations from cell-eval are
    unavoidable and both are reported: it excludes the target gene from the
    comparison and we cannot identify it without gene names, so a proxy
    (the most down-regulated gene in the REAL profile) is excluded instead and
    the un-excluded number is given beside it.
    """
    from src.stage7_geometry import GEOMETRIES, pdisc_geom
    pred_f = RAW / f"{split}_{line}_pred.h5ad"
    real_f = RAW / f"{split}_{line}_real.h5ad"
    if not (pred_f.exists() and real_f.exists()):
        return None
    pp, Bp, np_ = _bulk(pred_f)
    pr, Br, nr = _bulk(real_f)
    keep = np.array(sorted(set(pp) & set(pr) - {ctrl}))
    ip = {p: i for i, p in enumerate(pp)}
    ir = {p: i for i, p in enumerate(pr)}
    Ep = Bp[[ip[p] for p in keep]] - Bp[ip[ctrl]]        # perturbation effect
    Er = Br[[ir[p] for p in keep]] - Br[ir[ctrl]]
    out = []
    for excl in (False, True):
        P, Y = Ep.copy(), Er.copy()
        if excl:                                        # proxy for the target gene
            hit = np.argmin(Y, axis=1)
            P[np.arange(len(P)), hit] = 0.0
            Y[np.arange(len(Y)), hit] = 0.0
        for g in GEOMETRIES:
            r = pdisc_geom(P, Y, g)
            out.append({"line": line.upper(), "split": split, "geometry": g,
                        "target_gene_excluded": excl, "n_perturbations": int(len(keep)),
                        "n_genes": int(Ep.shape[1]), **r})
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--rescore", action="store_true")
    args = ap.parse_args()
    pub = published()
    print(pub.to_string(index=False))

    ours = pd.DataFrame([{"model": m, "line": l, "pdisc_equivalent": p, "our_col_corr": c}
                         for m, l, p, c in OURS])
    print("\n" + ours.to_string(index=False))

    out = {"published": pub.to_dict("records"), "ours": ours.to_dict("records")}
    if args.rescore:
        rs = [r for res in (rescore(l) for l in ("k562", "rpe1")) if res for r in res]
        if rs:
            df = pd.DataFrame(rs)
            print("\nre-scored under every geometry (their gene space, their effects):")
            print(df.pivot_table(index=["line", "split", "target_gene_excluded"],
                                 columns="geometry", values="pdisc").round(4).to_string())
            out["rescored"] = rs
            df.to_csv(REPORTS / "stage6_rescored.csv", index=False, float_format="%.4f")
        else:
            print("\n(no prediction h5ads on disk yet; skipped the re-scoring)")
    pub.to_csv(REPORTS / "stage6_public_published.csv", index=False)
    with open(REPORTS / "stage6_public.json", "w") as fh:
        json.dump(out, fh, indent=1, default=str)
    print("\nwrote reports/stage6_public_published.csv, reports/stage6_public.json")


if __name__ == "__main__":
    main()
