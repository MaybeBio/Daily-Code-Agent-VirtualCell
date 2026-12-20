"""A4: specificity, disease and trend scores for fibroblasts and macrophages.

Writes scores/scores_expression.csv and ref/candidates_for_ko.txt.
"""
import numpy as np
import pandas as pd
from scipy.stats import mannwhitneyu, rankdata

TARGETS = ["fibroblast", "macrophage"]
MIN_PCT = 0.10
N_CANDIDATES = 2500
SCORES = ["score_specificity", "score_disease", "score_trend"]


def rank_nonzero(raw: np.ndarray) -> np.ndarray:
    out = np.zeros_like(raw, dtype=float)
    nz = raw > 0
    out[nz] = rankdata(raw[nz]) / nz.sum()
    return out


def spearman_columns(state: np.ndarray, values: np.ndarray) -> np.ndarray:
    """Spearman rho between `state` and every column of `values`; constant columns -> 0."""
    x = rankdata(state)
    x = x - x.mean()
    y = rankdata(values, axis=0)
    y = y - y.mean(axis=0)
    den = np.sqrt((x ** 2).sum() * (y ** 2).sum(axis=0))
    return np.divide(x @ y, den, out=np.zeros(values.shape[1]), where=den > 0)


def main() -> None:
    logcpm = pd.read_parquet("data/pseudobulk_logcpm.parquet")
    meta = pd.read_csv("data/pseudobulk_meta.csv")
    pct = pd.read_parquet("data/pct_expressing.parquet")
    gm = pd.read_csv("data/gene_map.csv")
    assert (logcpm.index == meta.pb_id).all() and (logcpm.columns == gm.ensembl_id).all()
    M = logcpm.values.astype(np.float64)

    # specificity: healthy donors only, mean of per-donor CPM per group, over all 12 groups
    healthy = (meta.condition == "Healthy").values
    groups = sorted(meta.cell_type.unique())
    assert len(groups) == 12
    mean_cpm = pd.DataFrame(
        {g: np.expm1(M[healthy & (meta.cell_type == g).values]).mean(axis=0) for g in groups})
    assert mean_cpm.notna().all().all(), "a group has no healthy pseudobulk"
    total = mean_cpm.sum(axis=1).values

    frames = []
    for t in TARGETS:
        is_t = (meta.cell_type == t).values
        dis = M[is_t & (meta.condition == "CD_inflamed").values]
        hea = M[is_t & healthy]
        print(f"{t}: healthy {len(hea)}, inflamed {len(dis)}, all states {is_t.sum()} pseudobulks")

        spec = np.divide(mean_cpm[t].values, total, out=np.zeros_like(total), where=total > 0)
        log2fc = (dis.mean(axis=0) - hea.mean(axis=0)) / np.log(2)
        pval = np.nan_to_num(mannwhitneyu(dis, hea, axis=0).pvalue, nan=1.0)
        rho = spearman_columns(meta.state.values[is_t], M[is_t])

        expressed = pct.loc[t, gm.ensembl_id].values
        ok = expressed >= MIN_PCT
        raw = {
            "score_specificity": spec,
            "score_disease": np.maximum(log2fc, 0) * -np.log10(np.clip(pval, 1e-300, 1)),
            "score_trend": np.maximum(rho, 0),
        }
        frames.append(pd.DataFrame({
            "ensembl_id": gm.ensembl_id, "symbol": gm.symbol, "cell_type": t,
            "pct_expressing": expressed, "log2fc": log2fc, "pval": pval, "rho_trend": rho,
            **{k: rank_nonzero(np.where(ok, v, 0.0)) for k, v in raw.items()},
        }))
        print(f"  genes expressed in >= {MIN_PCT:.0%} of cells: {ok.sum():,}")

    out = pd.concat(frames, ignore_index=True)
    out.to_csv("scores/scores_expression.csv", index=False)

    best = (out.assign(mean_score=out[SCORES].mean(axis=1))
               .groupby("ensembl_id").mean_score.max()
               .sort_values(ascending=False))
    best = best[best > 0].head(N_CANDIDATES)
    with open("ref/candidates_for_ko.txt", "w") as fh:
        fh.write("\n".join(best.index) + "\n")
    print(f"candidates: {len(best):,} genes, best first")


if __name__ == "__main__":
    main()
