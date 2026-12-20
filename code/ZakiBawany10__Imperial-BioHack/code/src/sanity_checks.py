"""Step 6 sanity checks on the expression pipeline -> docs/sanity.md (PASS / FLAG per check).

Usage: python3 src/sanity_checks.py
Reports only; changes no scores.
"""
from __future__ import annotations

import importlib.util

import anndata as ad
import numpy as np
import pandas as pd
from scipy.stats import chi2_contingency, mannwhitneyu

PATH = "data/IBDverse_TI_atlas_300k_cells.h5ad"
OUT = "docs/sanity.md"
SEED = 0

spec = importlib.util.spec_from_file_location("pb", "src/20_pseudobulk.py")
pb = importlib.util.module_from_spec(spec)
spec.loader.exec_module(pb)

lines: list[str] = ["# Sanity checks (src/sanity_checks.py)\n",
                    "Reports only; no scores were changed.\n"]


def section(title: str) -> None:
    lines.append(f"\n## {title}\n")


def verdict(ok: bool, text: str) -> None:
    lines.append(f"- **{'PASS' if ok else 'FLAG'}** {text}")


def table(df: pd.DataFrame) -> None:
    lines.append("\n" + df.to_markdown() + "\n")


def cramers_v(ct: pd.DataFrame) -> float:
    chi2 = chi2_contingency(ct)[0]
    n = ct.values.sum()
    return float(np.sqrt(chi2 / (n * (min(ct.shape) - 1))))


def main() -> None:
    adata = ad.read_h5ad(PATH)
    obs = adata.obs.copy()
    obs["group"] = pb.assign_groups(obs).values
    X = adata.X.tocsr()
    genes = adata.var["gene_ids"].astype(str).values
    gidx = {g: i for i, g in enumerate(genes)}
    sym2id = dict(zip(adata.var_names, genes))

    logcpm = pd.read_parquet("data/pseudobulk_logcpm.parquet")
    meta = pd.read_csv("data/pseudobulk_meta.csv")
    expr = pd.read_csv("scores/scores_expression.csv")

    def cells_of(cell_type: str, sample: str) -> np.ndarray:
        return np.flatnonzero(((obs.group == cell_type) & (obs.sanger_sample_id.astype(str) == sample)).values)

    # 1. arithmetic -------------------------------------------------------------------------
    section("1. Arithmetic")
    rng = np.random.default_rng(SEED)
    picks = meta.iloc[rng.choice(len(meta), 3, replace=False)]
    for _, r in picks.iterrows():
        idx = cells_of(r.cell_type, str(r["sample"]))
        counts = np.asarray(X[idx].sum(axis=0, dtype=np.float64)).ravel()
        mine = np.log1p(counts / counts.sum() * 1e6).astype(np.float32)
        file_row = logcpm.loc[r.pb_id].values
        same_n = len(idx) == r.n_cells and counts.sum() == r.total_counts
        exact = np.array_equal(mine, file_row)
        verdict(same_n and exact,
                f"`{r.pb_id}`: {len(idx)} cells, {counts.sum():,.0f} UMIs recomputed from raw cells; "
                f"log-CPM {'identical' if exact else f'max diff {np.abs(mine - file_row).max():.2g}'} to the file")
    cpm_sum = np.expm1(logcpm.values.astype(np.float64)).sum(axis=1)
    dev = np.abs(cpm_sum / 1e6 - 1).max()
    verdict(dev < 1e-4, f"CPM sums to 1e6 in all {len(cpm_sum):,} pseudobulks (max relative deviation {dev:.1e}, float32 storage)")

    # 2. markers ----------------------------------------------------------------------------
    section("2. Marker specificity")
    lines.append("`score_specificity` is rank-normalised (0–1) among genes passing the 10% filter.\n")
    markers = {"fibroblast": ["COL1A1", "COL3A1", "DCN", "LUM", "PDGFRA"],
               "macrophage": ["CD68", "C1QA", "C1QB", "CD163", "MRC1"]}
    s = expr.pivot_table(index="symbol", columns="cell_type", values="score_specificity")
    rows = []
    for home, syms in markers.items():
        other = "macrophage" if home == "fibroblast" else "fibroblast"
        for g in syms:
            hi, lo = s.loc[g, home], s.loc[g, other]
            ok = hi >= 0.9 and lo <= 0.5
            rows.append({"gene": g, "expected in": home, f"spec in {home}": round(hi, 3),
                         f"spec in {other}": round(lo, 3), "verdict": "PASS" if ok else "FLAG"})
    m = pd.DataFrame(rows).set_index("gene")
    verdict((m.verdict == "PASS").all(), f"{(m.verdict == 'PASS').sum()}/10 markers ≥ 0.9 in their own type and ≤ 0.5 in the other")
    table(m.fillna(""))

    # 3. direction --------------------------------------------------------------------------
    section("3. Direction (log2fc, CD inflamed vs healthy)")
    fc = expr.pivot_table(index="symbol", columns="cell_type", values="log2fc")
    checks = [("ACTB", None, "≈0"), ("GAPDH", None, "≈0"), ("B2M", None, "≈0"),
              ("IL1B", "macrophage", ">0"), ("CXCL9", "macrophage", ">0"), ("CXCL10", "macrophage", ">0"),
              ("CHI3L1", "fibroblast", ">0"), ("MMP3", "fibroblast", ">0"), ("IL13RA2", "fibroblast", ">0")]
    rows = []
    for g, ct, want in checks:
        for c in ([ct] if ct else ["fibroblast", "macrophage"]):
            v = fc.loc[g, c]
            ok = abs(v) < 0.5 if want == "≈0" else v > 0
            rows.append({"gene": g, "cell type": c, "expected": want, "log2fc": round(v, 3),
                         "verdict": "PASS" if ok else "FLAG"})
    d = pd.DataFrame(rows).set_index("gene")
    verdict((d.verdict == "PASS").all(), f"{(d.verdict == 'PASS').sum()}/{len(d)} as expected (≈0 means |log2fc| < 0.5)")
    table(d)

    # 4. disease vs trend agreement -----------------------------------------------------------
    section("4. Disease and trend agree")
    for c, g in expr.groupby("cell_type"):
        hi = g[g.score_disease > 0.8]
        pct = (hi.rho_trend > 0).mean()
        verdict(pct >= 0.9, f"{c}: {pct:.1%} of {len(hi):,} genes with score_disease > 0.8 have rho_trend > 0")

    # 5. batch confound -----------------------------------------------------------------------
    section("5. Batch / covariate confound (donor level; one sample per donor)")
    donors = obs.drop_duplicates("individual_id")
    lines.append(f"{len(donors)} donors. Flag if Cramér's V ≥ 0.25 against condition, or if one level "
                 "holds ≥ 10 donors of whom ≥ 75% share one condition.\n")
    lines.append("**No medication / treatment columns exist in this atlas** (no anti-TNF, steroid or "
                 "immunomodulator fields), so drug exposure of the CD donors cannot be checked.\n")
    batch_cols = ["cohort", "atlas", "bead_version", "chip_version", "sex", "age_binned_10",
                  "f2_f1_ratio", "bead_lot", "chip_lot", "gem_lot", "enzyme_lot_BLP"]
    rows = []
    for col in batch_cols:
        ct = pd.crosstab(donors[col].astype(str), donors.condition)[list(pb.STATE_ORDER)]
        v = cramers_v(ct)
        share = ct.div(ct.sum(axis=1), axis=0)
        skew = [f"{lvl}: {int(ct.loc[lvl].sum())} donors, {share.loc[lvl].max():.0%} {share.loc[lvl].idxmax()}"
                for lvl in ct.index if ct.loc[lvl].sum() >= 10 and share.loc[lvl].max() >= 0.75
                and share.loc[lvl].idxmax() != "Healthy"]
        flag = v >= 0.25 or bool(skew)
        rows.append({"column": col, "levels": ct.shape[0], "Cramér's V": round(v, 2),
                     "skewed levels (non-healthy majority)": "; ".join(skew) or "—",
                     "verdict": "FLAG" if flag else "PASS"})
    b = pd.DataFrame(rows).set_index("column")
    old_chem = donors.bead_version.astype(str).eq("V3")
    share = old_chem.groupby(donors.condition.astype(str)).mean()
    verdict(share["CD_inflamed"] < 3 * share["Healthy"],
            "CHEMISTRY: older 10x V3 beads / chip-b used for "
            + ", ".join(f"{share[c]:.0%} of {c}" for c in pb.STATE_ORDER)
            + " donors. Inflamed-vs-healthy DE partly overlaps a chemistry difference.")
    young = donors.age_binned_10 < 50
    a = young.groupby(donors.condition.astype(str)).mean()
    verdict(abs(a["CD_inflamed"] - a["Healthy"]) < 0.2,
            "AGE: under 50 in " + ", ".join(f"{a[c]:.0%} of {c}" for c in pb.STATE_ORDER) + " donors.")
    lines.append("- Processing lots (bead / chip / gem / enzyme) track recruitment batches and are "
                 "strongly associated with condition (V 0.29–0.46). Not corrected for.")
    table(b)
    for col in ["cohort", "bead_version", "chip_version", "age_binned_10", "f2_f1_ratio"]:
        lines.append(f"\n`{col}` × condition (donors)\n")
        table(pd.crosstab(donors[col].astype(str), donors.condition)[list(pb.STATE_ORDER)])

    # 6. independent recompute ---------------------------------------------------------------
    section("6. Independent recompute of log2fc and Mann–Whitney p")
    lines.append("Per-donor pseudobulks rebuilt from raw cells one sample at a time (no shared code "
                 "with the pipeline's matrix aggregation), then compared with scores_expression.csv.\n")
    rows = []
    for g in ["TNF", "OSMR"]:
        j = gidx[sym2id[g]]
        for c in ["fibroblast", "macrophage"]:
            vals = {"Healthy": [], "CD_inflamed": []}
            sub = obs[(obs.group == c).values & obs.condition.isin(list(vals)).values]
            for sample, cells in sub.groupby("sanger_sample_id", observed=True):
                if len(cells) < pb.MIN_CELLS:
                    continue
                idx = obs.index.get_indexer(cells.index)
                block = X[idx]
                total = block.sum(dtype=np.float64)
                gene = block[:, j].sum(dtype=np.float64)
                cpm = np.float32(np.log1p(gene / total * 1e6))
                vals[cells.condition.iloc[0]].append(float(cpm))
            dis, hea = np.array(vals["CD_inflamed"]), np.array(vals["Healthy"])
            l2 = (dis.mean() - hea.mean()) / np.log(2)
            p = mannwhitneyu(dis, hea).pvalue
            f = expr[(expr.symbol == g) & (expr.cell_type == c)].iloc[0]
            ok = np.isclose(l2, f.log2fc, rtol=1e-5, atol=1e-6) and np.isclose(p, f.pval, rtol=1e-4, atol=1e-12)
            rows.append({"gene": g, "cell type": c, "n inflamed / healthy": f"{len(dis)} / {len(hea)}",
                         "log2fc recomputed": f"{l2:.5f}", "log2fc file": f"{f.log2fc:.5f}",
                         "p recomputed": f"{p:.4g}", "p file": f"{f.pval:.4g}",
                         "verdict": "PASS" if ok else "FLAG"})
    r = pd.DataFrame(rows).set_index("gene")
    verdict((r.verdict == "PASS").all(), f"{(r.verdict == 'PASS').sum()}/{len(r)} gene × cell-type pairs match the file")
    table(r)

    with open(OUT, "w") as fh:
        fh.write("\n".join(lines) + "\n")
    print("\n".join(lines))


if __name__ == "__main__":
    main()
