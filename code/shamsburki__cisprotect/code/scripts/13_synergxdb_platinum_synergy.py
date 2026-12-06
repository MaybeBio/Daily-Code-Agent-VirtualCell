"""Extract empirical human cancer cell-line Cisplatin combination synergy from SYNERGxDB (NCI-ALMANAC + MIT-MELANOMA).

Queries the live SYNERGxDB REST API (https://synergxdb.ca/api, Seo et al., NAR 2020)
for ALL Cisplatin (idDrug=29, Diamminedichloroplatinum) combinations across NCI-ALMANAC
(NCI-60 pan-cancer panel, Holbeck et al., Cancer Research 2017) and MIT-MELANOMA,
and benchmarks our 60-drug CisProtect panel (including VORINOSTAT, AMIFOSTINE, DEXRAZOXANE,
ALLOPURINOL, RUXOLITINIB, PIOGLITAZONE) against all 100 NCI-ALMANAC Cisplatin partners.
"""

from __future__ import annotations

import json
import urllib.error
import urllib.request
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
RESULTS_DIR = ROOT / "results"
PROCESSED_DIR = ROOT / "data" / "processed"
RESULTS_DIR.mkdir(parents=True, exist_ok=True)

CISPLATIN_ID = 29
CARBOPLATIN_ID = 14
OXALIPLATIN_ID = 75


def fetch_all_combos_for_drug(drug_id: int, per_page: int = 500, max_pages: int = 40) -> pd.DataFrame:
    rows = []
    for page in range(1, max_pages + 1):
        url = f"https://synergxdb.ca/api/combos?drugId1={drug_id}&perPage={per_page}&page={page}"
        try:
            with urllib.request.urlopen(url, timeout=30) as resp:
                chunk = json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                break
            raise
        if not chunk:
            break
        rows.extend(chunk)
        if len(chunk) < per_page:
            break
    df = pd.DataFrame(rows)
    if df.empty:
        return df
    df["partner"] = np.where(df["idDrugA"] == drug_id, df["drugNameB"], df["drugNameA"])
    df["partner_upper"] = df["partner"].astype(str).str.strip().str.upper()
    for col in ("zip", "bliss", "loewe", "hsa", "comboscore"):
        df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def fetch_pair(drug_id1: int, drug_id2: int) -> pd.DataFrame:
    rows = []
    for page in range(1, 10):
        url = f"https://synergxdb.ca/api/combos?drugId1={drug_id1}&drugId2={drug_id2}&perPage=500&page={page}"
        try:
            with urllib.request.urlopen(url, timeout=20) as resp:
                chunk = json.loads(resp.read().decode("utf-8"))
        except urllib.error.HTTPError as e:
            if e.code == 404:
                break
            raise
        if not chunk:
            break
        rows.extend(chunk)
        if len(chunk) < 500:
            break
    df = pd.DataFrame(rows)
    for col in ("zip", "bliss", "loewe", "hsa", "comboscore"):
        if col in df.columns:
            df[col] = pd.to_numeric(df[col], errors="coerce")
    return df


def main() -> None:
    panel = pd.read_csv(PROCESSED_DIR / "organic_fda_60_rescue_panel.csv")
    panel_set = set(panel["drug_name_upper"].astype(str).str.strip().str.upper()) | {
        "PANOBINOSTAT",
        "DEXAMETHASONE",
        "PANTOPRAZOLE",
        "ONDANSETRON",
        "LANSOPRAZOLE",
    }

    print("[1/4] Fetching complete SYNERGxDB Cisplatin (idDrug=29) combination universe...")
    cisp = fetch_all_combos_for_drug(CISPLATIN_ID)
    print(f"  Total Cisplatin rows: {len(cisp):,} across sources: {cisp['sourceName'].value_counts().to_dict()}")
    cisp.to_csv(PROCESSED_DIR / "synergxdb_cisplatin_all_raw.csv", index=False)

    # NCI-ALMANAC 100-drug benchmark (n >= 30 NCI-60 cell lines)
    almanac = cisp[cisp["sourceName"] == "NCI-ALMANAC"].copy()
    almanac_summary = (
        almanac.groupby("partner_upper", as_index=False)
        .agg(
            partner_name=("partner", "first"),
            n_screens=("comboscore", "count"),
            n_cell_lines=("sampleName", "nunique"),
            n_tissues=("tissue", "nunique"),
            median_comboscore=("comboscore", "median"),
            mean_comboscore=("comboscore", "mean"),
            sd_comboscore=("comboscore", "std"),
            iqr_lo_comboscore=("comboscore", lambda s: float(np.nanpercentile(s, 25))),
            iqr_hi_comboscore=("comboscore", lambda s: float(np.nanpercentile(s, 75))),
            pct_positive_cs=("comboscore", lambda s: float((s.dropna() > 0).mean())),
            pct_strong_synergy_cs50=("comboscore", lambda s: float((s.dropna() >= 50).mean())),
            pct_antagonistic_cs_neg20=("comboscore", lambda s: float((s.dropna() <= -20).mean())),
            median_zip=("zip", "median"),
            mean_zip=("zip", "mean"),
            median_loewe=("loewe", "median"),
            median_hsa=("hsa", "median"),
        )
        .query("n_cell_lines >= 30")
        .sort_values(["median_comboscore", "mean_comboscore"], ascending=[False, False])
        .reset_index(drop=True)
    )
    almanac_summary["rank_by_median_cs"] = np.arange(1, len(almanac_summary) + 1)
    almanac_summary["rank_by_mean_cs"] = (
        almanac_summary["mean_comboscore"].rank(ascending=False, method="min").astype(int)
    )
    almanac_summary["percentile_median_cs"] = (
        100.0 * (len(almanac_summary) - almanac_summary["rank_by_median_cs"] + 1) / len(almanac_summary)
    )
    almanac_summary["in_cisprotect_panel"] = almanac_summary["partner_upper"].isin(panel_set)

    # One-sample Wilcoxon signed-rank test vs 0 (additivity) for each partner across NCI-60 cell lines
    p_vs_zero = []
    for p in almanac_summary["partner_upper"]:
        vals = almanac.loc[almanac["partner_upper"] == p, "comboscore"].dropna().values
        if len(vals) >= 10:
            _, pv = stats.wilcoxon(vals)
        else:
            pv = np.nan
        p_vs_zero.append(pv)
    almanac_summary["wilcoxon_p_vs_0"] = p_vs_zero
    almanac_summary.to_csv(RESULTS_DIR / "synergxdb_cisplatin_nci_almanac_all100.csv", index=False)

    print(f"\n[2/4] NCI-ALMANAC Cisplatin benchmark: {len(almanac_summary)} FDA oncology partners (n>=30 NCI-60 lines)")
    print("  Overall NCI-ALMANAC Cisplatin background median ComboScore:", f"{almanac['comboscore'].median():+.1f}")
    panel_hits = almanac_summary[almanac_summary["in_cisprotect_panel"]].copy()
    print("\n  CisProtect panel matches in NCI-ALMANAC:")
    print(
        panel_hits[
            [
                "partner_name",
                "rank_by_median_cs",
                "rank_by_mean_cs",
                "n_cell_lines",
                "median_comboscore",
                "mean_comboscore",
                "pct_positive_cs",
                "pct_strong_synergy_cs50",
                "wilcoxon_p_vs_0",
            ]
        ].to_string(index=False)
    )

    # Head-to-head paired NCI-60 statistical tests: VORINOSTAT vs AMIFOSTINE & vs all other 99 drugs
    print("\n[3/4] Head-to-head NCI-60 statistical verification:")
    vor = almanac[almanac["partner_upper"] == "VORINOSTAT"][["sampleName", "tissue", "comboscore", "zip"]].rename(
        columns={"comboscore": "vor_cs", "zip": "vor_zip"}
    )
    ami = almanac[almanac["partner_upper"] == "AMIFOSTINE"][["sampleName", "tissue", "comboscore", "zip"]].rename(
        columns={"comboscore": "ami_cs", "zip": "ami_zip"}
    )
    paired = vor.merge(ami, on=["sampleName", "tissue"], how="inner").dropna(subset=["vor_cs", "ami_cs"])
    diff = paired["vor_cs"] - paired["ami_cs"]
    t_stat, t_p = stats.ttest_rel(paired["vor_cs"], paired["ami_cs"])
    w_stat, w_p = stats.wilcoxon(paired["vor_cs"], paired["ami_cs"])
    print(
        f"  Paired NCI-60 cell lines (n={len(paired)}): VORINOSTAT med={paired['vor_cs'].median():+.1f} (mean={paired['vor_cs'].mean():+.1f}) "
        f"vs AMIFOSTINE med={paired['ami_cs'].median():+.1f} (mean={paired['ami_cs'].mean():+.1f}) | "
        f"mean Δ={diff.mean():+.1f} | paired t={t_stat:.2f} (p={t_p:.2e}) | Wilcoxon p={w_p:.2e} | "
        f"VOR > AMI in {(diff > 0).sum()}/{len(paired)} ({100*(diff > 0).mean():.1f}%) cell lines!"
    )

    # VORINOSTAT vs all other 99 NCI-ALMANAC Cisplatin drugs (cell-line level Mann-Whitney U)
    others = almanac[almanac["partner_upper"] != "VORINOSTAT"]["comboscore"].dropna().values
    vor_vals = vor["vor_cs"].dropna().values
    u_stat, u_p = stats.mannwhitneyu(vor_vals, others, alternative="greater")
    print(
        f"  VORINOSTAT (n={len(vor_vals)}) vs all other 99 NCI-ALMANAC Cisplatin drugs (n={len(others)} screens): "
        f"med {np.median(vor_vals):+.1f} vs {np.median(others):+.1f} | Mann-Whitney U p={u_p:.2e}"
    )

    # Tissue-by-tissue breakdown for VORINOSTAT + CISPLATIN vs AMIFOSTINE + CISPLATIN
    tissue_rows = []
    for tissue, grp in vor.groupby("tissue"):
        ami_g = ami[ami["tissue"] == tissue]
        tissue_rows.append(
            {
                "tissue": tissue,
                "vor_n_lines": len(grp),
                "vor_median_cs": round(float(grp["vor_cs"].median()), 1),
                "vor_mean_cs": round(float(grp["vor_cs"].mean()), 1),
                "vor_pct_pos": round(float((grp["vor_cs"] > 0).mean()), 3),
                "vor_pct_strong50": round(float((grp["vor_cs"] >= 50).mean()), 3),
                "ami_n_lines": len(ami_g),
                "ami_median_cs": round(float(ami_g["ami_cs"].median()), 1) if len(ami_g) else np.nan,
                "ami_mean_cs": round(float(ami_g["ami_cs"].mean()), 1) if len(ami_g) else np.nan,
            }
        )
    tissue_df = pd.DataFrame(tissue_rows).sort_values("vor_median_cs", ascending=False)
    tissue_df.to_csv(RESULTS_DIR / "synergxdb_vorinostat_vs_amifostine_by_tissue.csv", index=False)
    print("\n  NCI-60 tissue-lineage breakdown (VORINOSTAT vs AMIFOSTINE + CISPLATIN):")
    print(tissue_df.to_string(index=False))

    # Platinum specificity check: Cisplatin vs Carboplatin vs Oxaliplatin for Vorinostat (id=106) and Amifostine (id=5)
    print("\n[4/4] Platinum specificity check (Cisplatin vs Carboplatin vs Oxaliplatin in NCI-ALMANAC):")
    plat_rows = []
    for pname, pid in [("CISPLATIN", CISPLATIN_ID), ("CARBOPLATIN", CARBOPLATIN_ID), ("OXALIPLATIN", OXALIPLATIN_ID)]:
        for dname, did in [("VORINOSTAT", 106), ("AMIFOSTINE", 5), ("DEXRAZOXANE", 28), ("ALLOPURINOL", 3), ("RUXOLITINIB", 343)]:
            sub = fetch_pair(pid, did)
            sub_alm = sub[sub["sourceName"] == "NCI-ALMANAC"] if not sub.empty else pd.DataFrame()
            if not sub_alm.empty:
                cs = sub_alm["comboscore"].dropna()
                _, w_p0 = stats.wilcoxon(cs) if len(cs) >= 10 else (np.nan, np.nan)
                plat_rows.append(
                    {
                        "platinum": pname,
                        "partner": dname,
                        "n_lines": int(sub_alm["sampleName"].nunique()),
                        "median_comboscore": round(float(cs.median()), 1),
                        "mean_comboscore": round(float(cs.mean()), 1),
                        "pct_pos": round(float((cs > 0).mean()), 3),
                        "pct_ge50": round(float((cs >= 50).mean()), 3),
                        "wilcoxon_p_vs_0": float(w_p0),
                    }
                )
    plat_df = pd.DataFrame(plat_rows)
    plat_df.to_csv(RESULTS_DIR / "synergxdb_platinum_specificity.csv", index=False)
    print(plat_df.to_string(index=False))

    # Save MIT-MELANOMA overlap summary too
    mit = cisp[(cisp["sourceName"] == "MIT-MELANOMA") & (cisp["partner_upper"].isin(panel_set))]
    if not mit.empty:
        mit_agg = mit.groupby("partner_upper", as_index=False).agg(
            n_lines=("sampleName", "nunique"),
            median_bliss=("bliss", "median"),
            median_loewe=("loewe", "median"),
            median_hsa=("hsa", "median"),
        )
        print("\n  MIT-MELANOMA Cisplatin panel overlap (note: no ComboScore/ZIP reported in MIT-MELANOMA):")
        print(mit_agg.to_string(index=False))

    # Save paired VOR vs AMI cell-line table for plotting
    paired.to_csv(RESULTS_DIR / "synergxdb_vorinostat_vs_amifostine_paired_nci60.csv", index=False)
    print("\nSaved all SYNERGxDB NCI-ALMANAC synergy tables to results/!")


if __name__ == "__main__":
    main()
