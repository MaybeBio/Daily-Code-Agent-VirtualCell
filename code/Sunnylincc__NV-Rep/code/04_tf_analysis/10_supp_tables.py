"""Step 10 (Windows, nvrep environment). Assemble the supplementary tables S1-S7 of the
manuscript into one Excel workbook, from the CSV files the earlier steps already wrote.

Every sheet is built from a file on disk. Steps that have not been run yet are skipped and
listed at the end, so the workbook can be regenerated at any time as more results arrive.

Output
    results/Supplementary_Tables.xlsx        one sheet per table, plus a Contents sheet

Usage
    conda activate nvrep
    cd NV-Rep/04_tf_analysis
    python 10_supp_tables.py
"""
import _paths as _P  # shared folders, see _paths.py
from pathlib import Path

import pandas as pd

ROOT = _P.ROOT
RES = ROOT / "results"
PROC = ROOT / "data" / "processed"
OUT = RES / "Supplementary_Tables.xlsx"

missing, sheets = [], {}       # sheet name -> (dataframe, caption)


def take(name, path, caption, index=True, rename=None, cols=None):
    """Read one CSV into a sheet; record it as missing if the step has not been run."""
    if not path.exists():
        missing.append(f"{name:28s} needs {path.relative_to(ROOT)}")
        return
    df = pd.read_csv(path, index_col=0 if index else None)
    if rename:
        df = df.rename(columns=rename)
    if cols:
        df = df[[c for c in cols if c in df.columns]]
    if index:
        df = df.reset_index()
    sheets[name] = (df, caption)
    print(f"    {name:28s} {len(df):6,d} rows")


# ---------------------------------------------------------------- S1  type survival
s1 = RES / "04_tf_activity" / "type_survival_2w.csv"
cnt_f = PROC / "type_counts_by_timepoint.csv"
if s1.exists():
    surv = pd.read_csv(s1, index_col=0)
    if cnt_f.exists():
        cnt = pd.read_csv(cnt_f, index_col=0)
        keep = [c for c in ("control", "2w") if c in cnt.columns]
        surv = surv.join(cnt[keep].rename(columns={"control": "n_cells_control", "2w": "n_cells_2w"}))
    surv = surv.sort_values(surv.columns[0]).reset_index()
    surv.columns = ["RGC_type"] + list(surv.columns[1:])
    sheets["S1_type_survival"] = (surv, "Relative survival at 2 weeks for each RGC type, with cell counts.")
    print(f"    {'S1_type_survival':28s} {len(surv):6,d} rows")
else:
    missing.append(f"{'S1_type_survival':28s} needs results/04_tf_activity/type_survival_2w.csv")

# ---------------------------------------------------------------- S2-S7
take("S2_TF_activity_survival", RES / "04_tf_activity" / "tf_activity_vs_survival.csv",
     "Association between baseline TF activity and type survival across 43 RGC types (CollecTRI).")
take("S3_RGC_regulons", RES / "05_rgc_regulons" / "regulon_summary.csv",
     "RGC-supported regulon test and re-test in the 39 types not used in Fig. 6.")
take("S4_sensitivity", RES / "05b_sensitivity" / "sensitivity_summary.csv",
     "Recovery of each candidate TF across the 32 sensitivity settings.")
take("S5a_TRRUST", RES / "04t_trrust_mouse" / "tf_activity_vs_survival.csv",
     "Replication with the mouse TRRUST v2 network.")
take("S5b_pySCENIC", RES / "06_pyscenic" / "tf_activity_vs_survival.csv",
     "Replication with regulons learned de novo by pySCENIC.")
take("S6_injury_induced", RES / "08_injury_induced" / "tf_injury_vs_survival.csv",
     "Injury-induced change in TF activity (12 h to 2 d minus control) against type survival.")
take("S7a_knockout_promoter", RES / "09_celloracle_ko" / "ko_summary.csv",
     "In silico knockout with the mm10 promoter motif base network.")
take("S7b_knockout_collectri", RES / "09_celloracle_ko_collectri" / "ko_summary.csv",
     "In silico knockout with the CollecTRI base network.")
take("S7c_knockout_by_type", RES / "09_celloracle_ko_collectri" / "ko_per_type.csv",
     "Per-type knockout effect, CollecTRI base network.", index=False)
take("S8_consensus", RES / "06_pyscenic" / "consensus_all_methods.csv",
     "Support for each candidate TF across all methods (source of Table 1).")
take("S9_network_comparison", RES / "09_network_comparison" / "network_comparison.csv",
     "Agreement of the in silico knockout between the two base networks.")

# ---------------------------------------------------------------- write
if not sheets:
    raise SystemExit("No result files found. Run the earlier steps first.")

RES.mkdir(parents=True, exist_ok=True)
contents = pd.DataFrame({"Sheet": list(sheets), "Content": [c for _, c in sheets.values()],
                         "Rows": [len(df) for df, _ in sheets.values()]})
try:
    with pd.ExcelWriter(OUT, engine="openpyxl") as xl:
        contents.to_excel(xl, sheet_name="Contents", index=False)
        for name, (df, _) in sheets.items():
            df.to_excel(xl, sheet_name=name[:31], index=False)
except ModuleNotFoundError:
    raise SystemExit("openpyxl is missing. Install it with:  python -m pip install openpyxl")

print(f"\n[1] wrote {OUT}  ({len(sheets)} sheets)")
if missing:
    print(f"\n[2] not yet available ({len(missing)}), re-run this script after those steps finish:")
    for m in missing:
        print("   ", m)
