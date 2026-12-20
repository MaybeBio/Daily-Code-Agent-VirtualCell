"""Validate a handover file against the contracts in CLAUDE.md.

Usage:
    python3 src/check_contract.py scores/scores_expression.csv
    python3 src/check_contract.py scores/scores_priors.csv
    python3 src/check_contract.py scores/scores_perturbation.csv
    python3 src/check_contract.py scores/scores_circuit.csv
    python3 src/check_contract.py scores/scores_direction.csv
    python3 src/check_contract.py scores/blacklist_counts.csv
    python3 src/check_contract.py out/submission.csv

The contract is chosen from the file name. Prints OK, or a list of problems and exits 1.
"""
from __future__ import annotations

import re
import sys
from pathlib import Path

import pandas as pd

ENSEMBL_RE = re.compile(r"^ENSG\d{11}$")

CONTRACTS = {
    "scores_expression": {
        "columns": ["ensembl_id", "symbol", "cell_type", "pct_expressing", "log2fc", "pval",
                    "rho_trend", "score_specificity", "score_disease", "score_trend"],
        "key": ["ensembl_id", "cell_type"],
        "unit": ["pct_expressing", "score_specificity", "score_disease", "score_trend"],
        "enums": {"cell_type": {"fibroblast", "macrophage"}},
    },
    "scores_priors": {
        "columns": ["ensembl_id", "symbol", "gen_IBD", "gen_CD", "gen_UC", "l2g_IBD", "l2g_CD",
                    "l2g_UC", "twas_hit", "score_genetic", "clin_max_phase", "clin_ibd",
                    "score_clinical", "tract_class", "tract_multiplier"],
        "key": ["ensembl_id"],
        "unit": ["gen_IBD", "gen_CD", "gen_UC", "l2g_IBD", "l2g_CD", "l2g_UC",
                 "score_genetic", "score_clinical"],
        "enums": {"twas_hit": {0, 1}, "clin_ibd": {0, 1},
                  "clin_max_phase": {0, 0.5, 1, 2, 3, 4},
                  "tract_class": {"receptor_enzyme", "secreted", "other", "none"},
                  "tract_multiplier": {1.0, 0.8, 0.5, 0.0}},
    },
    "scores_perturbation": {
        "columns": ["ensembl_id", "symbol", "cell_type", "shift", "null_z", "score_perturbation"],
        "key": ["ensembl_id", "cell_type"],
        "unit": ["score_perturbation"],
        "enums": {"cell_type": {"fibroblast", "macrophage"}},
    },
    "scores_circuit": {
        "columns": ["ensembl_id", "symbol", "cell_type", "partner_symbol", "direction",
                    "score_circuit"],
        "key": ["ensembl_id", "cell_type"],
        "unit": ["score_circuit"],
        "enums": {"cell_type": {"fibroblast", "macrophage"},
                  "direction": {"macrophage->fibroblast", "fibroblast->macrophage",
                                "monocyte->fibroblast", "monocyte->macrophage"}},
    },
    "scores_direction": {
        "columns": ["ensembl_id", "symbol", "cell_type", "shift_ko", "shift_oe", "direction"],
        "key": ["ensembl_id", "cell_type"],
        "unit": [],
        "enums": {"cell_type": {"fibroblast", "macrophage"},
                  "direction": {"block", "activate", "unclear"}},
    },
    "blacklist_counts": {
        "columns": ["class", "pattern", "n_removed"],
        "key": ["class", "pattern"],
        "unit": [],
        "enums": {},
    },
    "submission": {
        "columns": ["rank", "gene"],
        "key": ["gene"],
        "unit": [],
        "enums": {},
    },
}

TRACT_MAP = {"receptor_enzyme": 1.0, "secreted": 0.8, "other": 0.5, "none": 0.0}
BLACKLIST_RE = re.compile(r"^(RPL|RPS(?!6K)|MT-|IGH|IGK|IGL|HLA-|LINC)|-AS1$")


def pick_contract(path: Path) -> str:
    stem = path.stem
    for name in CONTRACTS:
        if stem.startswith(name):
            return name
    raise SystemExit(f"No contract matches file name '{path.name}'. "
                     f"Expected one of: {', '.join(CONTRACTS)}")


def check(df: pd.DataFrame, name: str) -> list[str]:
    c = CONTRACTS[name]
    errs: list[str] = []

    missing = [col for col in c["columns"] if col not in df.columns]
    extra = [col for col in df.columns if col not in c["columns"]]
    if missing:
        errs.append(f"missing columns: {missing}")
        return errs  # nothing else is meaningful
    if extra:
        print(f"  note: extra columns allowed but ignored by merge: {extra}")

    if df.empty:
        errs.append("file has no rows")
        return errs

    if df[c["key"]].duplicated().any():
        n = int(df[c["key"]].duplicated().sum())
        errs.append(f"{n} duplicate rows on key {c['key']}")

    if "ensembl_id" in df.columns:
        bad = df.loc[~df["ensembl_id"].astype(str).str.match(ENSEMBL_RE), "ensembl_id"]
        if len(bad):
            errs.append(f"{len(bad)} malformed ensembl_id (want ENSG + 11 digits, no version), "
                        f"e.g. {bad.head(3).tolist()}")

    if "symbol" in df.columns and df["symbol"].isna().any():
        errs.append(f"{int(df['symbol'].isna().sum())} rows with blank symbol")

    for col in c["unit"]:
        s = pd.to_numeric(df[col], errors="coerce")
        if s.isna().any():
            errs.append(f"{col}: {int(s.isna().sum())} NaN / non-numeric values (use 0 for no evidence)")
        elif (s < 0).any() or (s > 1).any():
            errs.append(f"{col}: values outside [0,1] (min {s.min():.3g}, max {s.max():.3g})")

    for col, allowed in c["enums"].items():
        vals = set(df[col].dropna().unique())
        try:
            vals = {float(v) for v in vals} if all(isinstance(a, (int, float)) for a in allowed) else vals
            allowed_cmp = {float(a) for a in allowed} if all(isinstance(a, (int, float)) for a in allowed) else allowed
        except (TypeError, ValueError):
            allowed_cmp = allowed
        bad = vals - allowed_cmp
        if bad:
            errs.append(f"{col}: unexpected values {sorted(map(str, bad))[:5]} (allowed {sorted(map(str, allowed))})")

    # contract-specific checks
    if name == "scores_expression":
        low = df["pct_expressing"] < 0.10
        leaked = df.loc[low, ["score_specificity", "score_disease", "score_trend"]].sum(axis=1) > 0
        if leaked.any():
            errs.append(f"{int(leaked.sum())} rows with pct_expressing < 0.10 but non-zero scores")
        for col in ["score_specificity", "score_disease", "score_trend"]:
            if (pd.to_numeric(df[col], errors="coerce") > 0).mean() < 0.01:
                errs.append(f"{col}: <1% of rows non-zero — scoring probably broken")

    if name == "scores_priors":
        mism = df["tract_class"].map(TRACT_MAP) != df["tract_multiplier"].astype(float)
        if mism.any():
            errs.append(f"{int(mism.sum())} rows where tract_multiplier doesn't match tract_class")
        if (df["score_genetic"] > 0).sum() < 50:
            errs.append("fewer than 50 genes with genetic evidence — pull probably failed")
        if (df["score_clinical"] > 0).sum() < 20:
            errs.append("fewer than 20 genes with clinical precedence — pull probably failed")
        known = {"TNF", "IL23A", "IL12B", "IL11", "ITGA4", "OSMR", "IL6ST", "JAK1"}
        dropped = df[df["symbol"].isin(known) & (df["tract_class"] == "none")]["symbol"].tolist()
        if dropped:
            errs.append(f"known targets classed as tract 'none' (would be dropped): {dropped}")

    if name == "submission":
        if len(df) != 100:
            errs.append(f"{len(df)} rows, need exactly 100")
        ranks = pd.to_numeric(df["rank"], errors="coerce")
        if sorted(ranks.dropna().astype(int).tolist()) != list(range(1, len(df) + 1)):
            errs.append("ranks are not exactly 1..N with no gaps")
        if df["gene"].isna().any() or (df["gene"].astype(str).str.strip() == "").any():
            errs.append("blank gene identifiers")
        hits = df.loc[df["gene"].astype(str).str.match(BLACKLIST_RE), "gene"].tolist()
        if hits:
            errs.append(f"blacklisted genes in submission: {hits}")
        smoke = {"TNF", "TNFSF15", "ITGA4", "IL23A", "IL12B", "JAK1", "IL6ST", "OSMR", "IL11"}
        present = smoke & set(df["gene"].astype(str))
        print(f"  smoke test: {len(present)}/{len(smoke)} known targets present {sorted(present)}")
        if not present:
            errs.append("smoke test failed: no known IBD targets — check gene-ID join, blacklist, tractability")

    return errs


def main() -> None:
    if len(sys.argv) != 2:
        raise SystemExit(__doc__)
    path = Path(sys.argv[1])
    name = pick_contract(path)
    df = pd.read_csv(path)
    print(f"[{name}] {path} — {len(df):,} rows")
    errs = check(df, name)
    if errs:
        print("FAIL")
        for e in errs:
            print(f"  - {e}")
        sys.exit(1)
    print("OK")


if __name__ == "__main__":
    main()
