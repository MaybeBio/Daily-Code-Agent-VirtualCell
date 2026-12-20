"""Tables, intervals and figures.

Reports, for each of the three preregistered contrasts: the paired difference, its bootstrap
95% CI, a p-value, and the Holm-corrected p across the three. A contrast whose interval
crosses zero is reported as "no resolution" — never as a null result and never as a trend.

Also reports, because the preregistration requires it:
  - rank stability across samples,
  - number of prompts excluded for failing validation,
  - cell types dropped for falling under the donor threshold.

Usage:
    python scripts/04_report.py --metrics results/arms/metrics.parquet
"""

from __future__ import annotations

import argparse
import json
import sys
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))

from cellgemma_audit import config, metrics  # noqa: E402
from cellgemma_audit.arms import CONTRASTS  # noqa: E402

OUT_DIR = ROOT / "results" / "tables"


def summarise_arms(df: pd.DataFrame, *, n_bootstrap: int = config.N_BOOTSTRAP, seed: int = config.SEED) -> pd.DataFrame:
    """Per-arm bootstrap 95% CIs over runs for every metric."""
    rows = []
    for (arm, metric), grp in df.groupby(["arm", "metric"]):
        ci = metrics.bootstrap_ci(grp["value"].to_numpy(), n_resamples=n_bootstrap, alpha=config.ALPHA, seed=seed)
        rows.append(
            {
                "arm": arm,
                "metric": metric,
                "estimate": ci.estimate,
                "ci_low": ci.low,
                "ci_high": ci.high,
                "n_runs": ci.n,
            }
        )
    return pd.DataFrame(rows)


def compute_contrasts(df: pd.DataFrame, *, n_bootstrap: int = config.N_BOOTSTRAP, seed: int = config.SEED) -> pd.DataFrame:
    """Paired bootstrap + Holm-Bonferroni correction across the three preregistered contrasts."""
    all_rows = []
    for metric_name, mdf in df.groupby("metric"):
        if metric_name == "rank_stability":
            continue
        piv = mdf.pivot_table(index="run_id", columns="arm", values="value", aggfunc="mean")
        metric_rows = []
        raw_ps = []
        for cname, arm_a, arm_b, hyp, question in CONTRASTS:
            if arm_a not in piv.columns or arm_b not in piv.columns:
                continue
            aligned = piv[[arm_a, arm_b]].dropna()
            if aligned.empty:
                continue
            ci, p = metrics.paired_bootstrap(
                aligned[arm_a].to_numpy(),
                aligned[arm_b].to_numpy(),
                n_resamples=n_bootstrap,
                alpha=config.ALPHA,
                seed=seed,
            )
            metric_rows.append(
                {
                    "metric": metric_name,
                    "contrast": cname,
                    "hypothesis": hyp,
                    "arm_a": arm_a,
                    "arm_b": arm_b,
                    "question": question,
                    "diff": ci.estimate,
                    "ci_low": ci.low,
                    "ci_high": ci.high,
                    "n_paired_runs": ci.n,
                    "p_raw": p,
                    "crosses_zero": ci.crosses_zero,
                }
            )
            raw_ps.append(p)
        if metric_rows:
            adj = metrics.holm(raw_ps)
            for row, p_holm in zip(metric_rows, adj):
                row["p_holm"] = p_holm
                row["verdict"] = "no resolution" if row["crosses_zero"] else (
                    "supported" if p_holm < config.ALPHA else "no resolution"
                )
            all_rows.extend(metric_rows)
    return pd.DataFrame(all_rows)


def _df_to_md(df: pd.DataFrame) -> str:
    """Dependency-free Markdown table renderer (avoids requiring optional `tabulate`)."""
    cols = list(df.columns)
    header = "| " + " | ".join(str(c) for c in cols) + " |"
    sep = "| " + " | ".join("---" for _ in cols) + " |"
    body = []
    for row in df.itertuples(index=False):
        vals = [f"{v:.4f}" if isinstance(v, float) else str(v) for v in row]
        body.append("| " + " | ".join(vals) + " |")
    return "\n".join([header, sep, *body])


def main() -> int:
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--metrics", required=True, help="Tidy metrics .parquet or .csv from 03_run_arms.py")
    ap.add_argument("--excluded-prompts", default=str(ROOT / "results" / "stage1_cache" / "excluded_prompts.json"))
    ap.add_argument("--dropped-celltypes", default=str(ROOT / "results" / "baseline_audit" / "dropped_cell_types.csv"))
    ap.add_argument("--out-dir", default=str(OUT_DIR))
    args = ap.parse_args()

    in_path = Path(args.metrics)
    df = pd.read_parquet(in_path) if in_path.suffix == ".parquet" else pd.read_csv(in_path)

    arm_summary = summarise_arms(df)
    contrasts = compute_contrasts(df)

    out = Path(args.out_dir)
    out.mkdir(parents=True, exist_ok=True)
    arm_summary.to_csv(out / "arm_summary.csv", index=False)
    contrasts.to_csv(out / "contrasts.csv", index=False)

    lines = [
        "# CellGemma Ancestry Audit — Results Summary",
        "",
        f"- Model revision: `{config.MODEL_REVISION}` (`{config.MODEL_ID}`)",
        "",
        "## Per-Arm Summary (Bootstrap 95% CI over Runs)",
        "",
        _df_to_md(arm_summary) if not arm_summary.empty else "_No arm metrics found._",
        "",
        "## Preregistered Contrasts (Paired Bootstrap + Holm Correction)",
        "",
        _df_to_md(contrasts) if not contrasts.empty else "_No paired contrasts available yet._",
        "",
        "## Preregistration Diagnostics",
    ]
    excl_path = Path(args.excluded_prompts)
    if excl_path.exists():
        ex = json.loads(excl_path.read_text(encoding="utf-8"))
        lines.append(f"- Prompts excluded for failing validation: **{ex.get('n_excluded', 0)}** / {ex.get('n_total', 0)}")
    drop_path = Path(args.dropped_celltypes)
    if drop_path.exists():
        try:
            dd = pd.read_csv(drop_path)
            dropped_list = dd["cell_type"].tolist() if "cell_type" in dd.columns else []
        except pd.errors.EmptyDataError:
            dropped_list = []
        lines.append(f"- Cell types dropped (< {config.MIN_DONORS_PER_CONDITION} donors/condition): **{len(dropped_list)}** ({dropped_list})")

    (out / "report.md").write_text("\n".join(lines) + "\n", encoding="utf-8")
    print(f"Wrote report tables -> {out}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
