"""
v6.5 rendition = v6.4b with COMPLETE knockout coverage.

Why: the original knockout plan (v6) only included genes that passed the tractability gate at the time.
v6.3 onward admit genes with top-tier genetic evidence even when tractability is unproven, and those genes
had never been knocked out - they scored 0 on the knockout component without having been tested. The
supplemental run (out/v6/isp_plan_extra.csv: 207 genes, 585 gene-label knockouts, both models) fills that gap.

Nothing under out/v6 is modified. out/v6.5 links to the v6 inputs; out/v6.5/isp holds the original knockout
results (links) plus the supplemental chunks (100-111). Knockout scores are recomputed there with the same
v6 code, then the v6.4 list is rebuilt (anchor 0.80 by default).

  python target_pipeline_v6_5.py [--anchor 0.80]
"""
import argparse
from pathlib import Path

import numpy as np
import pandas as pd

import target_pipeline_v6 as p

OUT5 = Path("out/v6.5")
p.OUT = OUT5
p.ISP_DIR = OUT5 / "isp"

import target_pipeline_v6_3 as q  # noqa: E402
import target_pipeline_v6_4 as v4  # noqa: E402


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--anchor", type=float, default=0.80)
    ap.add_argument("--skip-score", action="store_true")
    a = ap.parse_args()
    if not a.skip_score:
        p.cmd_isp_score(None)
    top, c = v4.build(anchor=a.anchor)
    top.reset_index()[["rank", "gene"]].to_csv(OUT5 / "final_top100.csv", index=False)
    ev = ["rank", "tier", "tractability_open", "final", "direction", "best_label", "lfc", "padj", "labels_up", "de_pct", "reg_score",
          "reg_role", "reg_evidence", "genetics", "gwas_ibd", "gwas_cd", "gwas_uc", "rare_variant", "mouse_ko",
          "indication_genetics", "cci", "cci_top_interaction", "pert", "isp_z", "isp_n_models", "isp_models_supporting",
          "isp_best_label", "fm", "fm_static_pct", "fm_inflamed_pct", "max_det_focus", "det_ratio", "top_other_label",
          "expression_exception", "drug", "modality", "tract_basis", "clinical_precedent"]
    top[[x for x in ev if x in top]].to_csv(OUT5 / "final_top100_evidence.csv")
    c.sort_values("final", ascending=False).reset_index().to_csv(OUT5 / "ranking_details.csv", index=False)
    untested = [g for g in top.index if not bool(top.at[g, "isp_tested"])]
    print(f"[v6.5] weights {v4.W} | anchor {a.anchor}")
    print(f"[v6.5] tier A {int(top.tier.str.startswith('A').sum())}, tier B {int(top.tier.str.startswith('B').sum())}, "
          f"tractability open {int(top.tractability_open.sum())}, knockout-tested {int(top.isp_tested.sum())}/100; "
          f"untested: {' '.join(untested)}")
    print(" ".join(f"{r}.{g}" for g, r in top["rank"].items()))
    q.evaluate(top.index, "v6.5")
    for n, f in (("v6.4b", "out/v6.4b/final_top100.csv"), ("v6.2.2", "out/v6/final_top100.csv")):
        old = pd.read_csv(f)["gene"].tolist()
        q.evaluate(old, n)
        print(f"   vs {n}: in {' '.join(g for g in top.index if g not in old)} | out {' '.join(g for g in old if g not in top.index)}")


if __name__ == "__main__":
    main()
