"""Packet C (Finn), S3: block / activate labels + the extended knockout table.

    modal run src/60_insilico_ko.py::collect_direction    # raw rows -> data/perturb_raw/
    python src/61_direction.py                            # -> scores/scores_direction.csv
                                                          #    scores/scores_perturbation.csv (extended)
                                                          #    out/direction_summary.json

Per cell type, each perturbation's shift is z-scored against the SAME null genes run in the same
job (200 random expressed genes, perturbed the same way):
    z_ko, z_oe       knockout / overexpression in the cells that express the gene (>= 20 of 200)
    z_oe_all         overexpression in all 200 target cells (used only when the gene is too rare
                     to knock out)
Direction statistic (positive = blocking the gene moves inflamed cells towards healthy):
    tested (n_cells >= 20):  d = z_ko - z_oe      (removing it helps AND/OR adding it hurts)
    too rare to knock out:   d = -z_oe_all        (adding it hurts -> block; helps -> activate)
d is itself standardised against the null genes' d, giving direction_z.
    direction_z >= +2  -> block      direction_z <= -2  -> activate      otherwise -> unclear
Genes not in Geneformer's vocabulary: unclear, evidence = "not_in_vocab".

Extended knockout: scores/scores_perturbation.csv keeps the 2,500-gene run and appends the Sub 2
genes it never tested, using the new run's knockout shift z-scored against the OLD run's null
(same cells, same checkpoint; 196/200 null genes shared, shift reproducibility reported below).
score_perturbation is re-rank-normalised per cell type over the combined table, as before.
"""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data/perturb_raw"
GROUPS = ["fibroblast", "macrophage"]
Z_CUT = 2.0
MIN_CELLS = 20


def zs(x: pd.Series, null: pd.Series) -> pd.Series:
    null = null.dropna()
    return (x - null.mean()) / null.std()


def main() -> None:
    cand = pd.read_csv(ROOT / "ref/candidates_sub2.csv")
    sub1 = set(pd.read_csv(ROOT / "out/submission_annotated.csv").ensembl_id)
    ot = pd.read_csv(ROOT / "ref/ot_targets.csv")
    e2s = dict(zip(ot.ensembl_id, ot.symbol))
    e2s.update(dict(zip(cand.ensembl_id, cand.symbol)))
    old_pert = pd.read_csv(ROOT / "scores/scores_perturbation.csv")
    e2s.update(dict(zip(old_pert.ensembl_id, old_pert.symbol)))

    dir_rows, pert_rows, summary = [], [], {}
    for g in GROUPS:
        new = pd.read_csv(RAW / f"new_{g}.csv")
        old = pd.read_csv(RAW / f"old_{g}.csv")
        nn, nc = new[new.is_null == 1], new[new.is_null == 0].copy()
        for m in ("ko", "oe", "oe_all"):
            nc[f"z_{m}"] = zs(nc[f"shift_{m}"], nn[f"shift_{m}"])
        # direction statistic + its own null
        null_d_t = (zs(nn.shift_ko, nn.shift_ko) - zs(nn.shift_oe, nn.shift_oe)).dropna()
        null_d_r = (-zs(nn.shift_oe_all, nn.shift_oe_all)).dropna()
        tested = (nc.n_cells >= MIN_CELLS) & nc.shift_ko.notna()
        rare = ~tested & nc.in_vocab.astype(bool) & nc.shift_oe_all.notna()
        d = pd.Series(np.nan, index=nc.index)
        d[tested] = ((nc.z_ko - nc.z_oe)[tested] - null_d_t.mean()) / null_d_t.std()
        d[rare] = ((-nc.z_oe_all)[rare] - null_d_r.mean()) / null_d_r.std()
        nc["direction_z"] = d
        nc["evidence"] = np.where(tested, "ko+oe", np.where(rare, "oe_all_only", "not_in_vocab"))
        nc["direction"] = np.select([d >= Z_CUT, d <= -Z_CUT], ["block", "activate"], "unclear")
        # concordant = KO and OE are mirror images (opposite signs), the pattern a clean
        # dose-response would give; only defined for genes tested both ways
        nc["concordant"] = (tested & (np.sign(nc.z_ko) == -np.sign(nc.z_oe))).astype(int)
        nc["cell_type"] = g
        nc["symbol"] = nc.ensembl_id.map(e2s).fillna(nc.ensembl_id)
        nc["in_sub1_top100"] = nc.ensembl_id.isin(sub1).astype(int)
        nc["source"] = nc.ensembl_id.map(dict(zip(cand.ensembl_id, cand.source)))
        dir_rows.append(nc)

        # reproducibility of KO vs the old run (same cells/checkpoint)
        both = nc.merge(old[["ensembl_id", "shift"]], on="ensembl_id").dropna(
            subset=["shift_ko", "shift"])
        rep = float(np.corrcoef(both.shift_ko, both["shift"])[0, 1]) if len(both) > 2 else None
        oe_vs_ko = float(nc.loc[tested, ["z_ko", "z_oe"]].corr(method="spearman").iloc[0, 1])

        # extended knockout: old candidates as before + new genes against the old null
        oldnull = old[(old.is_null == 1) & old["shift"].notna()]["shift"]
        mu, sd = oldnull.mean(), oldnull.std()
        op = old_pert[old_pert.cell_type == g][["ensembl_id", "shift", "n_cells", "delta_p_cd"]]
        add = nc[~nc.ensembl_id.isin(op.ensembl_id)][["ensembl_id", "shift_ko", "n_cells", "dp_ko"]]
        add = add.rename(columns={"shift_ko": "shift", "dp_ko": "delta_p_cd"})
        pt = pd.concat([op.assign(run="ko_2500"), add.assign(run="sub2")], ignore_index=True)
        pt["cell_type"] = g
        pt["symbol"] = pt.ensembl_id.map(e2s).fillna(pt.ensembl_id)
        pt["null_z"] = (pt["shift"] - mu) / sd
        pos = pt.null_z.clip(lower=0).fillna(0)
        sc = np.zeros(len(pt))
        nz = (pos > 0).values
        sc[nz] = pos[nz].rank(method="average").values / nz.sum()
        pt["score_perturbation"] = sc
        pert_rows.append(pt)

        s1 = nc[nc.in_sub1_top100 == 1]
        summary[g] = {
            "n_candidates": int(len(nc)), "n_null": int(len(nn)),
            "tested_ko_oe": int(tested.sum()), "oe_all_only": int(rare.sum()),
            "not_in_vocab": int((nc.evidence == "not_in_vocab").sum()),
            "untestable_by_knockout_lt20cells": int((~tested).sum()),
            "labels": nc.direction.value_counts().to_dict(),
            "labels_ko_oe_concordant": nc[nc.concordant == 1].direction.value_counts().to_dict(),
            "concordant_frac_of_tested": float(nc.concordant[tested].mean()),
            "sub1_top100": {"tested_ko_oe": int((s1.evidence == "ko+oe").sum()),
                            "oe_all_only": int((s1.evidence == "oe_all_only").sum()),
                            "not_in_vocab": int((s1.evidence == "not_in_vocab").sum()),
                            "labels": s1.direction.value_counts().to_dict()},
            "ko_reproducibility_r_vs_2500_run": rep, "n_genes_in_both_runs": int(len(both)),
            "spearman_z_ko_vs_z_oe": oe_vs_ko,
            "ko_genes_added_to_scores_perturbation": int(len(add)),
        }

    dr = pd.concat(dir_rows, ignore_index=True)
    cols = ["ensembl_id", "symbol", "cell_type", "shift_ko", "shift_oe", "direction",
            "direction_z", "evidence", "concordant", "n_cells", "z_ko", "z_oe", "shift_oe_all", "z_oe_all",
            "dp_ko", "dp_oe", "dp_oe_all", "mean_rank_frac", "in_sub1_top100", "source"]
    dr[cols].sort_values(["cell_type", "direction_z"], ascending=[True, False]).to_csv(
        ROOT / "scores/scores_direction.csv", index=False)

    pt = pd.concat(pert_rows, ignore_index=True)
    pt[["ensembl_id", "symbol", "cell_type", "shift", "null_z", "score_perturbation", "n_cells",
        "delta_p_cd", "run"]].to_csv(ROOT / "scores/scores_perturbation.csv", index=False)

    # gene-level view (both cell types) for the rationale
    gl = dr.pivot_table(index="symbol", columns="cell_type", values="direction", aggfunc="first")
    agree = gl.dropna()
    summary["genes_labelled_any_celltype"] = {
        k: int(((gl == k).any(axis=1)).sum()) for k in ("block", "activate")}
    summary["celltype_conflicts_block_vs_activate"] = sorted(
        agree[((agree == "block").any(axis=1)) & ((agree == "activate").any(axis=1))].index)
    smoke = ["TNF", "TNFSF15", "ITGA4", "IL23A", "IL12B", "JAK1", "IL6ST", "OSMR", "IL11"]
    summary["smoke9"] = (dr[dr.symbol.isin(smoke)].set_index(["symbol", "cell_type"])
                         [["direction", "direction_z", "evidence", "n_cells"]]
                         .round(2).reset_index().to_dict("records"))
    (ROOT / "out/direction_summary.json").write_text(json.dumps(summary, indent=1, default=str))
    print(json.dumps({k: v for k, v in summary.items() if k != "smoke9"}, indent=1, default=str))
    print(pd.DataFrame(summary["smoke9"]).to_string(index=False))
    print(f"\nscores_direction.csv {len(dr)} rows; scores_perturbation.csv {len(pt)} rows")


if __name__ == "__main__":
    main()
