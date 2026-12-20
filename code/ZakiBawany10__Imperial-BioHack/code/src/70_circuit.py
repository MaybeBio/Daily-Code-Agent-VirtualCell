"""Packet C (Finn), S1: signalling circuit channel (macrophage <-> fibroblast).

    python src/70_circuit.py        # -> scores/scores_circuit.csv, out/circuit_pairs.csv

Input
- ref/lr_db/cellphonedb_v5/*.csv: CellPhoneDB v5 (ventolab/cellphonedb-data, master), downloaded
  23:30 Sat. Only directionality == "Ligand-Receptor" rows (partner_a = ligand, partner_b =
  receptor). Multi-subunit partners (e.g. OSMR = OSMR + IL6ST; IL23 = IL23A + IL12B) are expanded
  via complex_input.csv; UniProt -> Ensembl via gene_input.csv.
- ref/pseudobulk_group_means.csv: mean logCPM per cell-type group x condition (Zaki, Z11).
- ref/pct_expressing_group.csv: fraction of a group's cells expressing each gene (Zaki, Z11).

Method (one score per pair and direction; sender S, receiver R in {macrophage, fibroblast}, S != R)
- A partner's level in a group/condition = MIN over its subunits (CellPhoneDB convention: a complex
  is only as available as its scarcest subunit). Same for pct_expressing.
- Expression filter: ligand expressed in >= 10% of sender cells AND receptor in >= 10% of receiver
  cells (the same 10% filter as the expression channels).
- dL = ligand logCPM, CD_inflamed - Healthy, in the sender (must be > 0: the signal rises).
  Rl = receptor logCPM in inflamed receivers; dR = receptor rise, CD_inflamed - Healthy.
  pair_raw = dL x Rl x (1 + max(dR, 0)).
  i.e. (ligand rise in inflamed senders) x (receptor level, boosted by its rise, on inflamed receivers).
- Senders: macrophage, fibroblast AND monocyte; receivers: macrophage, fibroblast. Directions
  macrophage<->fibroblast, monocyte->fibroblast, monocyte->macrophage.
  Monocytes were added as SENDERS ONLY (decided 00:55 Sun after src/72_circuit_experiments.py:
  +26 qualifying pairs, 24 of them not OSM, 77% of added ligands in Hallmark inflammation sets vs
  33% baseline and 20% for a matched loosening of the filter). Monocyte genes are never scored
  as targets and are not folded into the macrophage group.
- Every subunit gene of both partners inherits the pair score, under the cell type it is expressed
  in (ligand genes -> sender, receptor genes -> receiver), for macrophage and fibroblast only.
  A gene's score is its best pair; the partner and direction of that pair are recorded.
- score_circuit = rank-normalise the positive raw scores onto (0, 1] across all rows; 0 = no
  qualifying pair. Genes in no qualifying pair are absent (= 0 at merge).
No p-values: the slim tables have no per-donor variance, and this channel is a rank score.
"""
from __future__ import annotations

from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DB = ROOT / "ref/lr_db/cellphonedb_v5"
MIN_PCT = 0.10
GROUPS = ["macrophage", "fibroblast"]           # receivers, and the only cell types scored
SENDERS = ["macrophage", "fibroblast", "monocyte"]  # monocyte added 00:55 Sun (option a)


def load_db() -> pd.DataFrame:
    inter = pd.read_csv(DB / "interaction_input.csv")
    genes = pd.read_csv(DB / "gene_input.csv")
    cplx = pd.read_csv(DB / "complex_input.csv")
    u2e: dict[str, list[str]] = genes.groupby("uniprot")["ensembl"].apply(
        lambda s: sorted(set(s.dropna()))).to_dict()
    ucols = [c for c in cplx.columns if c.startswith("uniprot_")]
    c2u = {r.complex_name: [u for u in r[ucols] if isinstance(u, str)] for _, r in cplx.iterrows()}

    def subunits(p: str) -> list[list[str]] | None:
        """List of subunits, each a list of Ensembl IDs (alternatives for that UniProt)."""
        us = c2u.get(p, [p])
        out = [u2e.get(u, []) for u in us]
        return out if us and all(out) else None

    lr = inter[inter.directionality == "Ligand-Receptor"].copy()
    lr["L"] = lr.partner_a.map(subunits)
    lr["R"] = lr.partner_b.map(subunits)
    n0 = len(lr)
    lr = lr.dropna(subset=["L", "R"])
    print(f"CellPhoneDB v5: {len(inter)} interactions, {n0} ligand-receptor, "
          f"{len(lr)} with all subunits mapped to Ensembl")
    return lr[["partner_a", "partner_b", "interactors", "classification", "L", "R"]]


def parse_args(argv=None):
    import argparse
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--pct-mode", choices=["pooled", "inflamed"], default="pooled",
                    help="pooled: %% of all the group's cells (ref/pct_expressing_group.csv, "
                         "default). inflamed: %% of the group's CD_inflamed cells "
                         "(ref/pct_expressing_group_condition.csv, src/71_pct_by_condition.py)")
    ap.add_argument("--min-pct", type=float, default=MIN_PCT)
    ap.add_argument("--senders", default=",".join(SENDERS))
    ap.add_argument("--receivers", default=",".join(GROUPS))
    ap.add_argument("--out-dir", default=None,
                    help="EXPERIMENT mode: write pairs.csv + scores.csv here; never touches "
                         "scores/scores_circuit.csv or out/circuit_pairs.csv")
    return ap.parse_args(argv)


def main(argv=None) -> pd.DataFrame:
    args = parse_args(argv)
    senders = args.senders.split(",")
    receivers = args.receivers.split(",")
    means = pd.read_csv(ROOT / "ref/pseudobulk_group_means.csv")
    if args.pct_mode == "pooled":
        pct = pd.read_csv(ROOT / "ref/pct_expressing_group.csv").set_index("group")
    else:
        pc = pd.read_csv(ROOT / "ref/pct_expressing_group_condition.csv")
        pct = pc[pc.condition == "CD_inflamed"].drop(columns=["condition", "n_cells"]).set_index(
            "group")
    expr = means.set_index(["group", "condition"]).drop(columns="n_samples")
    ot = pd.read_csv(ROOT / "ref/ot_targets.csv")
    e2s = dict(zip(ot.ensembl_id, ot.symbol))
    atlas = set(expr.columns)
    lr = load_db()

    def partner_stats(subs, group):
        """(level_healthy, level_inflamed, pct, genes) using the best-expressed alternative per
        subunit, then MIN across subunits. None if any subunit is absent from the atlas."""
        lv_h, lv_i, pc, gs = [], [], [], []
        for alts in subs:
            alts = [a for a in alts if a in atlas]
            if not alts:
                return None
            g = max(alts, key=lambda a: expr.at[(group, "CD_inflamed"), a])
            lv_h.append(expr.at[(group, "Healthy"), g])
            lv_i.append(expr.at[(group, "CD_inflamed"), g])
            pc.append(pct.at[group, g] if g in pct.columns else 0.0)
            gs.append(g)
        return min(lv_h), min(lv_i), min(pc), gs

    rows = []
    directions = [(S, Rc) for S in senders for Rc in receivers if S != Rc]
    for _, r in lr.iterrows():
        for S, Rc in directions:
            L = partner_stats(r.L, S)
            R = partner_stats(r.R, Rc)
            if L is None or R is None:
                continue
            dL = L[1] - L[0]
            dR = R[1] - R[0]
            ok = (L[2] >= args.min_pct) and (R[2] >= args.min_pct) and dL > 0 and R[1] > 0
            raw = dL * R[1] * (1 + max(dR, 0)) if ok else 0.0
            rows.append({
                "pair": f"{r.partner_a}->{r.partner_b}", "interactors": r.interactors,
                "classification": r.classification, "direction": f"{S}->{Rc}",
                "sender": S, "receiver": Rc,
                "ligand_genes": "+".join(e2s.get(g, g) for g in L[3]),
                "receptor_genes": "+".join(e2s.get(g, g) for g in R[3]),
                "ligand_ids": L[3], "receptor_ids": R[3],
                "ligand_pct": L[2], "receptor_pct": R[2],
                "ligand_healthy": L[0], "ligand_inflamed": L[1], "dL": dL,
                "receptor_healthy": R[0], "receptor_inflamed": R[1], "dR": dR,
                "pass_filter": ok, "pair_raw": raw})
    pairs = pd.DataFrame(rows).sort_values("pair_raw", ascending=False)
    out_pairs = pairs.drop(columns=["ligand_ids", "receptor_ids"])
    if args.out_dir:
        od = ROOT / args.out_dir
        od.mkdir(parents=True, exist_ok=True)
        pairs_path, scores_path = od / "pairs.csv", od / "scores.csv"
    else:
        pairs_path, scores_path = ROOT / "out/circuit_pairs.csv", ROOT / "scores/scores_circuit.csv"
    print(f"config: pct={args.pct_mode} directions={directions}")
    out_pairs.to_csv(pairs_path, index=False)
    q = pairs[pairs.pair_raw > 0]
    print(f"pair-directions evaluated {len(pairs)}, qualifying {len(q)} "
          f"({q.direction.value_counts().to_dict()})")

    # gene attribution: best qualifying pair per gene x cell type
    g_rows = []
    for _, p in q.iterrows():
        for side, ids, ct, partner in (("ligand", p.ligand_ids, p.sender, p.receptor_genes),
                                       ("receptor", p.receptor_ids, p.receiver, p.ligand_genes)):
            if ct not in GROUPS:  # monocytes are senders only: their genes are never targets
                continue
            for g in ids:
                g_rows.append({"ensembl_id": g, "symbol": e2s.get(g, g), "cell_type": ct,
                               "partner_symbol": partner, "direction": p.direction,
                               "role": side, "pair": p.interactors, "pair_raw": p.pair_raw})
    g = (pd.DataFrame(g_rows).sort_values("pair_raw", ascending=False)
         .drop_duplicates(["ensembl_id", "cell_type"]))
    g["score_circuit"] = g.pair_raw.rank(method="average") / len(g)
    g = g.sort_values("score_circuit", ascending=False)
    cols = ["ensembl_id", "symbol", "cell_type", "partner_symbol", "direction", "score_circuit",
            "role", "pair", "pair_raw"]
    g[cols].to_csv(scores_path, index=False)
    print(f"wrote {scores_path.relative_to(ROOT)}: {len(g)} rows, {g.ensembl_id.nunique()} genes "
          f"({g.cell_type.value_counts().to_dict()})")
    print("\nTop 25 pair-directions:")
    print(q.head(25)[["direction", "interactors", "ligand_pct", "dL", "receptor_inflamed", "dR",
                      "pair_raw"]].to_string(index=False, float_format="%.3f"))

    # sanity: known macrophage <-> fibroblast axes, reported, never tuned for
    known = ["OSM-", "IL1B-", "TNF-", "IL6-", "TGFB1-", "PDGFB-", "IL11-", "CXCL12-", "CCL2-",
             "SPP1-", "TNFSF15-"]
    print("\nKnown axes (best rank among all pair-directions; macrophage->fibroblast unless noted):")
    pairs = pairs.reset_index(drop=True)
    for k in known:
        hit = pairs[pairs.interactors.str.startswith(k)]
        if hit.empty:
            print(f"  {k:9s} not in DB / not mapped")
            continue
        b = hit.iloc[0]
        print(f"  {k:9s} rank {hit.index[0] + 1:5d}  {b.direction:24s} {b.interactors:22s} "
              f"raw {b.pair_raw:.3f} pass={b.pass_filter} ligand_pct {b.ligand_pct:.2f} "
              f"dL {b.dL:+.2f} receptor_pct {b.receptor_pct:.2f}")
    return pairs


if __name__ == "__main__":
    main()
