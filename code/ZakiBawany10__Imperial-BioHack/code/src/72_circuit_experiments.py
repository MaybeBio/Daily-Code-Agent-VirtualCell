"""Packet C (Finn): does fixing the circuit's expression filter add signal broadly, or only OSM?

    python src/72_circuit_experiments.py     # -> out/circuit_experiments/{<config>/, summary.csv,
                                             #    added_pairs.csv}

Never writes scores/scores_circuit.csv. Configs (all via src/70_circuit.py --out-dir):
  baseline   10% filter on % of ALL the group's cells (pooled over conditions)  = current channel
  b          10% filter on % of the group's CD_INFLAMED cells (src/71_pct_by_condition.py)
  a          baseline + monocyte as an extra sender (monocyte -> fibroblast / macrophage)
  control    pooled filter loosened until it admits as many pairs as (b): tests whether (b) is
             better than simply lowering the threshold
Decision rule (set before running): a fix that adds signal broadly beyond OSM -> OSMR = a real bias,
take it; one that only rescues OSM -> reject, keep the baseline and say so in the rationale.
"Signal" is measured against an outside reference, not picked by us: the share of qualifying pairs
whose ligand is in an MSigDB Hallmark inflammation set (Inflammatory Response, TNF-alpha via NF-kB,
IL-6/JAK/STAT3, Interferon Gamma Response).
"""
from __future__ import annotations

import contextlib
import importlib.util
import io
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "out/circuit_experiments"
spec = importlib.util.spec_from_file_location("circuit", ROOT / "src/70_circuit.py")
circuit = importlib.util.module_from_spec(spec)
spec.loader.exec_module(circuit)

HALL = pd.read_csv(ROOT / "ref/cache/msigdb_hallmark_2020.csv")
INFL = set(HALL[HALL.term.isin(["Inflammatory Response", "TNF-alpha Signaling via NF-kB",
                                "IL-6/JAK/STAT3 Signaling",
                                "Interferon Gamma Response"])].symbol)
KEY = ["interactors", "direction"]


def run(name: str, *flags: str) -> pd.DataFrame:
    # 70_circuit.py's default now includes monocyte senders (option a, adopted); the experiment's
    # baseline is the pre-adoption macrophage <-> fibroblast channel, so pin it unless overridden
    if "--senders" not in flags:
        flags = ("--senders", "macrophage,fibroblast", *flags)
    with contextlib.redirect_stdout(io.StringIO()):
        p = circuit.main([*flags, "--out-dir", f"out/circuit_experiments/{name}"])
    return p


def qual(p: pd.DataFrame) -> pd.DataFrame:
    return p[p.pair_raw > 0]


def infl_share(q: pd.DataFrame) -> float:
    if q.empty:
        return float("nan")
    hit = q.ligand_genes.str.split("+").apply(lambda gs: any(g in INFL for g in gs))
    return float(hit.mean())


def describe(name, p, base_q, extra=None):
    q = qual(p)
    kq, kb = set(map(tuple, q[KEY].values)), set(map(tuple, base_q[KEY].values))
    added = q[[tuple(x) in kq - kb for x in q[KEY].values]]
    lost = base_q[[tuple(x) in kb - kq for x in base_q[KEY].values]]
    osm = added.interactors.str.startswith("OSM-")
    genes = lambda d: set("+".join(d.ligand_genes.tolist() + d.receptor_genes.tolist()).split("+"))
    row = {"config": name, "qualifying": len(q), "added": len(added),
           "added_excl_OSM": int((~osm).sum()), "OSM_pairs_added": int(osm.sum()),
           "lost": len(lost), "genes_scored": len(genes(q)) if len(q) else 0,
           "new_genes": len(genes(q) - genes(base_q)),
           "infl_share_all": infl_share(q), "infl_share_added": infl_share(added),
           "median_dL_added": float(added.dL.median()) if len(added) else np.nan}
    if extra:
        row.update(extra)
    return row, added.assign(config=name), lost.assign(config=name)


def main() -> None:
    base = run("baseline")
    bq = qual(base)
    rows, adds, losts = [], [], []
    r, a, l = describe("baseline", base, bq)
    rows.append(r)

    pb = run("b_inflamed_pct", "--pct-mode", "inflamed")
    r, a, l = describe("b_inflamed_pct", pb, bq)
    rows.append(r), adds.append(a), losts.append(l)
    n_b = len(qual(pb))

    pa = run("a_monocyte_sender", "--senders", "macrophage,fibroblast,monocyte")
    r, a, l = describe("a_monocyte_sender", pa, bq)
    rows.append(r), adds.append(a), losts.append(l)

    # control: loosen the pooled threshold until it admits about as many pairs as (b)
    best = None
    for t in np.round(np.arange(0.10, 0.0, -0.005), 3):
        pc = run(f"control_pooled_{t:.3f}", "--min-pct", str(t))
        n = len(qual(pc))
        if best is None or abs(n - n_b) < abs(best[1] - n_b):
            best = (t, n, pc)
        if n >= n_b:
            break
    t, n, pc = best
    r, a, l = describe("control_pooled_loosened", pc, bq, {"control_threshold": t})
    rows.append(r), adds.append(a), losts.append(l)

    summ = pd.DataFrame(rows)
    summ.to_csv(OUT / "summary.csv", index=False)
    cols = ["config", "direction", "interactors", "ligand_pct", "receptor_pct", "dL",
            "receptor_inflamed", "dR", "pair_raw"]
    pd.concat(adds)[cols].sort_values(["config", "pair_raw"], ascending=[True, False]).to_csv(
        OUT / "added_pairs.csv", index=False)
    pd.concat(losts)[cols].to_csv(OUT / "lost_pairs.csv", index=False)
    pd.set_option("display.width", 200)
    print(summ.to_string(index=False, float_format="%.3f"))
    print(f"\nHallmark inflammation ligand sets: {len(INFL)} genes")
    for c in ("b_inflamed_pct", "a_monocyte_sender", "control_pooled_loosened"):
        d = pd.concat(adds)
        d = d[d.config == c]
        print(f"\n== added by {c} ({len(d)}) ==")
        print(d[cols[1:]].head(40).to_string(index=False, float_format="%.2f"))


if __name__ == "__main__":
    main()
