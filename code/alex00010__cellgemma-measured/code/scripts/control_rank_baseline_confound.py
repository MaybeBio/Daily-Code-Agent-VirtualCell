"""Rank and baseline are CONFOUNDED in the real runs: how much it matters.

Why this script exists (cold review of 07/12/2026)
------------------------------------------------------------
`variance_split.py` splits the variance of the delta over a COUNTERFACTUAL GRID: each
list position x each baseline, with the two marginals independent. That answers "if I
moved the rank leaving the baseline still, how much would the number change", which is the good question
for knowing what to read from an answer. But it is NOT the distribution a real run lives in:
the model names the most expressed genes first, so rank and baseline go together, and over the
OBSERVED pairs the split can be different.

This does not refute the 85-91 %: it bounds it. Here we measure
  1. the size of the confound: rho(rank, baseline) in the observed pairs;
  2. what each factor contributes to the observed delta, each one removing the other (partial Spearman).

CRITERION, written before running it: this is a BOUND, not a headline, so there is no threshold
that is passed or failed. What is written in the report is the number that comes out, with its sign, and
the repo's sentence goes on to lead with the DELTA UNITS (which do not depend on any split).
If the baseline partial came out LARGER than the rank one in both decoders, then the
grid headline would have to be marked as "counterfactual only" on all the front pages.

    .venv/Scripts/python.exe -I scripts/control_rank_baseline_confound.py [runs_folder]
"""
import json, os, sys
import numpy as np
import torch

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_decoder import carga
from verify_real_sign import celula
from variance_split import corridas
from average_ranks import spearman, parcial


def deltas(dec, filas, basales):
    F = np.asarray(filas, dtype=np.float32)
    C = np.asarray(basales, dtype=np.float32)
    with torch.no_grad():
        return dec(torch.from_numpy(F), torch.from_numpy(C)).numpy().flatten().astype(float)


def main():
    carpeta = sys.argv[1] if len(sys.argv) > 1 else "results/identity"
    print(f"folder: {carpeta}\n")
    res = {}
    for ds in ("tahoe", "k562"):
        dec = carga(ds)
        genes, base = celula(ds)
        cs = corridas(carpeta, ds, genes, base, None)
        if not cs:
            print(f"{ds}: no usable runs\n")
            continue
        res[ds] = {"corridas": len(cs)}
        print(f"=== decoder {ds} · {len(cs)} runs")
        for etiq, sel in (("subidos", 0), ("bajados", 1)):
            filas, bas = [], []
            for p_up, p_dn, b in cs:
                bloque = p_up if sel == 0 else p_dn
                if not bloque:
                    continue
                n_up = len(p_up)
                trozo = b[:n_up] if sel == 0 else b[n_up:]
                filas.extend(bloque)
                bas.extend(list(trozo))
            if len(filas) < 50:
                print(f"  {etiq}: only {len(filas)} genes, skipped")
                continue
            filas = np.asarray(filas, dtype=np.float32)
            bas = np.asarray(bas, dtype=float)
            puesto = filas[:, 1].astype(float)           # the rank within its block
            d = deltas(dec, filas, bas)
            r_pb = spearman(puesto, bas)
            r_dp, r_db = spearman(d, puesto), spearman(d, bas)
            p_dp = parcial(d, puesto, [bas])
            p_db = parcial(d, bas, [puesto])
            print(f"  {etiq}: {len(d)} genes")
            print(f"    confusion   rho(rank, basal)          = {r_pb:+.3f}")
            print(f"    raw         rho(delta, rank)          = {r_dp:+.3f}   "
                  f"rho(delta, basal) = {r_db:+.3f}")
            print(f"    partial     rho(delta, rank | basal)  = {p_dp:+.3f}   "
                  f"rho(delta, basal | rank) = {p_db:+.3f}")
            gana = "puesto" if abs(p_dp) >= abs(p_db) else "basal"
            print(f"    in the observed pairs, the one that rules is: {gana}")
            res[ds][etiq] = {"genes": len(d), "rho_puesto_basal": r_pb,
                             "rho_delta_puesto": r_dp, "rho_delta_basal": r_db,
                             "parcial_delta_puesto": p_dp, "parcial_delta_basal": p_db,
                             "manda": gana}
        print()
    gana_basal = [ds for ds, v in res.items()
                  if v.get("subidos", {}).get("manda") == "basal"]
    print("READING: rank and baseline are confounded in the real runs, so the "
          "split\n  85-91 / 1 % has to be read as what it is: a COUNTERFACTUAL GRID. "
          "The comparison\n  that does not depend on that (the rank moves the delta 17-23 times more than "
          "the cell, in\n  delta units) is the one that should go first on the front pages.")
    print(f"  Decoders where basal rules in the observed pairs: "
          f"{len(gana_basal)} of {len(res)} ({', '.join(gana_basal) or 'none'})")
    os.makedirs("results", exist_ok=True)
    with open("results/control_rank_baseline_confound.json", "w", encoding="utf-8") as f:
        json.dump(res, f, indent=1, ensure_ascii=False)
    print("  -> results/control_rank_baseline_confound.json")


if __name__ == "__main__":
    main()
