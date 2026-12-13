#!/usr/bin/env python
"""Phase B of the identity preregistration: the recovery of the compound, by condition and CROSSED.

The preregistration (`preregistrations/compound-identity.md`, section 4) demands comparing Success
with the correct cell against the swapped cell. `analysis_identity.py` gives the global
(Success 0.903, p=0.0001 over the 100 runs); this breaks it down.

Three measures:
  - only `normal` (baseline of tahoe, 60 runs)
  - only `cell_swapped` (baseline of k562, 40 runs)
  - **CROSSED**: each `normal` run is ranked by its similarity to the `cell_swapped`
    runs of each compound. If it works, the chemistry signature survives the cell
    change, which is the question of phase B in its cleanest form.

Same null as the preregistration: permute the labels leaving the similarities fixed.

Usage:  .venv/Scripts/python.exe -I scripts/identity_by_condition.py [n_perm]
"""
import sys, os, json, glob, random, statistics

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import analysis_identity as ai

N_PERM = int(sys.argv[1]) if len(sys.argv) > 1 else 10000
SEMILLA = 20261205


def carga():
    out = []
    for f in sorted(glob.glob("results/identity/r_*.json")):
        d = json.load(open(f, encoding="utf-8"))
        if not d.get("salida"):
            continue
        fir = ai.firma(d["salida"])
        if not fir:
            continue
        out.append((str(d.get("compuesto")), d.get("condicion"), fir))
    return out


def cruzada(consulta, galeria):
    """query and gallery are lists of (label, signature). They are never compared with each other."""
    comps = sorted({e for e, _f in galeria})
    K = len(comps)
    ex, rr = [], []
    for eq, fq in consulta:
        sim = {}
        for c in comps:
            otras = [f for e, f in galeria if e == c]
            sim[c] = statistics.mean(ai.jaccard(fq, f) for f in otras) if otras else -1.0
        mio = sim.get(eq, -1.0)
        mejores = sum(1 for c in comps if sim[c] > mio)
        empates = sum(1 for c in comps if sim[c] == mio) - 1
        r = mejores + 1 + empates / 2
        ex.append(1 - (r - 1) / (K - 1)); rr.append(1 / r)
    return statistics.mean(ex), statistics.mean(rr)


def nulo_cruzada(consulta, galeria, n_perm):
    rnd = random.Random(SEMILLA)
    s_obs, m_obs = cruzada(consulta, galeria)
    peor = 0; nulos = []
    etq_g = [e for e, _f in galeria]
    for _ in range(n_perm):
        p = etq_g[:]; rnd.shuffle(p)
        g2 = [(p[i], galeria[i][1]) for i in range(len(galeria))]
        s, _m = cruzada(consulta, g2)
        nulos.append(s); peor += (s >= s_obs)
    nulos.sort()
    return s_obs, m_obs, (peor + 1) / (n_perm + 1), statistics.mean(nulos), \
        (nulos[int(.025 * n_perm)], nulos[int(.975 * n_perm)])


def main():
    datos = carga()
    print(f"{len(datos)} runs with signature | per condition: "
          f"{ {c: sum(1 for _e, cc, _f in datos if cc == c) for c in sorted({x[1] for x in datos})} }")
    print(f"null permutations: {N_PERM}")
    print()
    for cond in ("normal", "cell_swapped"):
        sub = [(e, f) for e, c, f in datos if c == cond]
        etq = [e for e, _f in sub]; fir = [f for _e, f in sub]
        r = ai.con_nulo(etq, fir, n_perm=N_PERM, semilla=SEMILLA)
        print(f"{cond:18s} n={len(sub):3d}  Success {r['success']:.3f}  "
              f"(null {r['nulo_success']:.3f}, CI95 {r['nulo_ic95'][0]:.3f}-{r['nulo_ic95'][1]:.3f})"
              f"  p={r['p_success']:.4g}  MRR {r['mrr']:.3f}")
    print()
    cons = [(e, f) for e, c, f in datos if c == "normal"]
    gale = [(e, f) for e, c, f in datos if c == "cell_swapped"]
    s, m, p, nm, ic = nulo_cruzada(cons, gale, N_PERM)
    print(f"CROSSED (query: {len(cons)} tahoe runs; gallery: {len(gale)} of k562)")
    print(f"  Success {s:.3f}  (null {nm:.3f}, CI95 {ic[0]:.3f}-{ic[1]:.3f})  p={p:.4g}  MRR {m:.3f}")
    print()
    print("Reading according to the preregistration (section 4): if the recovery does NOT fall when the")
    print("cell is changed, the model predicts the compound without looking at it, and that touches the 4-bit question.")
    json.dump({"n_perm": N_PERM}, open("results/identity_by_condition.json", "w"), indent=1)


if __name__ == "__main__":
    main()
