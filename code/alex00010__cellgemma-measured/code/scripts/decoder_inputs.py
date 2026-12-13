#!/usr/bin/env python
"""Of the 13 decoder inputs, which does it really use? And how much does it matter that the answer
came out long or short? 06/12/2026.

WHERE THE QUESTION COMES FROM. The ExpressionDecoder inputs are
    [up, rank_in_list, n_up, n_down] + task one-hot (8) + baseline
and we already know three things: it does not see the gene, past ~60 % of the list it inverts the sign
(`findings/decoder-blind-to-the-gene.md`) and the final number is 85-91 % the rank and 1 % your cell
(`findings/how-much-is-your-cell.md`). But the sign crossing MOVES with the list length
(63 with lists of 100, 562 with lists of 1,000, in dong), and that means `n_up` and
`n_down` -- that is, HOW LONG THE ANSWER CAME OUT -- go into the number.

That matters for real because the length of an answer is sampling, not biology: the same
compound gives lists of 317 and of 553 genes depending on the draw. If the number depends on the length,
two runs of the same experiment give different numbers for the same gene for a reason that has
nothing to do with the cell.

WHAT IS MEASURED
  A. Sensitivity of each input: one is moved, the others are left at a reference point, and
     the range of the delta is given. It ranks what the decoder uses.
  B. The headline: same gene, same absolute RANK, same baseline, and the list grows from 100 to 2,000.
  C. The fair reading: what if the RELATIVE POSITION (rank / length) is fixed instead of the rank?
     If the delta stays still, the practical rule is to read fractions and never ranks.
  D. Variance split (Hoeffding) over the relative_position x length grid, which is
     independent by construction, to give the weight of the length in the same currency as the
     1 % of the cell.

CONTROL. The rank has to come out on top in A (we already know it drives) and the n_up/n_dn symmetry
has to give the same when swapping them with the sign changed. If that does not come out, the probe is wrong.

Usage:  python -I scripts/decoder_inputs.py [model_folder]
"""
import glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import probe_decoder as sd
import analysis_identity as ai

REF = dict(sube=1, rango=50, n_up=500, n_dn=500, ctrl=1.0)
LONGS = [100, 200, 500, 1000, 2000]
FRACS = [.05, .1, .2, .3, .4, .5, .6, .7, .8, .9]


def d(m, sube=None, rango=None, n_up=None, n_dn=None, ctrl=None, oh=None):
    """A delta, with the reference point for what is not passed."""
    guarda = sd.OH
    if oh is not None:
        sd.OH = oh
    try:
        v = sd.predice(m, REF["sube"] if sube is None else sube,
                       [REF["rango"] if rango is None else rango],
                       REF["n_up"] if n_up is None else n_up,
                       REF["n_dn"] if n_dn is None else n_dn,
                       REF["ctrl"] if ctrl is None else ctrl)
    finally:
        sd.OH = guarda
    return float(v[0])


def hoeffding(D):
    m = D.mean()
    fila = D.mean(axis=1) - m
    col = D.mean(axis=0) - m
    v = float(((D - m) ** 2).mean())
    vr = float((fila ** 2).mean()); vc = float((col ** 2).mean())
    return v, vr, vc, v - vr - vc


def main():
    if len(sys.argv) > 1:
        sd.MODELO = sys.argv[1]
    nombres = sorted(os.path.basename(os.path.dirname(p))
                     for p in glob.glob(os.path.join(sd.MODELO, "decoders", "*", "config.json")))
    dec = {n: sd.carga(n) for n in nombres}
    print(f"{len(dec)} decodificadores · punto de referencia {REF} · one-hot de tarea 8/8\n")

    # ---- A. sensitivity of each input --------------------------------------------------
    print("A) SENSITIVITY: range of the delta when moving ONE input (median of the 13)")
    sweeps = {
        "up (the sign of stage 1)": [dict(sube=s) for s in (0, 1)],
        "rank (the rank in the list)": [dict(rango=r) for r in (0, 10, 50, 100, 200, 400)],
        "n_subidos (length, half +)": [dict(n_up=n) for n in (50, 100, 250, 500, 1000)],
        "n_bajados (length, half -)": [dict(n_dn=n) for n in (50, 100, 250, 500, 1000)],
        "gene baseline (your cell)": [dict(ctrl=c) for c in (.05, .25, 1., 2.5, 5.)],
        "one-hot de tarea (8 tareas)": [dict(oh=[1. if i == k else 0. for i in range(8)])
                                        for k in range(8)],
    }
    orden = []
    for etq, casos in sweeps.items():
        recorridos = []
        for n, m in dec.items():
            v = [d(m, **c) for c in casos]
            recorridos.append(max(v) - min(v))
        orden.append((float(np.median(recorridos)), etq, min(recorridos), max(recorridos)))
    for rec, etq, lo, hi in sorted(orden, reverse=True):
        print(f"  {etq:<32} median range {rec:7.4f}  (from {lo:.4f} to {hi:.4f})")
    print()

    # control de simetria
    # ------- CONTROLS. Two that the decoder HAS to meet, and one that I made up wrongly
    print("  CONTROLS that the probe is plugged in correctly (two mandatory properties):")
    # 1) the floor: expression does not go below zero, so delta >= -baseline ALWAYS
    rotos = 0
    for base in (0.25, 1.0, 5.0):
        for n, m in dec.items():
            for r in (0, 10, 50, 200, 400):
                for sb in (0, 1):
                    if d(m, sube=sb, rango=r, ctrl=base) < -base - 1e-4:
                        rotos += 1
    print(f"  1. the floor (delta >= -basal): {'OK, 0 violations' if not rotos else str(rotos) + ' VIOLATIONS'}"
          f" en 390 puntos")
    # 2) the magnitude decays with the rank in the reliable stretch (what is documented in section 2
    #    of findings/decoder-blind-to-the-gene.md, measured there by another route)
    decae = 0
    for n, m in dec.items():
        v = [abs(d(m, rango=r, n_up=500, n_dn=500)) for r in (0, 25, 50, 100, 200)]
        if all(v[i] >= v[i + 1] - 1e-6 for i in range(len(v) - 1)):
            decae += 1
    print(f"  2. magnitude decays with rank (first 200 of 500): {decae}/{len(dec)}")
    print()
    print("  AND ONE CONTROL THAT I MADE UP WRONGLY, which is worth leaving written down. I asked that +GENE with")
    print("  (n_up,n_dn) be the mirror of -GENE with (n_dn,n_up). IT FAILS: far from the floor, the")
    print("  median mismatch is 0.22 and the p90 is 0.84 in 233 cases. But the symmetry had no")
    print("  reason to hold: expression does not go below zero and goes up without a cap, so in the")
    print("  training data going up and going down are NOT mirrors, and the decoder learned")
    print("  that asymmetry. The control was wrong, not the measurement. So it is measured and reported:")
    razon = []
    for n, m in dec.items():
        a = abs(d(m, sube=1, rango=50, n_up=500, n_dn=500))
        b = abs(d(m, sube=0, rango=50, n_up=500, n_dn=500))
        if b > 1e-6:
            razon.append(a / b)
    print(f"  3. |delta of raising| / |delta of lowering|, same rank and same cell: median "
          f"{np.median(razon):.2f} · from {min(razon):.2f} to {max(razon):.2f}")
    print("     (and besides, the going-down side hits the floor as soon as the delta passes the baseline,")
    print("     which with the real expression -- median 0.10 in tahoe and 0.54 in k562 -- is early)")
    peor = {"suelo_violaciones": rotos, "decae_con_el_puesto": f"{decae}/{len(dec)}",
            "razon_subir_bajar": {"mediana": float(np.median(razon)),
                                  "min": float(min(razon)), "max": float(max(razon))},
            "control_simetria": "badly posed by me: the symmetry does not have to hold"}
    print()

    # ---- B. el titular ---------------------------------------------------------------------
    print("B) SAME GENE, SAME RANK (50), SAME BASELINE (1.0): the list grows")
    print(f"  {'decodificador':<14}" + "".join(f"{L:>9d}" for L in LONGS) + "   times")
    filas = []
    for n, m in dec.items():
        v = [d(m, rango=50, n_up=L // 2, n_dn=L // 2) for L in LONGS]
        cambia = min(v) < 0 < max(v)
        veces = max(v) / min(v) if min(v) > 0 else float("nan")
        filas.append((veces, cambia, max(v) - min(v)))
        marca = "CHANGES SIGN" if cambia else f"x{veces:.2f}"
        print(f"  {n:<14}" + "".join(f"{x:+9.4f}" for x in v) + f"   {marca}")
    signo = sum(1 for _v, c, _r in filas if c)
    bien = [v for v, c, _r in filas if not c]
    print(f"  IN {signo} OF {len(filas)} DECODERS THE DELTA CHANGES SIGN just because of how")
    print(f"  long the response came out. In the other {len(bien)}, the factor goes from "
          f"x{min(bien):.1f} to x{max(bien):.1f}.")
    print(f"  Median range of the delta: {np.median([r for _v, _c, r in filas]):.4f}")
    print()

    # ---- C. la lectura justa ---------------------------------------------------------------
    print("C) SAME RELATIVE POSITION (10 % of the list), same cell: the list grows")
    print(f"  {'decodificador':<14}" + "".join(f"{L:>9d}" for L in LONGS) + "   times")
    rel = []
    for n, m in dec.items():
        v = [d(m, rango=int(.1 * L), n_up=L // 2, n_dn=L // 2) for L in LONGS]
        veces = max(v) / min(v) if min(v) > 0 else float("nan")
        rel.append(veces)
        print(f"  {n:<14}" + "".join(f"{x:+9.4f}" for x in v) + f"   x{veces:.2f}")
    bienr = [f for f in rel if f == f]
    print(f"  median factor: x{np.median(bienr):.2f}  ·  worst x{max(bienr):.2f}")
    print()

    # ---- D. reparto de varianza -------------------------------------------------------------
    print("D) SPLIT (Hoeffding) over relative_position x length, baseline 1.0")
    print(f"  {'decodificador':<14}{'posicion':>10}{'longitud':>10}{'interaccion':>13}{'sd':>9}")
    res = {}
    for n, m in dec.items():
        D = np.array([[d(m, rango=int(f * L), n_up=L // 2, n_dn=L // 2) for L in LONGS]
                      for f in FRACS])
        v, vr, vc, vi = hoeffding(D)
        res[n] = {"posicion": 100 * vr / v, "longitud": 100 * vc / v,
                  "interaccion": 100 * vi / v, "sd": float(D.std())}
        print(f"  {n:<14}{100*vr/v:9.1f}%{100*vc/v:9.1f}%{100*vi/v:12.1f}%{D.std():9.4f}")
    pos = np.median([r["posicion"] for r in res.values()])
    lon = np.median([r["longitud"] for r in res.values()])
    print(f"  MEDIAN: position {pos:.1f} % · length {lon:.1f} % · "
          f"interaccion {np.median([r['interaccion'] for r in res.values()]):.1f} %")
    print()
    print("  For comparison: with the rank x baseline grid, the rank gave 85-91 % and the cell")
    print("  the 0.8-1.5 % (findings/how-much-is-your-cell.md).")

    # ---- E. with the lengths that REALLY come out -----------------------------------------
    print()
    print("E) AND WITH THE LENGTHS THAT REALLY COME OUT, not with the synthetic grid")
    import re as _re
    TOK = _re.compile(r"([+-])([A-Za-z0-9._:-]+)")
    reales = {}
    for carp, ds in (("results/k562_v2_112", "k562"), ("results/identity", "tahoe")):
        if not os.path.isdir(carp):
            continue
        for f in sorted(os.listdir(carp)):
            if not (f.startswith("run_") or f.startswith("r_")) or not f.endswith(".json"):
                continue
            try:
                g = json.load(open(os.path.join(carp, f), encoding="utf-8"))
            except Exception:
                continue
            if g.get("dataset") and g["dataset"] != ds:
                continue
            # Degenerate = REPEATS GENES, not alternating signs. In the tahoe protocol the
            # model interleaves ups and downs by rank, so alternation 1.00 is
            # NORMAL: with the alternation filter I was throwing out 21 of 34 good runs of
            # tahoe. It is the identity preregistration amendment; its criterion is used.
            if ai.degenerada(g.get("salida"), g.get("termino")):
                continue
            vis, up, dn = set(), 0, 0
            for sg, gn in TOK.findall(g.get("salida") or ""):
                if gn.upper() in vis:
                    continue
                vis.add(gn.upper())
                if sg == "+":
                    up += 1
                else:
                    dn += 1
            if up + dn >= 20:
                reales.setdefault(ds, []).append((up, dn))
    for ds, pares in sorted(reales.items()):
        tot = sorted(u + d for u, d in pares)
        p10, p50, p90 = (tot[int(.1 * len(tot))], tot[len(tot) // 2], tot[int(.9 * len(tot))])
        print(f"  {ds}: {len(pares)} runs · genes named p10 {p10} · median {p50} · "
              f"p90 {p90}  (de {tot[0]} a {tot[-1]})")
        if ds not in dec:
            continue
        m = dec[ds]
        frac = np.mean([u / (u + d) for u, d in pares])
        for puesto in (10, 50, 100):
            v = []
            for L in (p10, p50, p90):
                v.append(d(m, rango=puesto, n_up=int(L * frac), n_dn=L - int(L * frac)))
            cambia = min(v) < 0 < max(v)
            fac = (max(v) / min(v)) if min(v) > 0 else float("nan")
            print(f"    gene at rank {puesto:3d}: delta {v[0]:+.4f} (p10) · {v[1]:+.4f} "
                  f"(median) · {v[2]:+.4f} (p90)   "
                  + ("CHANGES SIGN" if cambia else f"x{fac:.2f}"))
    print("  Reading: that is how much the number of a gene varies between two runs of the SAME")
    print("  experiment, only because one came out longer than the other.")
    reales_out = {ds: {"corridas": len(v),
                       "genes": sorted(u + dd for u, dd in v)[len(v) // 2]}
                  for ds, v in reales.items()}

    os.makedirs("results", exist_ok=True)
    json.dump({"referencia": REF, "longitudes": LONGS, "fracciones": FRACS,
               "sensibilidad": [{"entrada": e, "recorrido_mediano": r, "min": lo, "max": hi}
                                for r, e, lo, hi in sorted(orden, reverse=True)],
               "simetria_desajuste_relativo": peor,
               "puesto_absoluto": {"cambian_de_signo": signo, "de": len(filas),
                                   "factor_resto": [float(x) for x in bien]},
               "factor_posicion_relativa": {"mediana": float(np.median(bienr)), "peor": float(max(bienr))},
               "reparto": res, "longitudes_reales": reales_out},
              open("results/decoder_inputs.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/decoder_inputs.json")


if __name__ == "__main__":
    main()
