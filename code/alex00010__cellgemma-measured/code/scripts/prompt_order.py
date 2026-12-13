#!/usr/bin/env python
"""Is the list that CellGemma emits the prompt reordered?

New question, and the one that is left after steps 1 and 2 of RESEARCH-LINE.md. We know that stage 2 is
a table that turns rank into magnitude (`findings/how-much-is-your-cell.md`: the rank explains
85-91 % of the number and the baseline 1 %). So ALL the information is in the ordered list
that stage 1 writes. And there is an uncomfortable hypothesis that nobody has measured: that that list is, in
large part, the genes of the prompt in the order in which they came.

The prompt carries the 1,000 most expressed genes of the control cell, ordered. If the model
were reading them from top to bottom and putting a sign on them, the list would not be a prediction: the
order would have been put there by us.

Three measures, per run, without a GPU and without a compound label (see the section "what is NOT measured
here"):
  1. COVERAGE: what fraction of the emitted genes is in the window of 1,000 of the prompt. Those that
     are not, it answers from memory: for those stage 2 puts the global mean change.
  2. ORDER: Spearman between the rank at which the model emits a gene and the rank that gene had in
     the window. 1 = it copies the prompt from top to bottom; 0 = the order is its own.
  3. DEPTH: from what part of the window it takes the genes as the list advances. If at the start it
     names those from the top and then goes down, it is a sweep of the prompt.

TWO ANCHORS, so that the number can be read (rule 2 of the line):
  - perfect copy: emitting the window in its order -> rho = 1 by construction.
  - null: the same emitted genes, shuffled -> rho ~ 0 with the CI of the permutation.
The observed value falls between the two and it is said where.

Usage:  python -I scripts/prompt_order.py [runs_folder] [model]
"""
import glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from verify_real_sign import celula, TOKEN_RE

VENTANA = 1000
N_PERM = 2000
SEMILLA = 20261206


def spearman(a, b):
    """Spearman by hand (there is no scipy in the environment)."""
    def rangos(x):
        o = np.argsort(np.argsort(x))
        return o.astype(np.float64)
    ra, rb = rangos(a), rangos(b)
    ra -= ra.mean(); rb -= rb.mean()
    d = np.sqrt((ra ** 2).sum() * (rb ** 2).sum())
    return float((ra * rb).sum() / d) if d > 0 else float("nan")


def ventana(genes, base, k=VENTANA):
    """{gene: rank 1..k} of the k most expressed with value > 0, like the prompt."""
    orden = [i for i in np.argsort(base)[::-1] if base[i] > 0][:k]
    return {genes[i]: n + 1 for n, i in enumerate(orden)}


def emitidos(txt):
    """Genes in the order in which they come out, without repeating, with their sign."""
    vistos, out = set(), []
    for s, g in TOKEN_RE.findall(txt or ""):
        g = g.upper()
        if g not in vistos:
            vistos.add(g)
            out.append((g, s))
    return out


def una(txt, vent, anotados):
    """-> dict of the run, or None if there is not enough."""
    em = emitidos(txt)
    if len(em) < 50:
        return None
    dentro = [(i, vent[g]) for i, (g, _s) in enumerate(em) if g in vent]
    # a gene can be annotated in the cell but below the cut: the model names that one
    # from memory just like one that does not even appear
    anot = sum(1 for g, _s in em if g in anotados)
    if len(dentro) < 20:
        return None
    pe = np.array([a for a, _ in dentro], dtype=np.float64)
    pv = np.array([b for _, b in dentro], dtype=np.float64)
    return {"n_emitidos": len(em), "n_en_ventana": len(dentro),
            "cobertura": len(dentro) / len(em),
            "anotados": anot / len(em),
            "rho": spearman(pe, pv),
            "puestos_emision": pe, "puestos_ventana": pv,
            # for the coverage by band: 1 if that emission rank fell inside the window
            "en_ventana": np.array([1.0 if g in vent else 0.0 for g, _s in em])}


def nulo_media(filas, rnd, n=N_PERM):
    """Null of the MEAN of rho across runs: on each round each run is shuffled.

    A single run has little power (with n~250 genes the CI of the null is +-0.13), so
    testing the longest run decides nothing. What is tested is the mean.
    """
    v = np.empty(n)
    for i in range(n):
        v[i] = np.mean([spearman(rnd.permutation(r["puestos_emision"]), r["puestos_ventana"])
                        for r in filas])
    v.sort()
    return float(v.mean()), (float(v[int(.025 * n)]), float(v[int(.975 * n)]))


def main():
    carpeta = sys.argv[1] if len(sys.argv) > 1 else "results/identity"
    rnd = np.random.default_rng(SEMILLA)
    por_ds = {}
    for f in sorted(glob.glob(os.path.join(carpeta, "r_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        ds = d.get("dataset")
        if ds not in ("tahoe", "k562"):
            continue
        if ds not in por_ds:
            genes, base = celula(ds)
            por_ds[ds] = {"vent": ventana(genes, base), "anotados": set(genes), "filas": []}
        r = una(d.get("salida"), por_ds[ds]["vent"], por_ds[ds]["anotados"])
        if r:
            por_ds[ds]["filas"].append(r)

    salida = {}
    for ds, o in por_ds.items():
        filas = o["filas"]
        if not filas:
            continue
        cob = np.array([r["cobertura"] for r in filas])
        ano = np.array([r["anotados"] for r in filas])
        rho = np.array([r["rho"] for r in filas])
        ne = np.array([r["n_emitidos"] for r in filas])
        print(f"=== {ds} | {len(filas)} runs | {int(ne.sum())} genes emitted "
              f"({ne.mean():.0f} on average) ===")
        print(f"annotated in the cell            {ano.mean():6.1%}  (the rest do not exist for this "
              f"cell)")
        print(f"INSIDE the 1,000 window          {cob.mean():6.1%} +- {cob.std():.1%}  "
              f"-> the remaining {1-cob.mean():.0%} it answers from memory")
        print(f"Spearman emision vs ventana      {rho.mean():+6.3f} ± {rho.std():.3f}  "
              f"(perfect copy = +1.000)")
        m, ic = nulo_media(filas, rnd, n=400)
        fuera = not (ic[0] <= rho.mean() <= ic[1])
        print(f"null of the mean (shuffled)      {m:+6.3f}  CI95 {ic[0]:+.3f} to {ic[1]:+.3f}")
        print(f"                                 -> the observed mean falls "
              f"{'OUTSIDE the null' if fuera else 'INSIDE the null'}")
        print()
        print("coverage by band of the emitted list (what really matters: how far")
        print("the named genes come out of YOUR cell):")
        print(f"  {'emitted band':>16s} {'genes':>7s} {'in the window':>15s}")
        tramos_c = [(0, 24), (25, 49), (50, 99), (100, 199), (200, 399), (400, 10000)]
        cobertura_tramo = []
        for a_, b_ in tramos_c:
            n = t = 0.0
            for r in filas:
                e = r["en_ventana"]
                hi = min(b_ + 1, len(e))
                if hi > a_:
                    n += hi - a_; t += e[a_:hi].sum()
            if n:
                etq = f"{a_+1}-{b_+1}" if b_ < 10000 else f"{a_+1}+"
                print(f"  {etq:>16s} {int(n):7d} {t/n:14.1%}")
                cobertura_tramo.append({"tramo": etq, "genes": int(n), "cobertura": t / n})
        # CONTROL of the drop: could it not be that it RUNS OUT of the genes of the window? If at the end of
        # the list it had already used up the window, the coverage would have to fall without the model
        # degrading. It is measured how much of the window is left unused.
        gastada = np.array([r["n_en_ventana"] for r in filas]) / VENTANA
        print(f"CONTROL (depletion): when the list ends it has named the "
              f"{gastada.mean():.1%} of the 1,000 genes of the window "
              f"(max {gastada.max():.1%}); {1-gastada.mean():.0%} are left unused, so the")
        print("drop above is not that it runs out of the genes of your cell.")
        print()
        print("from what part of the window it takes the genes, by band of the emitted list:")
        print(f"  {'emitted band':>16s} {'genes':>7s} {'mean rank in the window':>28s}")
        tramos = [(0, 49), (50, 99), (100, 199), (200, 399), (400, 699), (700, 10000)]
        perfil = []
        for a, b in tramos:
            n = t = 0.0
            for r in filas:
                s = (r["puestos_emision"] >= a) & (r["puestos_emision"] <= b)
                n += s.sum(); t += r["puestos_ventana"][s].sum()
            if n:
                etq = f"{a+1}-{b+1}" if b < 10000 else f"{a+1}+"
                print(f"  {etq:>16s} {int(n):7d} {t/n:28.0f}")
                perfil.append({"tramo": etq, "genes": int(n), "puesto_medio_ventana": t / n})
        print()
        salida[ds] = {"corridas": len(filas), "cobertura": float(cob.mean()),
                      "anotados": float(ano.mean()), "rho": float(rho.mean()),
                      "rho_sd": float(rho.std()), "nulo_media": m, "nulo_media_ic95": ic,
                      "cobertura_por_tramo": cobertura_tramo, "perfil": perfil,
                      "ventana_gastada": float(gastada.mean())}
    os.makedirs("results", exist_ok=True)
    json.dump({"ventana": VENTANA, "semilla": SEMILLA, "datasets": salida},
              open("results/prompt_order.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("-> results/prompt_order.json")
    print()
    print("WHAT IS NOT MEASURED HERE: nothing that uses the compound label. That was the")
    print("PREREGISTERED question of `preregistrations/compound-identity.md`, resolved on 06/12 at")
    print("05:20 (Success 0,903, p=0,0001): ver `findings/compound-identity.md`.")


if __name__ == "__main__":
    main()
