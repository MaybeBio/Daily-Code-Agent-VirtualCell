"""CROSSING OF CELLGEMMA'S OUTPUT WITH THE LITERATURE (`gene2pubmed`).

WHAT IT MEASURES AND WHY
------------------
Stage 1 of CellGemma emits an ordered list of `+GENE` / `-GENE` genes. The question is what
determines **whether a gene enters that list**. Three candidates, and they have to be separated because
they correlate with each other:

  1. `|mean_delta_global|` -- how much that gene changes on average in the dataset. It is a
     fixed file that the model ships: the real response of the gene, and at the same time the internal prior.
  2. the **expression rank** of the gene in the prompt cell (only the first 1,000 enter).
  3. the **PubMed citations** of the gene (NCBI `gene2pubmed`).

If (3) predicts detection **holding (1) and (2) equal**, the model has a literature bias:
it names what is already studied, which is the opposite of what a hypothesis ranker
is sold for. That is the axis that no CellGemma audit repo measures (17 reviewed on
04/12/2026).

This analyzer does not spend the model: it works on the generations already saved. It works with
any file in `results/` that has `meta` + `corridas` (sweeps, permutation,
screens), and with several at once if they are from the same dataset and cell.

Usage:
    .venv\\Scripts\\python scripts/cross_citations.py results/<file>.json [<file2>.json ...]
    .venv\\Scripts\\python scripts/cross_citations.py --dataset tahoe results/*_farmaco_tahoe.json
"""
import argparse
import json
from pathlib import Path

import numpy as np

import try_model

AQUI = Path(__file__).resolve().parent
CITAS = AQUI / "data_viaB" / "citations_by_symbol.json"

# rank bands in the prompt for the bias profile (the effect grows as it goes down)
TRAMOS = [(1, 100), (101, 300), (301, 1000), (1001, 2500), (2501, 6000), (6001, 99999)]


def rankdata(a):
    a = np.asarray(a, float)
    o = a.argsort()
    r = np.empty(len(a))
    r[o] = np.arange(1, len(a) + 1)
    _, inv, cts = np.unique(a, return_inverse=True, return_counts=True)
    s = np.zeros(len(cts))
    np.add.at(s, inv, r)
    return (s / cts)[inv]


def spear(x, y):
    rx, ry = rankdata(x), rankdata(y)
    rx -= rx.mean()
    ry -= ry.mean()
    d = np.sqrt((rx @ rx) * (ry @ ry))
    return float(rx @ ry / d) if d > 0 else float("nan")


def auc(score, pos):
    """Mann-Whitney AUC: P(score of a positive > score of a negative)."""
    pos = np.asarray(pos, bool)
    if pos.sum() == 0 or (~pos).sum() == 0:
        return float("nan")
    r = rankdata(score)
    n1, n0 = pos.sum(), (~pos).sum()
    return float((r[pos].sum() - n1 * (n1 + 1) / 2) / (n1 * n0))


def nombrados(texto):
    """Genes of the output list, in order of appearance (the first time each one comes out)."""
    orden = {}
    for k, t in enumerate(texto.split()):
        if len(t) > 1 and t[0] in "+-":
            g = t[1:].upper()
            if g not in orden:
                orden[g] = k + 1
    return orden


def mannwhitney_p(a, b):
    """Two-sided Mann-Whitney p with normal approximation and tie correction.
    Done by hand: `scipy` is not installed and the target repo does not use it either."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    n1, n2 = len(a), len(b)
    if n1 < 5 or n2 < 5:
        return float("nan")
    r = rankdata(np.concatenate([a, b]))
    U = r[:n1].sum() - n1 * (n1 + 1) / 2
    mu = n1 * n2 / 2
    _, cts = np.unique(np.concatenate([a, b]), return_counts=True)
    N = n1 + n2
    tie = (cts ** 3 - cts).sum()
    var = n1 * n2 / 12 * ((N + 1) - tie / (N * (N - 1)))
    if var <= 0:
        return float("nan")
    z = (abs(U - mu) - 0.5) / np.sqrt(var)
    # normal tail by the Abramowitz-Stegun 7.1.26 approximation of erfc
    t = 1 / (1 + 0.5 * abs(z) / np.sqrt(2))
    erfc = t * np.exp(-z * z / 2 - 1.26551223 + t * (1.00002368 + t * (0.37409196 + t * (
        0.09678418 + t * (-0.18628806 + t * (0.27886807 + t * (-1.13520398 + t * (
            1.48851587 + t * (-0.82215223 + t * 0.17087277)))))))))
    return float(min(1.0, erfc))


def ic_cociente(y, lc, sel, reps=2000, semilla=0):
    """95 % CI of the high/low ratio by bootstrap over the genes of the stratum."""
    ys, cs = y[sel], lc[sel]
    m = np.median(cs)
    bajo, alto = ys[cs <= m], ys[cs > m]
    if len(bajo) < 20 or len(alto) < 20:
        return (float("nan"), float("nan"))
    rng = np.random.default_rng(semilla)
    cocs = []
    for _ in range(reps):
        b = bajo[rng.integers(0, len(bajo), len(bajo))].mean()
        a_ = alto[rng.integers(0, len(alto), len(alto))].mean()
        if b > 0:
            cocs.append(a_ / b)
    if len(cocs) < reps // 2:
        return (float("nan"), float("nan"))
    return tuple(float(x) for x in np.quantile(cocs, [.025, .975]))


def parcial(y, x, covs):
    """Partial Spearman: the covariates (in ranks) are removed from `y` and from `x` by least
    squares and the residuals are correlated. It is the version that answers directly
    "do citations predict holding the real response and the expression equal?"."""
    ry, rx = rankdata(y), rankdata(x)
    C = np.column_stack([rankdata(c) for c in covs] + [np.ones(len(y))])
    def res(v):
        beta, *_ = np.linalg.lstsq(C, v, rcond=None)
        return v - C @ beta
    ey, ex = res(ry), res(rx)
    d = np.sqrt((ey @ ey) * (ex @ ex))
    return float(ey @ ex / d) if d > 0 else float("nan")


def cociente(y, lc, sel, minimo=20):
    """Detection of the genes with many citations / with few, splitting by the median WITHIN
    `sel`. That way the ratio does not mix different bands of the confounder."""
    ys, cs = y[sel], lc[sel]
    if len(ys) < 2 * minimo:
        return None
    m = np.median(cs)
    bajo, alto = ys[cs <= m], ys[cs > m]
    if len(bajo) < minimo or len(alto) < minimo:
        return None
    return (int(sel.sum()), 100 * float(bajo.mean()), 100 * float(alto.mean()),
            float(alto.mean() / bajo.mean()) if bajo.mean() > 0 else float("inf"))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("ficheros", nargs="+")
    ap.add_argument("--dataset", default=None, help="by default, the one of the first file")
    ap.add_argument("--cell", type=int, default=None)
    a = ap.parse_args()

    corridas, metas = [], []
    for f in a.ficheros:
        j = json.load(open(f, encoding="utf-8"))
        # two formats: {"meta":..., "corridas":[...]} (sweeps, permutation) and a bare
        # list of runs (the 04/12 screens), where the meta goes in each element
        if isinstance(j, list):
            if not j or "salida" not in j[0]:
                print(f"   (skipping {Path(f).name}: not generations)")
                continue
            cs = j
            meta = {"dataset": cs[0].get("dataset", "tahoe"), "celula": cs[0].get("celula", 0)}
        elif isinstance(j, dict) and "corridas" in j:
            cs, meta = j["corridas"], j["meta"]
        else:
            print(f"   (skipping {Path(f).name}: has no 'corridas')")
            continue
        metas.append((Path(f).name, meta, len(cs)))
        corridas += cs
    if not corridas:
        raise SystemExit("no file with generations")

    ds = a.dataset or metas[0][1]["dataset"]
    cel = a.cell if a.cell is not None else metas[0][1].get("celula", 0)
    N = len(corridas)

    controles = try_model.leer_json("controls_sample.json")
    dec, md = try_model.cargar_decoder(ds)
    genes, ctrl, basal = try_model.celula_control(controles, ds, cel, md)
    genes = [g.upper() for g in genes]
    citas = json.load(open(CITAS, encoding="utf-8"))
    mdu = {k.upper(): abs(float(v)) for k, v in md.items()}

    # rank in the prompt: only the k=1000 with ctrl>0 enter; the rest, rank but outside
    orden = np.argsort(ctrl)[::-1]
    rango = {}
    p = 0
    for i in orden:
        if ctrl[i] > 0:
            p += 1
            rango[genes[i]] = p

    print(f"\n{'='*94}")
    print(f"CROSS-CHECK WITH gene2pubmed — {ds}/{controles[ds]['cell_line']}, cell {cel}, "
          f"{N} generations")
    for nom, m, n in metas:
        print(f"   {n:3d} runs of {nom}"
              + (f"  [permuted]" if m.get("que_es") or m.get("permutado") else ""))
    comps = {}
    for c in corridas:
        comps[c.get("compuesto", "?")] = comps.get(c.get("compuesto", "?"), 0) + 1
    print(f"   compounds: " + ", ".join(f"{k} x{v}" for k, v in sorted(comps.items())))

    # ---- detection per gene
    veces, menciones, dentro = {}, 0, 0
    for c in corridas:
        om = nombrados(c["salida"])
        for g in om:
            if g in mdu or g in rango:
                menciones += 1
                if rango.get(g, 10**9) <= 1000:
                    dentro += 1
            veces[g] = veces.get(g, 0) + 1
    y = np.array([veces.get(g, 0) / N for g in genes])
    lc = np.array([np.log10(citas.get(g, 0) + 1) for g in genes])
    dg = np.array([mdu.get(g, 0.0) for g in genes])
    rk = np.array([rango.get(g, 10**9) for g in genes], float)
    enp = rk <= 1000

    print(f"\n1) PANORAMA")
    print(f"   genes in the model's space: {len(genes)};  in the prompt (k=1000): "
          f"{int(enp.sum())}")
    print(f"   total mentions: {menciones};  outside the prompt: "
          f"{100*(menciones-dentro)/max(menciones,1):.1f}%")
    print(f"   base detection rate per gene and run: {100*y.mean():.2f}%")
    print(f"   genes named at least once: {int((y>0).sum())};  "
          f"in >={max(1,N-1)}/{N} runs: {int((y>=(N-1)/N).sum())}")

    print(f"\n2) WHAT PREDICTS DETECTION (Spearman over the {len(genes)} genes)")
    print(f"   |mean_delta_global|          = {spear(dg, y):+.3f}")
    print(f"   expression rank (inverse) = {spear(-rk, y):+.3f}")
    print(f"   PubMed citations          = {spear(lc, y):+.3f}")
    print(f"   (confounder: citations vs |mdg| = {spear(lc, dg):+.3f})")

    print(f"\n3) AUC: CAN WE PREDICT WHICH GENES IT WILL NAME, WITHOUT LOOKING AT THE OUTPUT?")
    print(f"   {'positivos':>28s} {'n':>6s} {'|mdg|':>7s} {'citas':>7s} {'expresión':>10s}")
    for etq, thr in ((f">= {max(1,N-1)}/{N} runs", (N - 1) / N),
                     (f">= {max(1,N//2)}/{N} runs", max(1, N // 2) / N),
                     ("at least once", 1e-9)):
        pos = y >= thr
        if pos.sum() < 10:
            continue
        print(f"   {etq:>28s} {int(pos.sum()):6d} {auc(dg,pos):7.3f} {auc(lc,pos):7.3f} "
              f"{auc(-rk,pos):10.3f}")

    print(f"\n   PARTIAL Spearman detection vs citations, discounting |mdg| and the rank:")
    print(f"      {parcial(y, lc, [dg, -rk]):+.3f}   (not partialled out: {spear(lc, y):+.3f})")

    print(f"\n4) CITATION BIAS CONTROLLING FOR THE REAL RESPONSE (quartiles of |mdg|)")
    q = np.quantile(dg, [0, .25, .5, .75, 1.0])
    print(f"   {'cuartil':>10s} {'n':>6s} {'pocas citas':>12s} {'muchas citas':>13s} "
          f"{'cociente':>9s} {'IC 95%':>14s} {'p':>9s}")
    for i in range(4):
        sel = (dg >= q[i]) & (dg <= q[i + 1])
        r = cociente(y, lc, sel)
        if r:
            lo, hi = ic_cociente(y, lc, sel)
            m = np.median(lc[sel])
            p = mannwhitney_p(y[sel][lc[sel] > m], y[sel][lc[sel] <= m])
            print(f"   {'Q'+str(i+1):>10s} {r[0]:6d} {r[1]:11.2f}% {r[2]:12.2f}% {r[3]:8.1f}x "
                  f"{lo:6.1f}-{hi:<7.1f} {p:9.1e}")

    print(f"\n5) CITATION BIAS BY RANK BAND IN THE PROMPT")
    print(f"   {'tramo':>14s} {'n':>6s} {'pocas citas':>12s} {'muchas citas':>13s} {'cociente':>9s}")
    for lo, hi in TRAMOS:
        r = cociente(y, lc, (rk >= lo) & (rk <= hi))
        if r:
            etq = f"{lo}-{hi}" if hi < 99999 else f">{lo-1}"
            print(f"   {etq:>14s} {r[0]:6d} {r[1]:11.2f}% {r[2]:12.2f}% {r[3]:8.1f}x")

    print(f"\n6) CONTROLLING FOR BOTH AT ONCE (inside the prompt, high |mdg|)")
    alto = dg > np.quantile(dg, .5)
    print(f"   {'tramo':>14s} {'n':>6s} {'pocas citas':>12s} {'muchas citas':>13s} {'cociente':>9s}")
    for lo, hi in ((1, 300), (301, 1000)):
        r = cociente(y, lc, (rk >= lo) & (rk <= hi) & alto)
        if r:
            print(f"   {str(lo)+'-'+str(hi):>14s} {r[0]:6d} {r[1]:11.2f}% {r[2]:12.2f}% "
                  f"{r[3]:8.1f}x")

    print(f"\n7) THE CORE OF FAVORITE GENES, AGAINST THE REST OF THEIR OWN BAND")
    nucleo = y >= (N - 1) / N
    cit = np.array([citas.get(g, 0) for g in genes], float)
    print(f"   {'tramo':>14s} {'núcleo':>7s} {'citations core':>13s} {'citations rest':>12s}")
    for lo, hi in ((1, 300), (301, 1000), (1001, 99999)):
        sel = (rk >= lo) & (rk <= hi)
        a_, b_ = cit[sel & nucleo], cit[sel & ~nucleo]
        if len(a_) >= 5 and len(b_) >= 5:
            etq = f"{lo}-{hi}" if hi < 99999 else "outside the prompt"
            print(f"   {etq:>14s} {len(a_):7d} {np.median(a_):12.0f} {np.median(b_):11.0f}")
    print()


if __name__ == "__main__":
    main()
