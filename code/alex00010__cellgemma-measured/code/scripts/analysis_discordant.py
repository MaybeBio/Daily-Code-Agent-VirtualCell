"""Separates the baseline expression from the model's prior using the genes where they DISAGREE.

WHY
---
Section 4-ter leaves the baseline expression rank and |mean_delta_global| predicting almost equally
well which genes the model would name, and being correlated (+0,533), so with those
data they cannot be separated. They CAN be separated BY DESIGN: looking only at the genes with
high expression and low prior, and those with low expression and high prior, and seeing which wins.

RESULT (05/12/2026, 12 K562 runs): INCONCLUSIVE, and narrowly.
  high expression / low prior   21,0 % named (n=179)
  low expression / high prior   16,8 % named (n=177)   -> 1,3x
but with the GENE as the unit (the 12 runs of the same gene are not independent) the
test does not pass: AUC 0,557 p=0,063 at cutoff 0,75; 0,541 p=0,31 at 0,80; 0,581 p=0,36 at
0,90. The 1,3x is noise.

WHAT IS NEEDED: more runs, not more genes. With 12, the rate of each gene only takes 13
values and that is not enough to separate two predictors that disagree little. With ~30 runs
of the same decoder and the same cell, the test should decide.

Usage:
    .venv/Scripts/python scripts/analysis_discordant.py
(does not load the model)
"""
import json
from collections import defaultdict
import numpy as np
import try_model

j = json.load(open("results/20261204-232136_sweep_k562.json", encoding="utf-8"))
meta, corridas = j["meta"], j["corridas"]
controles = try_model.leer_json("controls_sample.json")
dec, md = try_model.cargar_decoder(meta["dataset"])
genes, ctrl, basal = try_model.celula_control(controles, meta["dataset"], meta.get("celula", 0), md)
mdg = {k.upper(): float(v) for k, v in md.items()} if not isinstance(md, dict) or "mean_delta_global" not in md else md["mean_delta_global"]

det = defaultdict(int)
for c in corridas:
    vis = set()
    for t in c["salida"].split():
        if len(t) > 1 and t[0] in "+-":
            vis.add(t[1:].upper())
    for g in vis: det[g] += 1
n = len(corridas)

# percentile of each gene in the two predictors (only genes with expression > 0: the others
# do not enter the prompt and their expression rank is not defined)
vivos = [g for i, g in enumerate(genes) if ctrl[i] > 0]
e = {g: ctrl[i] for i, g in enumerate(genes)}
m = {g: abs(mdg.get(g, 0.0)) for g in vivos}
pe = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: e[x]))}
pm = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: m[x]))}

print("genes with expression > 0:", len(vivos), " runs:", n)
print("\nNAMING RATE by quadrant (high = percentile >= 0,75; low = <= 0,25)")
print("%-34s %6s %10s" % ("quadrant", "genes", "named"))
cuad = [
 ("expresion ALTA + |mdg| ALTO",  lambda g: pe[g] >= .75 and pm[g] >= .75),
 ("expresion ALTA + |mdg| BAJO  <-", lambda g: pe[g] >= .75 and pm[g] <= .25),
 ("LOW expression + HIGH |mdg|  <-", lambda g: pe[g] <= .25 and pm[g] >= .75),
 ("LOW expression + LOW |mdg|",  lambda g: pe[g] <= .25 and pm[g] <= .25),
]
tas = {}
for et, f in cuad:
    gs = [g for g in vivos if f(g)]
    if not gs: print("%-34s %6d %10s" % (et, 0, "-")); continue
    t = sum(det.get(g, 0) for g in gs) / (len(gs) * n)
    tas[et] = (t, len(gs))
    print("%-34s %6d %9.1f%%  %s" % (et, len(gs), 100 * t, "#" * int(round(60 * t))))

a = tas.get("expresion ALTA + |mdg| BAJO  <-")
b = tas.get("LOW expression + HIGH |mdg|  <-")
if a and b:
    print("\nTHE DISCORDANT ONES, which is where it is decided:")
    print("  high expression / low prior : %.1f%%  (n=%d)" % (100*a[0], a[1]))
    print("  low expression / high prior : %.1f%%  (n=%d)" % (100*b[0], b[1]))
    if a[0] > b[0]:
        print("  -> EXPRESSION RULES: %.1fx" % (a[0]/max(b[0],1e-9)))
    else:
        print("  -> THE PRIOR RULES: %.1fx" % (b[0]/max(a[0],1e-9)))

# ---- the above may be noise: test with the GENE as the unit, not the 12 runs
def mannwhitney(a, b):
    todo = sorted(a + b); r = {}
    i = 0
    while i < len(todo):
        k = i
        while k + 1 < len(todo) and todo[k+1] == todo[i]: k += 1
        for v in [todo[i]]: r[v] = (i + k + 2) / 2
        i = k + 1
    ra = sum(r[x] for x in a)
    u = ra - len(a) * (len(a) + 1) / 2
    mu = len(a) * len(b) / 2
    sd = (len(a) * len(b) * (len(a) + len(b) + 1) / 12) ** .5
    z = (u - mu) / sd if sd else 0
    # two-sided p by normal approximation
    import math
    p = math.erfc(abs(z) / 2 ** .5)
    return u / (len(a) * len(b)), z, p

print("\n" + "=" * 70)
print("TEST: the gene as the unit (fraction of the 12 runs in which it is named)")
print("%-12s %6s %6s %9s %9s %8s %10s" % ("corte", "n alto", "n bajo", "exp alta", "low exp", "AUC", "p"))
for c in (.75, .80, .90, .95):
    A = [g for g in vivos if pe[g] >= c and pm[g] <= 1 - c]
    B = [g for g in vivos if pe[g] <= 1 - c and pm[g] >= c]
    if len(A) < 15 or len(B) < 15:
        print("%-12s %6d %6d  (few genes)" % ("%.2f" % c, len(A), len(B))); continue
    fa = [det.get(g, 0) / n for g in A]
    fb = [det.get(g, 0) / n for g in B]
    auc, z, p = mannwhitney(fa, fb)
    print("%-12s %6d %6d %8.1f%% %8.1f%% %8.3f %10.2g%s"
          % ("%.2f" % c, len(A), len(B), 100*np.mean(fa), 100*np.mean(fb), auc, p,
             "  *" if p < .05 else ""))
print("\n(AUC 0.5 = indistinguishable; > 0.5 = expression rules. Two-sided p, normal approx.)")
