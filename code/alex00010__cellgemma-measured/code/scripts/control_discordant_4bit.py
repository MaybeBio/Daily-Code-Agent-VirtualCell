"""The discordant genes test from the notebook, repeated here and split by truncation.

WHERE THE DATA COMES FROM
-------------------------
The 32 K562 runs at 4 bits finished on 05/12/2026 at 04:34 UTC, downloaded
from the user's Drive on 05/12 at 11:43 and saved in results/k562_4bit/cellgemma_k562/.
From here the control needs neither a GPU nor Drive nor a Google account.

WHAT THE NOTEBOOK SAID (cell 7, over the 30 usable ones)
    cutoff 0.75 -> AUC 0.594  p=0.0021   SIGNIFICANT
    cutoff 0.80 -> AUC 0.594  p=0.021    SIGNIFICANT
    cutoff 0.90 -> AUC 0.586  p=0.33
AUC > 0.5 = baseline expression leads; < 0.5 = the model's prior leads.

THE OBJECTION
-------------
16 of those 30 runs did NOT close on their own. The list comes out SORTED, so the 4,096-token
cap does not cut at random: it deletes the end. If highly expressed genes come out before
those with a high prior, truncating removes more B than A and fabricates AUC > 0.5 without the
model "following" any predictor.

In the 12 runs at 16 bits that control was already done (control_discordant_truncation.py) and
the effect turned out to live ENTIRELY in the truncated ones: 0.581 (p=0.0086) in the 7 truncated against
0.491 (p=0.78) in the 5 that closed on their own, and 0.418 with p=0.044 IN FAVOUR OF THE PRIOR in the 4 non-
degenerate ones. This script does the same with the 30 at 4 bits, which is where the power is.

RESULT (05/12/2026, 12:00)
-----------------------------
1. The reproduction is EXACT: 0.594 (p=0.0021) / 0.594 (p=0.021) / 0.586 (p=0.33). I measure
   the same as the notebook, so the comparison below holds.

2. **The truncation objection does NOT hold.** In the 14 runs that closed on their own the
   effect is STRONGER, not weaker: AUC 0.602 with p=0.00091 at cutoff 0.75 and 0.605 with
   p=0.0098 at 0.80, against 0.562 (p=0.042) in the 16 truncated. The cap does not fabricate the effect;
   if anything it dilutes it. (The opposite of what the 12 runs at 16 bits suggested, but there
   the clean subset was 4 runs: it was not enough to conclude anything.)

3. **But the p=0.0021 is still not defensible, for another reason: pseudoreplication.** Those p
   treat ~356 genes as independent observations and they are not, they come from the SAME 30
   runs. With the RUN as the unit:

       subset             sign         Wilcoxon   mean A-B   95% CI of the mean
       the 30 usable      17/30 p=0.58  p=0.052    +2.48 pt   +1.18 to +3.88
       closed on own      7/14  p=1.00  p=0.22     +2.93 pt   +0.79 to +5.24
       truncated          10/16 p=0.45  p=0.15     +2.08 pt   +0.54 to +3.75

   The direction is consistent (the mean comes out positive in all three and the interval does not touch
   zero), but the median per run is +0.3/+0.6 points: the mean is lifted by a few
   runs. The rank tests do not reach 0.05 in the ones that closed on their own.

THE DEFENSIBLE SENTENCE
-----------------------
"In the genes where the two predictors disagree, the model names the high-expression ones a bit more;
the direction is consistent but the effect is small and, with the run as the
unit, it does not reach significance." You CANNOT write "baseline expression leads" nor cite
the p=0.0021. What would settle it is more clean runs, not more genes.

Usage:  python scripts/control_discordant_4bit.py
"""
import json, math, os, re
import numpy as np
import sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I removes the script dir
import control_discordant_v2 as cd

CORRIDAS = 'results/k562_4bit/cellgemma_k562'
TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9._:-]+)")


def mannwhitney(a, b):
    todo = sorted(a + b)
    r, i = {}, 0
    while i < len(todo):
        k = i
        while k + 1 < len(todo) and todo[k + 1] == todo[i]:
            k += 1
        r[todo[i]] = (i + k + 2) / 2
        i = k + 1
    u = sum(r[x] for x in a) - len(a) * (len(a) + 1) / 2
    sd = (len(a) * len(b) * (len(a) + len(b) + 1) / 12) ** .5
    z = (u - len(a) * len(b) / 2) / sd if sd else 0.0
    return u / (len(a) * len(b)), z, math.erfc(abs(z) / 2 ** .5)


controles = json.load(open('model/controls_sample.json', encoding='utf-8'))
mdg = {k.upper(): float(v) for k, v in
       json.load(open('model/decoders/k562/mean_delta_global.json', encoding='utf-8')).items()}
c = controles['k562']
GENES = [g.upper() for g in c['genes']]
CTRL = np.array(c['cells'][0]['expression'], dtype=np.float32)

vivos = [g for i, g in enumerate(GENES) if CTRL[i] > 0]
e = {g: float(CTRL[i]) for i, g in enumerate(GENES)}
m = {g: abs(mdg.get(g, 0.0)) for g in vivos}
pe = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: e[x]))}
pm = {g: k / len(vivos) for k, g in enumerate(sorted(vivos, key=lambda x: m[x]))}
CORTES = (.75, .80, .90)
SETS = {cut: ([g for g in vivos if pe[g] >= cut and pm[g] <= 1 - cut],
              [g for g in vivos if pe[g] <= 1 - cut and pm[g] >= cut]) for cut in CORTES}

todas = [json.load(open(os.path.join(CORRIDAS, f), encoding='utf-8'))
         for f in sorted(os.listdir(CORRIDAS)) if f.startswith('run_')]
# Same filter as the notebook: alternation saved by the notebook itself.
usables = [r for r in todas if cd.usable(r)]  # degenerate = it repeats genes (06/12)

print(f"{len(todas)} runs · {len(usables)} usable · "
      f"closed on their own {sum(1 for r in usables if r['termino'])} of {len(usables)}")
print()


def tabla(etiq, sub):
    if len(sub) < 2:
        print(f"--- {etiq}: only {len(sub)} runs, cannot do it"); print(); return
    det, pos = {}, {}
    for r in sub:
        visto = set()
        for k, (_sg, g) in enumerate(TOKEN_RE.findall(r['salida'])):
            g = g.upper()
            if g in visto:
                continue
            visto.add(g)
            det[g] = det.get(g, 0) + 1
            pos.setdefault(g, []).append(k + 1)
    n = len(sub)
    print(f"--- {etiq}  (n = {n} runs)")
    print("%-8s %7s %7s %10s %10s %8s %9s" %
          ("corte", "n alta", "n low", "det ALTA", "det LOW", "AUC", "p"))
    for cut in CORTES:
        A, B = SETS[cut]
        if len(A) < 15 or len(B) < 15:
            print("%-8s %7d %7d  (few genes)" % ("%.2f" % cut, len(A), len(B))); continue
        fa = [det.get(g, 0) / n for g in A]
        fb = [det.get(g, 0) / n for g in B]
        auc, _z, p = mannwhitney(fa, fb)
        print("%-8s %7d %7d %9.1f%% %9.1f%% %8.3f %9.2g%s" %
              ("%.2f" % cut, len(A), len(B), 100 * np.mean(fa), 100 * np.mean(fb), auc, p,
               "  SIGNIFICATIVO" if p < .05 else ""))
    A, B = SETS[.75]
    pa = [x for g in A for x in pos.get(g, [])]
    pb = [x for g in B for x in pos.get(g, [])]
    if pa and pb:
        print("  mean rank in the list (cutoff 0.75): A %.0f (n=%d) - B %.0f (n=%d)"
              % (np.mean(pa), len(pa), np.mean(pb), len(pb)))
    print()


def por_corrida(etiq, sub, cut=.75):
    """The run as the unit, not the gene. The p values above treat the ~356 genes as
    independent observations, and they are not: they come from the SAME runs, so a
    run with a long list raises all of them at once. This measures, WITHIN each run, how many
    genes A names against how many B, and does a sign test over the runs. They are
    independent of each other, so this p is the honest one."""
    A, B = SETS[cut]
    difs = []
    for r in sub:
        vis = {g.upper() for _sg, g in TOKEN_RE.findall(r['salida'])}
        a = sum(1 for g in A if g in vis) / len(A)
        b = sum(1 for g in B if g in vis) / len(B)
        difs.append(a - b)
    mas = sum(1 for d in difs if d > 0)
    menos = sum(1 for d in difs if d < 0)
    n = mas + menos
    p = min(1.0, 2 * sum(math.comb(n, k) for k in range(0, min(mas, menos) + 1)) / 2 ** n) if n else 1.0
    print(f"  per-run sign test (cut {cut:.2f}): A > B in {mas} of {n} runs "
          f"(empates {len(difs)-n}) · p = {p:.4g}{'  SIGNIFICATIVO' if p < .05 else ''}")
    print(f"    mean difference A-B: {100*np.mean(difs):+.2f} points · median {100*np.median(difs):+.2f}")
    # Signed-rank Wilcoxon: uses the sign AND the magnitude, which the sign test throws away.
    nz = [d for d in difs if d != 0]
    orden = sorted(range(len(nz)), key=lambda i: abs(nz[i]))
    rg = [0.0] * len(nz)
    i = 0
    while i < len(orden):
        j = i
        while j + 1 < len(orden) and abs(nz[orden[j + 1]]) == abs(nz[orden[i]]):
            j += 1
        med = (i + j + 2) / 2
        for k in range(i, j + 1):
            rg[orden[k]] = med
        i = j + 1
    wmas = sum(rg[i] for i in range(len(nz)) if nz[i] > 0)
    nn = len(nz)
    mu = nn * (nn + 1) / 4
    sd = (nn * (nn + 1) * (2 * nn + 1) / 24) ** .5
    z = (wmas - mu) / sd if sd else 0.0
    pw = math.erfc(abs(z) / 2 ** .5)
    print(f"    Wilcoxon de signos: W+ = {wmas:.0f} de {nn} · p = {pw:.4g}"
          f"{'  SIGNIFICATIVO' if pw < .05 else ''}")
    # Interval of the mean by resampling RUNS.
    rng = np.random.default_rng(0)
    bs = [np.mean(rng.choice(difs, len(difs), replace=True)) for _ in range(4000)]
    lo, hi = np.percentile(bs, [2.5, 97.5])
    print(f"    CI95 of the mean (resampling runs): {100*lo:+.2f} to {100*hi:+.2f} points")


tabla("ALL THE USABLE ONES - it has to give the same as the notebook", usables)
tabla("CLOSED ON THEIR OWN - here the cap has cut nothing",
      [r for r in usables if r['termino']])
tabla("TRUNCADAS", [r for r in usables if not r['termino']])
print("=== THE RUN AS THE UNIT (the honest test) ===")
por_corrida("usables", usables)
por_corrida("closed on their own", [r for r in usables if r['termino']])
por_corrida("truncadas", [r for r in usables if not r['termino']])
print()
print("The notebook gave, over the usable ones: 0.594 (p=0.0021) - 0.594 (p=0.021) - 0.586 (p=0.33).")
print("If the first table matches, the rest of the comparison is valid.")
