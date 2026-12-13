"""The discordant genes test, split by truncation. It is the control that the
result the notebook gave on 05/12 at 04:34 UTC is missing.

WHAT THE NOTEBOOK SAID
--------------
With 30 usable runs of K562 at 4 bits (32 done, 2 in a degenerate loop), looking only at
the genes where baseline expression and |mean_delta_global| DISAGREE:

    cutoff  n high  n low   exp HIGH  exp LOW    AUC        p
    0.75      179     177      4.0 %     1.5 %   0.594   0.0021  SIGNIFICANT
    0.80      109      96      4.6 %     1.9 %   0.594   0.021   SIGNIFICANT
    0.90       23      21      7.1 %     3.3 %   0.586   0.33

AUC > 0.5 = baseline expression leads. With the 12 runs at 16 bits it gave 0.557 and p=0.063.

THE OBJECTION
-----------
16 of those 30 runs did NOT close on their own: they hit the 4,096-token cap. The list
comes out SORTED, so the cap does not cut at random: it deletes the end. If the genes with high
expression come out before those with a high prior, truncating removes more B than A and fabricates AUC > 0.5
without the model "following" any predictor. The same type of artifact that already knocked down four
headlines of this project.

WHAT THIS SCRIPT DOES
--------------------
It repeats the test on the 12 runs at 16 bits that ARE on disk
(results/20261204-232136_sweep_k562.json), split by truncation and by degeneracy,
and also measures the mean rank in the list of the A genes and of the B ones, which is the mechanism
that would be needed for the objection to be true.

If the effect appears only in the truncated ones, the notebook result is not valid. If it holds
in the ones that closed on their own, truncation does not explain it.

CAUTION, READ BEFORE USING THIS RESULT (added on 05/12 at 12:00)
--------------------------------------------------------------------
What comes out here POINTED to the effect being an artifact of the cap: it lives in the truncated ones
(0.581, p=0.0086) and disappears in the ones that closed on their own (0.491, p=0.78). **With the 30
runs at 4 bits downloaded from Drive that is NOT confirmed**: there the 14 that closed on their own give
the STRONGER effect (0.602, p=0.00091). The difference is one of power: the clean subset
at 16 bits is 4 runs, and with 4 runs the rate of each gene only takes 5 values.

So this script is good for what it measures --the split by truncation and degeneracy in the
12 runs at 16 bits-- but NOT for concluding that the effect is an artifact. That conclusion
is given by the 4-bit one: control_discordant_4bit.py.

Usage:  python scripts/control_discordant_truncation.py
"""
import json, math, re
import numpy as np

CORRIDAS = 'results/20261204-232136_sweep_k562.json'
TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9._:-]+)")


def alternancia(texto):
    s = [sg for sg, _g in TOKEN_RE.findall(texto or "")]
    if len(s) <= 10:
        return 0.0
    return sum(1 for a, b in zip(s, s[1:]) if a != b) / (len(s) - 1)


def mannwhitney(a, b):
    """U with ties at half and normal p. Same as the one in the generation notebook."""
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

corridas = json.load(open(CORRIDAS, encoding='utf-8'))['corridas']
for r in corridas:
    r['alt'] = alternancia(r.get('salida', ''))

grupos = [
    ('ALL (16 bits)',          lambda r: True),
    ('CLOSED ON THEIR OWN',           lambda r: r['termino']),
    ('TRUNCADAS',                lambda r: not r['termino']),
    ('NO DEGENERADAS',           lambda r: r['alt'] < 0.95),
    ('NOT DEG. + CLOSED ON THEIR OWN', lambda r: r['alt'] < 0.95 and r['termino']),
]

print(f"{len(corridas)} runs · closed on their own {sum(1 for r in corridas if r['termino'])}"
      f" · degenerate {sum(1 for r in corridas if r['alt'] >= 0.95)}")
print()

for etiq, sel in grupos:
    sub = [r for r in corridas if sel(r)]
    if not sub:
        print(f"--- {etiq}: ninguna"); continue
    det, pos = {}, {}
    for r in sub:
        visto = set()
        for k, (_sg, g) in enumerate(TOKEN_RE.findall(r.get('salida', ''))):
            g = g.upper()
            if g in visto:
                continue
            visto.add(g)
            det[g] = det.get(g, 0) + 1
            pos.setdefault(g, []).append(k + 1)      # puesto de la 1a aparicion
    n = len(sub)
    print(f"--- {etiq}  (n = {n} runs)")
    print("%-8s %7s %7s %10s %10s %8s %9s" %
          ("corte", "n alta", "n low", "det ALTA", "det LOW", "AUC", "p"))
    for cut in (.75, .80, .90):
        A = [g for g in vivos if pe[g] >= cut and pm[g] <= 1 - cut]
        B = [g for g in vivos if pe[g] <= 1 - cut and pm[g] >= cut]
        if len(A) < 15 or len(B) < 15:
            print("%-8s %7d %7d  (few genes)" % ("%.2f" % cut, len(A), len(B))); continue
        fa = [det.get(g, 0) / n for g in A]
        fb = [det.get(g, 0) / n for g in B]
        auc, _z, p = mannwhitney(fa, fb)
        print("%-8s %7d %7d %9.1f%% %9.1f%% %8.3f %9.2g%s" %
              ("%.2f" % cut, len(A), len(B), 100 * np.mean(fa), 100 * np.mean(fb), auc, p,
               "  SIGNIFICATIVO" if p < .05 else ""))
    # The mechanism of the objection: for truncating to fabricate the effect, the A have to
    # come out BEFORE the B. If they come out equally late, the cap cannot be the explanation.
    A = [g for g in vivos if pe[g] >= .75 and pm[g] <= .25]
    B = [g for g in vivos if pe[g] <= .25 and pm[g] >= .75]
    pa = [p for g in A for p in pos.get(g, [])]
    pb = [p for g in B for p in pos.get(g, [])]
    if pa and pb:
        print("  mean rank in the list (cutoff 0.75): A %.0f (n=%d) - B %.0f (n=%d)"
              % (np.mean(pa), len(pa), np.mean(pb), len(pb)))
    print()
