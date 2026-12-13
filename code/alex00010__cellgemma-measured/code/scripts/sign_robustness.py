"""Stress the other positive headline: the 86.4 % sign accuracy, with its brain control.

THE HOLE FIXED HERE
-------------------
`sign_by_batch.py` gives, with the well-formed prompt: EMITTED vs real K562 86.4 %, PRIOR vs real
88.0 % and BRAIN (negative control) 56.5 %. The 30 points of difference are what supports that
the accuracy is specific and not "almost everything goes up".

But **they are not measured on the same genes**: the 86.4 % comes from the genes common to emitted,
real and prior (`com`), and the 56.5 % from those common to emitted and brain (`cc`), which is another
set. Part of the difference could be from the set, not from the model. Here **everything is recomputed
over the same intersection** and in addition three attacks are made:

  1. SAME SET. The four numbers over the genes present in the four vectors.
  2. EASY GENES. A gene that moves a lot in real K562 is easy to get right. It is split
     by deciles of |real delta|: if the accuracy lives only in the most-moved decile, it is not general.
  3. THE UNIT. The p above treats the genes as independent and they come from the SAME
     runs. RUNS are resampled (bootstrap) and the honest interval is given.

CONTROLS
--------
- Negative: brain, now over the same genes.
- Positive on the axis of the statistic: the PRIOR against the real. It is a vector that SHOULD
  get it right, so if the statistic does not separate it from brain, the statistic is no good.
- Correctness: without filtering by decile or resampling, this script has to reproduce the
  86.4 % of `sign_by_batch.py`.

Usage:  .venv/Scripts/python.exe -I scripts/sign_robustness.py
"""
import glob, json, os, random, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I removes the script dir
import emitted_sign_vs_real as es
import control_discordant_v2 as cd

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

real  = es.carga_vec('results/mean_delta_global_norman_ours.json')
prior = es.carga_vec('model/decoders/k562/mean_delta_global.json')
cer   = es.carga_vec('results/mean_delta_global_brain.json')
UMBRAL = 10


def acuerdo(a, b):
    """% of genes where the signs agree, with the null that comes from their marginals."""
    pa = np.mean([x > 0 for x in a]); pb = np.mean([x > 0 for x in b])
    esp = pa * pb + (1 - pa) * (1 - pb)
    ig = sum(1 for x, y in zip(a, b) if np.sign(x) == np.sign(y)); n = len(a)
    p = es.cola(ig, n, esp) if ig / n > esp else es.cola(n - ig, n, 1 - esp)
    return 100 * ig / n, 100 * esp, p, n


def emitido(corridas, umbral=UMBRAL):
    arr, ab, vis = {}, {}, {}
    for txt in corridas:
        s_ = set()
        for s, g in cd.TOKEN_RE.findall(txt):
            g = g.upper()
            if (g, s) in s_:
                continue
            s_.add((g, s))
            (arr if s == '+' else ab)[g] = (arr if s == '+' else ab).get(g, 0) + 1
            vis[g] = vis.get(g, 0) + 1
    gs = [g for g, n in vis.items() if n >= umbral]
    return {g: (arr.get(g, 0) - ab.get(g, 0)) / vis[g] for g in gs}


kag = []
for f in sorted(glob.glob('results/identity/r_*.json')):
    d = json.load(open(f, encoding='utf-8'))
    if d.get('condicion') == 'cell_swapped' and d.get('salida'):
        kag.append(d['salida'])
print(f"{len(kag)} bf16 runs with the k562 baseline (the ones that can be scored "
      f"against Norman), threshold {UMBRAL}")

emit = emitido(kag)
com_viejo = [g for g in emit if g in real and g in prior and emit[g] and real[g] and prior[g]]
cc_viejo  = [g for g in emit if g in cer and emit[g] and cer[g]]
TODOS = [g for g in emit if g in real and g in prior and g in cer
         and emit[g] and real[g] and prior[g] and cer[g]]
print(f"genes: 'com' of the old script {len(com_viejo)} | 'cc' of brain {len(cc_viejo)} | "
      f"**intersection of the four {len(TODOS)}**")

e_viejo = acuerdo([emit[g] for g in com_viejo], [real[g] for g in com_viejo])
print(f"\nCorrectness CONTROL: EMITTED vs real on the old set = {e_viejo[0]:.1f}% "
      f"(sign_by_batch.py gives 86.4) -> {'SAME' if abs(e_viejo[0]-86.4) < 0.3 else 'DIFFERENT'}")

print("\n" + "=" * 90)
print("ATTACK 1 - THE FOUR NUMBERS OVER THE SAME GENES")
print("=" * 90)
print(f"{len(TODOS)} genes present in emitted, real K562, prior and brain\n")
print("%-34s %7s %7s %10s" % ("", "correct", "null", "p"))
for nom, vec in (("EMITTED vs real K562", real), ("PRIOR vs K562 real (control +)", real),
                 ("EMITTED vs brain (control -)", cer)):
    a = [prior[g] for g in TODOS] if nom.startswith("PRIOR") else [emit[g] for g in TODOS]
    b = [vec[g] for g in TODOS]
    r = acuerdo(a, b)
    print("%-34s %6.1f%% %6.1f%% %10.2g" % (nom, r[0], r[1], r[2]))
r_e = acuerdo([emit[g] for g in TODOS], [real[g] for g in TODOS])
r_c = acuerdo([emit[g] for g in TODOS], [cer[g] for g in TODOS])
print(f"\nseparation real - brain, same genes: {r_e[0]-r_c[0]:+.1f} points")

print("\n" + "=" * 90)
print("ATTACK 2 - DOES THE ACCURACY LIVE ONLY IN THE GENES THAT MOVE A LOT?")
print("=" * 90)
orden = sorted(TODOS, key=lambda g: abs(real[g]))
n = len(orden); k = 4
print("%-28s %6s %8s %8s %10s" % ("quarter by |real delta|", "genes", "EMITTED", "brain", "p EMITTED"))
for q in range(k):
    tr = orden[q * n // k:(q + 1) * n // k]
    if len(tr) < 25:
        continue
    a = acuerdo([emit[g] for g in tr], [real[g] for g in tr])
    b = acuerdo([emit[g] for g in tr], [cer[g] for g in tr])
    etq = ["1 (move least)", "2", "3", "4 (move most)"][q]
    print("%-28s %6d %7.1f%% %7.1f%% %10.2g" % (etq, len(tr), a[0], b[0], a[2]))

print("\n" + "=" * 90)
print("ATTACK 3 - THE UNIT: resample RUNS, not genes")
print("=" * 90)
rnd = random.Random(20261206)
bs = []
for _ in range(500):
    m = [kag[rnd.randrange(len(kag))] for _ in range(len(kag))]
    em = emitido(m)
    gg = [g for g in em if g in real and g in cer and em[g] and real[g] and cer[g]]
    if len(gg) < 30:
        continue
    bs.append(acuerdo([em[g] for g in gg], [real[g] for g in gg])[0])
bs.sort()
print(f"EMITTED vs real, 500 resamples of the {len(kag)} runs: "
      f"median {bs[len(bs)//2]:.1f}%  CI95 {bs[int(.025*len(bs))]:.1f}-{bs[int(.975*len(bs))]:.1f}%")
print(f"(the point over the {len(TODOS)} genes in common is {r_e[0]:.1f}%)")
