"""The same sign test, but with the k562 runs of the identity study (bf16),
which DO carry the turn wrapper documented by the model card.

Reason (06/12, 05:12): the 112 4-bit runs were generated with the BARE prompt, without
`<bos><|turn>user ... <|turn>model`. The model card asks for it explicitly. We need to see whether
the sign numbers hold up with well-formed runs.
"""
import sys, os, json, glob
import numpy as np
from math import comb
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emitted_sign_vs_real as es
import control_discordant_v2 as cd

real = es.carga_vec('results/mean_delta_global_norman_ours.json')
prior = es.carga_vec('model/decoders/k562/mean_delta_global.json')
# NEGATIVE CONTROL (06/12, 05:55): the same vector but of BRAIN. If the 86 % agreement
# were generic ("almost everything goes up"), brain would score similarly. It was missing in the
# previous version of this script and it is the specificity check that the repo asked for.
cer = es.carga_vec('results/mean_delta_global_brain.json')

def tabla(nombre, corridas, umbral):
    arr, ab, vis = {}, {}, {}
    for txt in corridas:
        s_ = set()
        for s, g in cd.TOKEN_RE.findall(txt):
            g = g.upper()
            if (g, s) in s_: continue
            s_.add((g, s))
            d = arr if s == '+' else ab
            d[g] = d.get(g, 0) + 1
            vis[g] = vis.get(g, 0) + 1
    gs = [g for g, n in vis.items() if n >= umbral]
    emit = {g: (arr.get(g, 0) - ab.get(g, 0)) / vis[g] for g in gs}
    com = [g for g in gs if g in real and g in prior and emit[g] and real[g] and prior[g]]
    def cola(k, n, p):
        return es.cola(k, n, p)  # in logarithms: comb(n,i)*p**i overflows with large n (06/12)
    def ac(a, b):
        pa = np.mean([x > 0 for x in a]); pb = np.mean([x > 0 for x in b])
        esp = pa*pb + (1-pa)*(1-pb)
        ig = sum(1 for x, y in zip(a, b) if np.sign(x) == np.sign(y)); n = len(a)
        p = cola(ig, n, esp) if ig/n > esp else cola(n-ig, n, 1-esp)
        return 100*ig/n, 100*esp, p
    e = ac([emit[g] for g in com], [real[g] for g in com])
    pr = ac([prior[g] for g in com], [real[g] for g in com])
    dis = [g for g in com if np.sign(emit[g]) != np.sign(prior[g])]
    ne = sum(1 for g in dis if np.sign(emit[g]) == np.sign(real[g]))
    print(f'{nombre}  ({len(corridas)} runs, threshold {umbral}, {len(com)} genes)')
    print(f'   EMITTED vs real {e[0]:5.1f}%  (null {e[1]:4.1f}, +{e[0]-e[1]:4.1f} pt)  p={e[2]:.2g}')
    print(f'   PRIOR vs real   {pr[0]:5.1f}%  (null {pr[1]:4.1f}, +{pr[0]-pr[1]:4.1f} pt)  p={pr[2]:.2g}')
    # FIXED on 06/12 at 12:10. Before, brain was measured over ITS common set
    # (emit n cer, 510 genes) while the 86.4 % came from `com` (emit n real n prior, 551):
    # two different sets, so part of the 30 points of difference could be from the
    # set and not from the vector. Now the THREE lines come out over the same genes, the
    # ones present in the four vectors. Checked separately in sign_robustness.py: it did not change
    # the result (86.2 / 88.2 / 57.4 over 500 genes, +28.8 pt of separation).
    c4 = [g for g in com if g in cer and cer[g]]
    if len(c4) >= 30:
        e4 = ac([emit[g] for g in c4], [real[g] for g in c4])
        p4 = ac([prior[g] for g in c4], [real[g] for g in c4])
        n_ = ac([emit[g] for g in c4], [cer[g] for g in c4])
        print(f'   -- the three over the SAME {len(c4)} genes (present in all four vectors):')
        print(f'   EMITTED vs real     {e4[0]:5.1f}%  (null {e4[1]:4.1f})  p={e4[2]:.2g}')
        print(f'   PRIOR vs real       {p4[0]:5.1f}%  (null {p4[1]:4.1f})  p={p4[2]:.2g}')
        print(f'   BRAIN (control -)   {n_[0]:5.1f}%  (null {n_[1]:4.1f})  p={n_[2]:.2g}'
              f'   -> separation {e4[0]-n_[0]:+.1f} pt')
    if dis:
        print(f'   where they disagree ({len(dis)} genes): emitted wins {ne}, prior wins {len(dis)-ne}'
              f'  -> {100*ne/len(dis):.1f}% for the emitted one')
    print()

# bf16, with wrapper
kag = []
for f in sorted(glob.glob('results/identity/r_*.json')):
    d = json.load(open(f, encoding='utf-8'))
    if d.get('condicion') == 'cell_swapped' and d.get('salida'):
        kag.append(d['salida'])
# 4-bit, without wrapper
R = cd.carga(['results/k562_v2_112'])
col = [r['salida'] for r in R if cd.usable(r)]  # degenerada = repite genes (06/12)

for u in (5, 10):
    tabla(f'bf16 WITH the turn wrapper', kag, u)
    tabla(f'4-bit WITHOUT the wrapper', col, u)
