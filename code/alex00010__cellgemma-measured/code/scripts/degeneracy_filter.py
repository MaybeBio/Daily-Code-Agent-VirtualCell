"""The degeneracy criterion does not change the result of the sign test.

WHAT IS CORRECTED
--------------
Until 06/12 several scripts threw away the runs with `alternation >= 0.95`, assuming that
alternating +gene -gene nonstop was a degenerate loop. It is the opposite: with the turn
wrapper the model's NORMAL output is a list sorted by magnitude with the two signs
interleaved, so alternation = 1.000 is the well-formed run and that filter threw out exactly
the good ones (see findings/the-prompt-without-the-wrapper.md). The degenerate loop REPEATS genes.

This measurement checks that, in the 4-bit batch (the one with the prompts without the wrapper), the change of
criterion does not move the figures: neither the old filter, nor the good one, nor none.

Usage:  python scripts/degeneracy_filter.py
Output: findings/sign-no-alternation-filter.txt
"""
import os, sys, math
import numpy as np
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emitted_sign_vs_real as es
import control_discordant_v2 as cd

CARPETA = 'results/k562_v2_112'
UMBRAL = 10


def acuerdo(a, b):
    """% of signs that coincide and the null that comes out of the marginals of each list."""
    pa = float(np.mean([x > 0 for x in a])); pb = float(np.mean([x > 0 for x in b]))
    esp = min(max(pa * pb + (1 - pa) * (1 - pb), 1e-9), 1 - 1e-9)
    ig = sum(1 for x, y in zip(a, b) if np.sign(x) == np.sign(y)); n = len(a)
    p = es.cola(ig, n, esp) if ig / n > esp else es.cola(n - ig, n, 1 - esp)
    return 100 * ig / n, 100 * esp, p


def perfil(corridas):
    """mean sign per gene and in how many runs it is named."""
    arr, ab, vis = {}, {}, {}
    for r in corridas:
        visto = set()
        for s, g in cd.TOKEN_RE.findall(r['salida']):
            g = g.upper()
            if (g, s) in visto:
                continue
            visto.add((g, s))
            (arr if s == '+' else ab)[g] = (arr if s == '+' else ab).get(g, 0) + 1
            vis[g] = vis.get(g, 0) + 1
    gs = [g for g, n in vis.items() if n >= UMBRAL]
    return {g: (arr.get(g, 0) - ab.get(g, 0)) / vis[g] for g in gs}


def main():
    real = es.carga_vec('results/mean_delta_global_norman_ours.json')
    prior = es.carga_vec('model/decoders/k562/mean_delta_global.json')
    R = [r for r in cd.carga([CARPETA]) if r.get('salida')]
    casos = {
        'OLD filter (alternation<0.95)': [r for r in R if r.get('alternancia', 0) < 0.95],
        'GOOD filter (>=50 % distinct)': [r for r in R if cd.usable(r)],
        'no filter':                      R,
    }
    for etiq, v in casos.items():
        emit = perfil(v)
        com = [g for g in emit if g in real and g in prior and emit[g] and real[g] and prior[g]]
        e = acuerdo([emit[g] for g in com], [real[g] for g in com])
        pr = acuerdo([prior[g] for g in com], [real[g] for g in com])
        dis = [g for g in com if np.sign(emit[g]) != np.sign(prior[g])]
        ne = sum(1 for g in dis if np.sign(emit[g]) == np.sign(real[g]))
        print(f'{etiq:34s} runs {len(v):3d}  genes {len(com):4d}'
              f'  EMITS {e[0]:5.1f}% (null {e[1]:4.1f}, p={e[2]:.2g})'
              f'  PRIOR {pr[0]:5.1f}% (null {pr[1]:4.1f})'
              f'  disagree {len(dis)}: emitted {ne} / prior {len(dis)-ne}')
    print()
    print('Reference WITH the wrapper (bf16, 40 runs, threshold 10): EMITTED 86.4 % and PRIOR 88.0 %,')
    print('and where they disagree (53 genes) the emitted wins 22 and the prior 31: there is no difference anymore.')


if __name__ == '__main__':
    main()
