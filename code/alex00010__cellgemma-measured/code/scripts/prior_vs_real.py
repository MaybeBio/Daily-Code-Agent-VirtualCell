import os
"""The sign that the model emits, against the sign that its decoder already carries written.

Question: to predict the real direction of a gene in K562, is it better to read what the
model writes, or to read directly the mean_delta_global that the model carries inside?

Noise control (the obvious escape route): emit[g] is estimated with few runs, the prior is
exact. If the advantage of the prior were only that, by keeping the genes named in many
runs the difference would have to close.
"""
import json, numpy as np, sys
from math import lgamma, exp, log
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import emitted_sign_vs_real as es
import control_discordant_v2 as cd

R = cd.carga(['results/k562_v2_112'])
us = [r for r in R if cd.usable(r)]  # degenerada = repite genes (06/12)
arr = {}; ab = {}; vis = {}
for r in us:
    s_ = set()
    for s, g in cd.TOKEN_RE.findall(r['salida']):
        g = g.upper()
        if (g, s) in s_: continue
        s_.add((g, s))
        d = arr if s == '+' else ab
        d[g] = d.get(g, 0) + 1
        vis[g] = vis.get(g, 0) + 1
real = es.carga_vec('results/mean_delta_global_norman_ours.json')
prior = es.carga_vec('model/decoders/k562/mean_delta_global.json')

def cola(k, n, p):
    lb = lambda i: lgamma(n+1) - lgamma(i+1) - lgamma(n-i+1)  # in logarithms: with n
    # grande, comb(n,i)*p**i desborda el float (06/12)
    return float(min(1.0, sum(exp(lb(i) + i*log(p) + (n-i)*log(1-p)) for i in range(k, n+1))))

def ac(a, b):
    pa = np.mean([x > 0 for x in a]); pb = np.mean([x > 0 for x in b])
    esp = pa*pb + (1-pa)*(1-pb)
    ig = sum(1 for x, y in zip(a, b) if np.sign(x) == np.sign(y)); n = len(a)
    p = cola(ig, n, esp) if ig/n > esp else cola(n-ig, n, 1-esp)
    return 100*ig/n, 100*esp, p, n

print('threshold of runs in which the gene is named -> agreement with reality (K562, Norman 2019)')
print(f"{'min runs':>12} {'genes':>6} {'EMITTED':>16} {'PRIOR':>16} {'difference':>11}")
for u in (5, 10, 20, 30, 40, 50, 60):
    gs = [g for g, n in vis.items() if n >= u]
    emit = {g: (arr.get(g,0)-ab.get(g,0))/vis[g] for g in gs}
    com = [g for g in gs if g in real and g in prior and emit[g] != 0 and real[g] != 0 and prior[g] != 0]
    if len(com) < 30: 
        print(f'{u:>12} {len(com):>6}  (fewer than 30 genes, not measured)'); continue
    e = ac([emit[g] for g in com], [real[g] for g in com])
    pr = ac([prior[g] for g in com], [real[g] for g in com])
    print(f'{u:>12} {len(com):>6}   {e[0]:5.1f}% (esp {e[1]:4.1f})   {pr[0]:5.1f}% (esp {pr[1]:4.1f})   {e[0]-pr[0]:+6.1f} pt')

# control: of the genes where EMIT and PRIOR disagree, who gets it right?
gs = [g for g, n in vis.items() if n >= 10]
emit = {g: (arr.get(g,0)-ab.get(g,0))/vis[g] for g in gs}
com = [g for g in gs if g in real and g in prior and emit[g] != 0 and real[g] != 0 and prior[g] != 0]
dis = [g for g in com if np.sign(emit[g]) != np.sign(prior[g])]
ne = sum(1 for g in dis if np.sign(emit[g]) == np.sign(real[g]))
print()
print(f'Genes where what it EMITS and its PRIOR disagree: {len(dis)} of {len(com)}')
print(f'  reality beats the EMITTED one: {ne}/{len(dis)} = {100*ne/len(dis):.1f}%  (if emitting added anything, >50)')
print(f'  beats the PRIOR: {len(dis)-ne}/{len(dis)} = {100*(len(dis)-ne)/len(dis):.1f}%')
print(f'  two-tailed sign p={min(1.0, 2*cola(max(ne,len(dis)-ne), len(dis), 0.5)):.3g}')
