#!/usr/bin/env python
"""Is the 0.124 against 0.467 clash with Hauser the metric? 08/12/2026.

`cellgemma-microglia-eval` (FM5) reports that two replicates of the same prompt share a mean
signed Jaccard of 0.124 (median 0.112). We report 0.467. Until today the open candidates were the
turn wrapper, the temperature and what counts as a DEG. Reading their code
(`scripts/03_run_cellgemma.py`, `scripts/04_analyze_and_plot.py`) settles two of them and
corrects how this repo described the third:

  * they wrap the prompt with the same Gemma 4 turn tags (`wrap_gemma4_turn`);
  * FM5 runs at temperature 0.7, like every run here;
  * their `signed_deg_jaccard` is computed on the up and down gene lists PARSED FROM THE TEXT,
    as one signed set (+GENE / -GENE), not on DEGs of the decoded profile.

So the only metric difference left is: signed set over both directions (theirs) against the
up-regulated genes only (ours). This script computes BOTH over the SAME runs (`results/identity`,
the 210 same-compound pairs behind 0.467), with their function copied as written.

    python -I scripts/hauser_jaccard_same_runs.py
"""
import glob
import itertools
import json
import re
import statistics as st

R = re.compile(r'([+-])([A-Z0-9][A-Z0-9\-\._]{1,20})')


def jaccard(a, b):
    return len(a & b) / len(a | b) if (a | b) else 0.0


def signed_deg_jaccard(up1, dn1, up2, dn2):
    # copied from raphaelhauser/cellgemma-microglia-eval, scripts/04_analyze_and_plot.py (MIT)
    s1 = {f"+{g}" for g in up1} | {f"-{g}" for g in dn1}
    s2 = {f"+{g}" for g in up2} | {f"-{g}" for g in dn2}
    if not s1 and not s2:
        return 1.0
    return float(len(s1 & s2) / max(1, len(s1 | s2)))


grupos = {}
for f in sorted(glob.glob('results/identity/r_*.json')):
    d = json.load(open(f, encoding='utf-8'))
    g = R.findall(d.get('salida') or '')
    if not g or len({n for _s, n in g}) / len(g) < 0.5:
        continue                                   # same degeneracy filter as run_reproducibility.py
    grupos.setdefault((d.get('compuesto'), d.get('condicion')), []).append(g)

solo_up, con_signo = [], []
for runs in grupos.values():
    for a, b in itertools.combinations(runs, 2):
        ua, da = [n for s, n in a if s == '+'], [n for s, n in a if s == '-']
        ub, db = [n for s, n in b if s == '+'], [n for s, n in b if s == '-']
        solo_up.append(jaccard(set(ua), set(ub)))
        con_signo.append(signed_deg_jaccard(ua, da, ub, db))

print(f'same-compound pairs: {len(solo_up)} in {len(grupos)} compound x condition groups')
print(f'ours   (up-regulated only)      median {st.median(solo_up):.3f}  mean {st.mean(solo_up):.3f}')
print(f'theirs (signed_deg_jaccard)     median {st.median(con_signo):.3f}  mean {st.mean(con_signo):.3f}')
print('Hauser FM5, their runs:          median 0.112  mean 0.124')
