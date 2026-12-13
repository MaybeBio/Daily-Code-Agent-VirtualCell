"""Separates the TRUNCATED runs from those that CLOSED ON THEIR OWN and recomputes the curve and the AUC.

WHY THIS IS NEEDED
------------------
The obvious objection to the detection curve against the rank in the prompt is that it is an
artifact of the token cap: 7 of the 12 K562 runs of 04/12 hit the ceiling
of 4.096 tokens (~2.048 list entries) and did not emit a stop token. This script
answers with data and not with an argument: it recomputes the curve and the AUC separately on the
two subsets.

RESULT (05/12/2026, results/20261204-232136_sweep_k562.json):
  The 1-50 stretch is IDENTICAL in the three cuts (58,5 / 58,0 / 58,9 %), so
  truncation does not invent the gradient. What it does is RAISE the tail (14,9 % -> 29,1 %)
  and the noise outside the prompt (2,4 % -> 7,3 %), that is, it FLATTENS the curve:

    magnitude                    all 12   closed on own (5)   truncated (7)
    stretch 1-50                 58,5 %         58,0 %            58,9 %
    stretch 801-1000             23,2 %         14,9 %            29,1 %
    outside the prompt            5,3 %          2,4 %             7,3 %
    gradient 1-50 / 801-1000       2,5x           3,9x              2,0x
    stretch 1-50 / outside        11,1x          24,0x              8,1x

  The cap works AGAINST the finding; the 12 together are the conservative version.

  AUC of ctrl (true baseline expression) versus |mean_delta_global| (the model's prior):
  the order FLIPS depending on the positive threshold -- the prior wins in 3 of the 7
  cutoffs, the expression in 3, one ties -- and the two predictors correlate +0,533.
  The defensible sentence is "predicts about equally well", NOT "predicts better".

THREE DEFECTS FIXED ON 05/12, all three inflated the headline
-------------------------------------------------------------
  1. Rank in the prompt with competition rank (ties) instead of the order of
     try_model.top_genes: it let 1.144 genes in as "in the prompt" (171 tie on the value
     of rank 1.000) and sank the 801-1000 stretch, inflating the gradient to 4,5x.
  2. AUC negatives = only the NEVER named: it removed the intermediate band, which is the hard
     cases, and raised >=6/12 from 0,910 to 0,958 without changing anything else.
  3. Scoring with 'basal', which try_model.py:87 defines as max(0, ctrl + mean_delta): it is
     CIRCULAR against |mean_delta_global|. It is printed as basal* and not published.

Usage:
    .venv/Scripts/python scripts/analysis_truncation.py [file.json]
(does not load the model: only the decoder and controls_sample.json)
"""
import json
from collections import defaultdict
import numpy as np
import try_model

import sys
F = sys.argv[1] if len(sys.argv) > 1 else "results/20261204-232136_sweep_k562.json"
j = json.load(open(F, encoding="utf-8"))
meta, corridas = j["meta"], j["corridas"]
ds, cel, panel = meta["dataset"], meta.get("celula", 0), meta["panel"]

controles = try_model.leer_json("controls_sample.json")
dec, md = try_model.cargar_decoder(ds)
genes, ctrl, basal = try_model.celula_control(controles, ds, cel, md)
mdg = md["mean_delta_global"] if isinstance(md, dict) and "mean_delta_global" in md else None
if mdg is None:
    mdg = try_model.leer_json("decoders/" + ds + "/mean_delta_global.json")

# The rank in the prompt has to come out EXACTLY as try_model.top_genes builds it:
#     " ".join([genes[i] for i in np.argsort(v)[::-1] if v[i] > 0][:k])
# that is, 1.000 genes with a unique rank. Using a competition rank with ties
# (int(np.sum(ctrl > ctrl[i])) + 1) lets in 1.144 genes as "in the prompt", because 171
# tie on the value of rank 1.000; the ones let in all fall in the 801-1000 stretch and
# sink their detection, inflating the gradient. Defect fixed on 05/12.
orden = [i for i in np.argsort(ctrl)[::-1] if ctrl[i] > 0][:1000]
rp = {genes[i]: k + 1 for k, i in enumerate(orden)}

# TRUE baseline expression = ctrl, the cell's data. WARNING: try_model.celula_control
# defines basal = max(0, ctrl + mean_delta), so scoring with 'basal' and comparing it
# against |mean_delta_global| is CIRCULAR: the score contains the rival predictor.
# Both are computed and it says which is which.
o_ctrl = [i for i in np.argsort(ctrl)[::-1] if ctrl[i] > 0]
rc = {genes[i]: k + 1 for k, i in enumerate(o_ctrl)}
o_bas = [i for i in np.argsort(basal)[::-1] if basal[i] > 0]
rb = {genes[i]: k + 1 for k, i in enumerate(o_bas)}

def auc(pos_scores, neg_scores):
    a = np.asarray(pos_scores, float); b = np.asarray(neg_scores, float)
    if not len(a) or not len(b): return float("nan")
    todo = np.concatenate([a, b]); r = todo.argsort().argsort().astype(float) + 1
    o = np.sort(todo); i = 0
    while i < len(o):
        k = i
        while k + 1 < len(o) and o[k + 1] == o[i]: k += 1
        if k > i:
            m = np.mean(np.arange(i + 1, k + 2))
            r[np.isin(todo, o[i])] = m
        i = k + 1
    return (r[:len(a)].sum() - len(a) * (len(a) + 1) / 2) / (len(a) * len(b))

UMB = [50, 100, 150, 200, 250, 300, 400, 500, 650, 800, 1000]

# Cut by DEGENERACY, which is better defined than the truncation one: a
# degenerate run is one that alternates +/- between consecutive entries almost always (see
# analysis_degeneracy.py). In the measured files ALL the truncated ones are degenerate,
# but not the other way round: DMSO r3 closed on its own and still alternates 0,999. So "closed on their own"
# is NOT the same as "clean", and the right cut is this one.
def _alt(c):
    s = [t[0] for t in c["salida"].split() if len(t) > 1 and t[0] in "+-"]
    return 0.0 if len(s) <= 10 else sum(1 for x, y in zip(s, s[1:]) if x != y) / (len(s) - 1)

for etiq, sel in [("ALL (12)", lambda c: True),
                  ("CLOSED ON THEIR OWN", lambda c: c["termino"]),
                  ("TRUNCADAS", lambda c: not c["termino"]),
                  ("NOT DEGENERATE (alternation < 0.95)", lambda c: _alt(c) < 0.95),
                  ("DEGENERATE (alternation >= 0.95)", lambda c: _alt(c) >= 0.95)]:
    cs = [c for c in corridas if sel(c)]
    if not cs: continue
    det = defaultdict(int)
    for c in cs:
        toks = [t for t in c["salida"].split() if len(t) > 1 and t[0] in "+-"]
        vis = set()
        for t in toks:
            g = t[1:].upper()
            if g not in vis: vis.add(g)
        for g in vis:
            det[g] += 1
    n = len(cs)
    largos = [len([t for t in c["salida"].split() if len(t) > 1 and t[0] in "+-"]) for c in cs]
    print("=" * 78)
    print("%s  n=%d runs  mean list %.0f genes  compounds: %s"
          % (etiq, n, np.mean(largos), ", ".join(sorted(set(c["compuesto"] for c in cs)))))
    print("   band         genes   detection")
    prev = 0
    for u in UMB:
        tr = [g for g in genes if rp.get(g) and prev < rp[g] <= u]
        if tr:
            d = sum(det.get(g, 0) for g in tr) / (len(tr) * n)
            print("   %-11s %6d %9.1f%%  %s" % ("%d-%d" % (prev + 1, u), len(tr), 100 * d, "#" * int(round(40 * d))))
        prev = u
    fuera = [g for g in genes if not (rp.get(g) and rp[g] <= 1000)]
    df = sum(det.get(g, 0) for g in fuera) / (len(fuera) * n)
    print("   %-11s %6d %9.1f%%" % ("OUTSIDE", len(fuera), 100 * df))
    # AUC over the whole gene space
    # Negatives = ALL those that are not positive, including the intermediate band. Using only
    # the never named removes the hard cases and turns the AUC into another question,
    # an easier one: >=6/12 goes from 0,910 to 0,958 without changing anything else. Defect fixed 05/12.
    print("   %-26s %6s  %7s  %7s  %7s" % ("AUC", "n+", "ctrl", "basal*", "|mdg|"))
    print("   (ctrl = the real baseline expression; basal* = ctrl+mean_delta, CIRCULAR against |mdg|)")
    for umbral in sorted({1, max(1, (n + 1) // 2), n}):
        P = [g for g in genes if det.get(g, 0) >= umbral]
        N = [g for g in genes if det.get(g, 0) < umbral]
        if len(P) < 5 or len(N) < 5: continue
        prof = lambda R: (lambda L: [-(R[g] if R.get(g) else 10 ** 6) for g in L])
        sc_m = lambda L: [abs(mdg.get(g, 0.0)) for g in L]
        et = "alguna vez" if umbral == 1 else ">=%d/%d runs" % (umbral, n)
        print("   %-26s %6d  %7.3f  %7.3f  %7.3f"
              % (et, len(P), auc(prof(rc)(P), prof(rc)(N)),
                 auc(prof(rb)(P), prof(rb)(N)), auc(sc_m(P), sc_m(N))))