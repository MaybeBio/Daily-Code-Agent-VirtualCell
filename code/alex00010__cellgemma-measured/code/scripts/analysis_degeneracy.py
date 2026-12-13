"""Audits whether a run is a DEGENERATE LOOP of alternating signs, not a list.

WHY
---
On 05/12 it was seen that the panobinostat runs in A549 come out like this, from the first
entry to the last:

    +AREG -MDM2 +EXT1 -SMAD3 +HSP90AA1 -CA12 +ARL6IP1 -SERPINE1 ...

Sign + and sign - exactly alternating. When that happens, the sign of a gene is decided by
its POSITION in the list (even or odd) and not by the gene, so:

  - n_suben / n_bajan comes out ~50/50 by construction and says nothing about the compound;
  - any claim about the SIGN of those runs is empty;
  - the list never stops, so HITTING THE CAP and BEING DEGENERATE are the
    same phenomenon, not two. In the measured files, the 13 truncated runs are
    the 13 degenerate ones.

What CAN still be asked of a degenerate run is WHICH genes it names
(section 4-ter), because the gene selection is still informative: the gradient
against the rank in the prompt holds.

The measure is the same one the generation notebook uses to discard runs:
alternation = proportion of sign changes between consecutive entries. 0,5 is what is
expected at random; >= 0,95 is a degenerate loop.

Usage:
    .venv/Scripts/python scripts/analysis_degeneracy.py results/*.json
"""
import json, io, sys, glob

UMBRAL = 0.95

def entradas(t):
    return [x for x in (t or "").split() if len(x) > 1 and x[0] in "+-"]

def alternancia(t):
    s = [x[0] for x in entradas(t)]
    if len(s) <= 10: return 0.0
    return sum(1 for a, b in zip(s, s[1:]) if a != b) / (len(s) - 1)

patrones = sys.argv[1:] or ["results/*.json"]
ficheros = []
for p in patrones:
    ficheros += sorted(glob.glob(p)) or [p]

tot = deg = trunc = deg_y_trunc = 0
for F in ficheros:
    try:
        j = json.load(io.open(F, encoding="utf-8"))
    except Exception:
        continue
    cs = j["corridas"] if isinstance(j, dict) and "corridas" in j else (j if isinstance(j, list) else [j])
    cs = [c for c in cs if isinstance(c, dict) and c.get("salida")]
    if not cs: continue
    print("=" * 86)
    print("%s  -  %d runs" % (F, len(cs)))
    for c in cs:
        e = entradas(c["salida"]); a = alternancia(c["salida"])
        t = c.get("termino")
        d = a >= UMBRAL
        tot += 1; deg += d; trunc += (t is False); deg_y_trunc += (d and t is False)
        print("   %-14s r%-2s  closed=%-5s  entries=%4d  unique=%4d  alternation=%.3f  %s"
              % (str(c.get("compuesto") or c.get("perturbacion") or "?")[:14],
                 str(c.get("replica", "?")), str(t), len(e),
                 len(set(x[1:] for x in e)), a, "BUCLE DEGENERADO" if d else ""))
print("=" * 86)
print("TOTAL %d runs - %d degenerate (%.0f %%) - %d truncated - %d are both"
      % (tot, deg, 100 * deg / tot if tot else 0, trunc, deg_y_trunc))
if trunc and deg_y_trunc == trunc:
    print("ALL the truncated ones are degenerate: the token cap is not the cause, it is the consequence.")
