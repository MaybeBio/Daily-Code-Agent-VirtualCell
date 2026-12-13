"""Section 2 (the sign is set by the prior, not by the drug) with the new compounds.

WHAT THIS DOES
--------------
For each compound of a file from atxn2_screen.py (list of runs with 'salida',
'compuesto' and 'replica'), it takes the genes named in at least `min_rep` replicates,
assigns them their majority sign and compares it with the sign of mean_delta_global of the
decoder. Section 2 of the note gives 93,4 % (366 of 392) with DMSO and 17-AAG in
A549; this adds new compounds to the same cell and the same decoder.

CAVEAT ATTACHED TO THE RESULT
-----------------------------
The panobinostat and digoxin runs of 05/12 hit the cap (termino=False in
all 4 replicates, 3.072 tokens), so the list is CUT. That does not affect the
question "which sign does each gene that DOES appear carry", which is that of section 2, but it does
invalidate any count of how many go up and how many go down: with the model alternating
signs, any prefix comes out ~50/50 by construction. That is why the alternation is printed
next to it, so that n_suben/n_bajan is not read as a result.

Usage:
    .venv/Scripts/python scripts/analysis_sign_compounds.py results/<fichero>.json [...]
(does not load the model)
"""
import json, io, sys
from collections import defaultdict, Counter
import try_model

ficheros = sys.argv[1:] or ["results/20261205-030530_atxn2_screen.json"]

corridas = []
for f in ficheros:
    j = json.load(io.open(f, encoding="utf-8"))
    corridas += j["corridas"] if isinstance(j, dict) and "corridas" in j else (j if isinstance(j, list) else [j])

por_ds = defaultdict(list)
for c in corridas:
    por_ds[c.get("dataset", "?")].append(c)

def entradas(txt):
    return [t for t in (txt or "").split() if len(t) > 1 and t[0] in "+-"]

def alternancia(txt):
    s = [t[0] for t in entradas(txt)]
    if len(s) <= 10: return 0.0
    return sum(1 for a, b in zip(s, s[1:]) if a != b) / (len(s) - 1)

for ds, cs in por_ds.items():
    mdg = try_model.leer_json("decoders/" + ds + "/mean_delta_global.json")
    mdg = {k.upper(): float(v) for k, v in mdg.items()}
    print("=" * 78)
    print("decoder %s  -  %d runs" % (ds, len(cs)))
    por_comp = defaultdict(list)
    for c in cs: por_comp[c["compuesto"]].append(c)
    for comp, rs in sorted(por_comp.items()):
        cerraron = sum(1 for r in rs if r.get("termino"))
        alt = sum(alternancia(r["salida"]) for r in rs) / len(rs)
        print("\n%s  ·  %d replicates  ·  closed on their own %d/%d  ·  mean alternation %.3f"
              % (comp, len(rs), cerraron, len(rs), alt))
        if cerraron == 0:
            print("   WARNING: none closed on its own; n_suben/n_bajan are not interpretable.")
        # sign per gene and replicate
        signos = defaultdict(list)
        for r in rs:
            vis = {}
            for t in entradas(r["salida"]):
                g = t[1:].upper()
                if g not in vis: vis[g] = t[0]      # first occurrence rules
            for g, s in vis.items(): signos[g].append(s)
        for min_rep in sorted({len(rs), max(1, (len(rs) + 1) // 2)}, reverse=True):
            est = {g: Counter(v).most_common(1)[0][0] for g, v in signos.items() if len(v) >= min_rep}
            inc = sum(1 for g, v in signos.items() if len(v) >= min_rep and len(set(v)) > 1)
            con = [g for g in est if g in mdg and mdg[g] != 0.0]
            ok = sum(1 for g in con if (est[g] == "+") == (mdg[g] > 0))
            print("   named in >=%d/%d replicates: %4d genes  -  inconsistent sign between "
                  "replicates in %d  -  matches the sign of mean_delta_global in %d of %d (%.1f %%)"
                  % (min_rep, len(rs), len(est), inc, ok, len(con), 100 * ok / len(con) if con else float("nan")))
