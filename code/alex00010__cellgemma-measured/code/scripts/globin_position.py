"""Where HBG1/HBG2 fall in the lists of the globin draw, and what token cap is enough.

THE QUESTION
------------
The session died on 06/12 at 06:46 with 12 of the 64 runs done (3 replicates of each of
the 4 questions). Two thirds of them went to the cap of 8,192 tokens, which at ~6 tokens/s are
21 min per run: the 52 that are missing would be ~14 h of GPU and the free session drops every 3 h.

The preregistration (`preregistrations/globin-gold-standard.md`) says that what the gold standard scores is
THE SIGN with which the model names HBG1 and HBG2. If those two genes come out early in the list, lowering
the cap changes no score: a run that reaches the gene gives the same sign with whatever
cap. This script measures it instead of assuming it.

WHAT IT DOES
------------
1. Per run: how many genes it names, at what rank HBG1 and HBG2 come out, with what sign, and at what
   approximate token (by rule of three on the characters: the text is `+GEN -GEN ...` very
   regular, so the estimate is tight; it is rounded up).
2. The check that decides, which is not an estimate: it CUTS each output at several candidate
   caps and scores again. If the score does not change, the cap is surplus.
3. The `question,gene,up,down,n` table that `score_gold_standard.py` eats, with all and only with
   those that closed on their own, as the preregistration orders.

CONTROL
-------
The cut is also applied to the real cap (8,192): it has to return exactly the
uncut score. If it does not, the cutter is broken and the rest is worthless.

Usage:  .venv/Scripts/python.exe -I scripts/globin_position.py
"""
import csv, json, math, os, re, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))  # -I removes the script dir
import control_discordant_v2 as cd

try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

CARPETA = 'results/globin_gold_12'
GENES = ('HBG1', 'HBG2')
TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9._:-]+)")
TOPES = (512, 1024, 1536, 2048, 3072, 4096, 8192)


def corridas():
    for f in sorted(os.listdir(CARPETA)):
        if f.startswith('gold_') and f.endswith('.json'):
            yield json.load(open(os.path.join(CARPETA, f), encoding='utf-8'))


def lista(texto):
    """-> [(sign, gene, estimated_token)] in the order in which they come out, without repeating a gene."""
    out, vistos = [], set()
    n = len(texto) or 1
    for m in TOKEN_RE.finditer(texto):
        g = m.group(2).upper()
        if g in vistos:
            continue
        vistos.add(g)
        out.append((m.group(1), g, m.end() / n))      # fraction of the text, not tokens yet
    return out


def recorta(r, tope):
    """The list that would have come out with that cap. If the run closed on its own below the cap,
    it comes out whole; if not, it is cut by the fraction of text that fits in the cap."""
    tg = r['tokens_generados']
    frac = 1.0 if tg <= tope else tope / tg
    return [(s, g) for s, g, f in lista(r['salida']) if f <= frac]


def tabla(rs, tope=None):
    """-> {(question, gene): (up, down, n)} counting the runs, like the gold standard."""
    t = {}
    for r in rs:
        L = dict((g, s) for s, g in (recorta(r, tope) if tope else
                                     [(s, g) for s, g, _f in lista(r['salida'])]))
        for gen in GENES:
            up, down, n = t.get((r['pregunta'], gen), (0, 0, 0))
            s = L.get(gen)
            t[(r['pregunta'], gen)] = (up + (s == '+'), down + (s == '-'), n + 1)
    return t


def escribe_csv(t, ruta):
    with open(ruta, 'w', encoding='utf-8', newline='') as f:
        w = csv.writer(f)
        w.writerow(['question', 'gene', 'up', 'down', 'n'])
        for (p, g), (u, d, n) in t.items():
            w.writerow([p, g, u, d, n])


R = list(corridas())
deg = [r for r in R if not cd.usable(r)]
R = [r for r in R if cd.usable(r)]
solas = [r for r in R if r['tokens_generados'] < r['max_new_tokens']]

print(f"{len(R)} usable runs out of {len(R)+len(deg)} ({len(deg)} degenerate) | "
      f"closed on their own {len(solas)}")
print()
print("%-18s %-4s %6s %6s %5s  %-22s %-22s" %
      ("question", "rep", "cards", "genes", "alone", "HBG1 (rank/token)", "HBG2 (rank/token)"))
peor = 0
for r in sorted(R, key=lambda x: (x['pregunta'], x['replica'])):
    L = lista(r['salida'])
    tg = r['tokens_generados']
    cel = {}
    for gen in GENES:
        hit = [(k + 1, s, math.ceil(f * tg)) for k, (s, g, f) in enumerate(L) if g == gen]
        if hit:
            k, s, fi = hit[0]
            cel[gen] = f"{s}  rank {k:4d} | token {fi:4d}"
            peor = max(peor, fi)
        else:
            cel[gen] = "DOES NOT NAME IT"
    print("%-18s %-4d %6d %6d %5s  %-22s %-22s" %
          (r['pregunta'], r['replica'], tg, len(L),
           'si' if tg < r['max_new_tokens'] else 'no', cel['HBG1'], cel['HBG2']))

print()
print(f"Latest card in which one of the two genes appears: {peor}")
print()
print("=== THE CHECK: cut at each cap and score again ===")
print("(control: the cap of 8,192 has to give the same as not cutting)")
print()
base_t = tabla(R)
base_s = tabla(solas)
print("%8s  %-34s %-34s" % ("tope", "ALL (up/down per pair)", "ONLY THOSE THAT CLOSED ON THEIR OWN"))
for tope in TOPES:
    a, b = tabla(R, tope), tabla(solas, tope)
    ia = "same" if a == base_t else "CHANGES"
    ib = "same" if b == base_s else "CHANGES"
    na = sum(1 for v in a.values() if v[0] or v[1])
    nb = sum(1 for v in b.values() if v[0] or v[1])
    print("%8d  %-34s %-34s" % (tope, f"{ia} · pares nombrados {na}/8",
                                f"{ib} · pares nombrados {nb}/8"))

os.makedirs('results/analysis', exist_ok=True)
escribe_csv(base_t, 'results/analysis/globin_gold_12_all.csv')
escribe_csv(base_s, 'results/analysis/globin_gold_12_closed.csv')
print()
print("Tables for score_gold_standard.py:")
print("  results/analysis/globin_gold_12_all.csv")
print("  results/analysis/globin_gold_12_closed.csv")
