"""Futility check of the globin draw (06/12/2026, ~15:00).

The session ran out of GPU with 44 of the 64 runs (11 of 16 replicates per question). Before
relaunching, it checks whether the missing ones CAN change any pair: each missing run adds at
most 1 vote (up or down) to each gene. A pair is closed if |up - down| > missing replicates
(with equality a tie fits, which changes the call). A pair with no votes ("none") is never closed
while any is missing. It is checked with ALL and with ONLY THOSE THAT CLOSED ON THEIR OWN, the two
figures of the preregistration. It does not look at the gold standard: only at whether the majority call can move.

Usage:  .venv/Scripts/python.exe -I scripts/globin_futility.py [folder]
"""
import json, os, re, sys
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import control_discordant_v2 as cd
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

CARPETA = sys.argv[1] if len(sys.argv) > 1 else 'results/globin_gold_64'
GENES = ('HBG1', 'HBG2')
REPLICAS = 16
TOKEN_RE = re.compile(r"([+-])([A-Za-z0-9._:-]+)")

R = [json.load(open(os.path.join(CARPETA, f), encoding='utf-8'))
     for f in sorted(os.listdir(CARPETA)) if f.startswith('gold_') and f.endswith('.json')]
hechas = {}
for r in R:
    hechas[r['pregunta']] = hechas.get(r['pregunta'], 0) + 1
us = [r for r in R if cd.usable(r)]
solas = [r for r in us if r['tokens_generados'] < r['max_new_tokens']]
print(f"{len(R)} runs | usable {len(us)} | closed on their own {len(solas)}")
print("done per question:", hechas)


def primer_signo(texto, gen):
    for m in TOKEN_RE.finditer(texto):
        if m.group(2).upper() == gen:
            return m.group(1)
    return None


def llamada(u, d):
    return 'none' if u == d == 0 else 'up' if u > d else 'down' if d > u else 'empate'


def mira(rs, nombre):
    print(f"\n=== {nombre} ===")
    print("%-18s %-5s %4s %5s %8s %-7s %s" % ("question", "gene", "up", "down", "missing", "call", "can it change?"))
    abiertos = 0
    for p in sorted(hechas):
        falta = REPLICAS - hechas[p]
        for g in GENES:
            sig = [primer_signo(r['salida'], g) for r in rs if r['pregunta'] == p]
            u, d = sig.count('+'), sig.count('-')
            cerrado = (u or d) and abs(u - d) > falta
            abiertos += not cerrado
            print("%-18s %-5s %4d %5d %8d %-7s %s" % (p, g, u, d, falta, llamada(u, d),
                  "no (cerrado)" if cerrado else "SI, sigue a tiro"))
    print(f"pares a tiro: {abiertos} de 8")
    return abiertos


a = mira(us, "TODAS")
b = mira(solas, "ONLY THOSE THAT CLOSED ON THEIR OWN")
print("\nVEREDICTO:", "FUTILIDAD: no relanzar" if a == b == 0 else "there are pairs within reach: relaunch")
