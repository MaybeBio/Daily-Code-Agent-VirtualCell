"""The McNemar bound of the gold standard: with 20 pairs, 13 against 11 is NOT a difference.

Why this script exists (cold review of 07/12/2026)
--------------------------------------------------
`findings/gold-standard-vs-a-constant.md` said that the constant "goes up" **beats**
CellGemma (13/20 against 11/20) and that "it is not a tie". That was stated WITHOUT any test, in the
only report in the repo that judges the work of another group. This measures it.

The two draws are scored over the SAME 20 pairs, so the test is exact McNemar
(binomial over the discordant ones). We do not have the pair-by-pair hit of the CellGemma draw of
`cellgemma-bench` -only its totals-, so the exact p cannot be computed: the
BOUND is computed, the smallest p compatible with 13 against 11, which is the case with the fewest
possible discordant pairs (2 in favor of the constant, 0 the other way). Any real split gives a larger p.

CRITERION (of interpretation, written before running it): if the bound is >= 0.05, the word
"beats" cannot be used and the sentence becomes "they are not distinguished". If it were < 0.05, the original
title stays.

    .venv/Scripts/python.exe -I scripts/mcnemar_bound_gold_standard.py [gold_folder]
"""
import json, os, sys
from math import comb


def binomial_dos_colas(b, c):
    """Exact McNemar: P(|discordant at least as unequal| ) with p = 1/2."""
    n = b + c
    if n == 0:
        return 1.0
    k = min(b, c)
    cola = sum(comb(n, i) for i in range(0, k + 1)) / 2.0 ** n
    return min(1.0, 2.0 * cola)


def main():
    carpeta = sys.argv[1] if len(sys.argv) > 1 else "third_party_data/zhaojie-bench"
    ruta = None
    for base, _, fs in os.walk(carpeta):
        for f in fs:
            if f == "ground_truth.json":
                ruta = os.path.join(base, f)
                break
        if ruta:
            break
    if not ruta:
        print(f"no encuentro ground_truth.json bajo {carpeta}")
        return 1
    gt = json.load(open(ruta, encoding="utf-8"))
    pares = gt["pairs"] if isinstance(gt, dict) and "pairs" in gt else gt
    # the unit that its own script scores is (question, gene), not the JSON entry:
    # 16 entries, 4 of them with two genes -> 20 pairs (score_gold_standard.py, lines 42-44)
    direcciones = [str(p.get("expected", "")).strip().lower()
                   for p in pares for _ in p["genes"]]
    n = len(direcciones)
    sube = direcciones.count("up")
    baja = direcciones.count("down")
    ning = direcciones.count("none")
    print(f"patron oro: {ruta}")
    print(f"pairs: {n} - expected up {sube} - down {baja} - no change {ning}")
    raras = sorted(set(direcciones) - {"up", "down", "none"})
    if raras:
        print(f"  WARNING, directions that make no sense: {raras}")
    print(f"-> answering ALWAYS 'up' gets it right {sube} of {n}")
    print()
    # the split that is in the report; if the file changed, let it fail here and not further down
    assert (n, sube, baja, ning) == (20, 13, 6, 1), (
        f"the gold standard is no longer 20/13/6/1 but {n}/{sube}/{baja}/{ning}: "
        "redo the figures of the report before reading the p")

    MODELO = 11          # the total published by cellgemma-bench for CellGemma
    CONST = sube         # 13
    print(f"constante {CONST}/{n} contra CellGemma {MODELO}/{n}: "
          f"difference of {CONST - MODELO} pairs\n")
    print("Exact McNemar, by possible splits of the discordant ones (b in favor of the constant,")
    print("c in favor of the model; b - c has to be the difference):")
    cotas = []
    for c in range(0, 6):
        b = c + (CONST - MODELO)
        if b < 0 or b + c > n:
            continue
        p = binomial_dos_colas(b, c)
        cotas.append(p)
        print(f"  b={b:2d}  c={c:2d}  (discordantes {b + c:2d})   p = {p:.3f}")
    cota = min(cotas)
    print(f"\nBOUND (the smallest p compatible with {CONST} against {MODELO}): {cota:.3f}")
    veredicto = ("it CANNOT be said 'beats': the test does not distinguish the model from the constant"
                 if cota >= 0.05 else "the difference is significant")
    print(f"VERDICT: {veredicto}")
    with open("results/mcnemar_bound_gold_standard.json", "w", encoding="utf-8") as f:
        json.dump({"pares": n, "sube": sube, "baja": baja, "constante": CONST,
                   "model": MODELO, "cota_p": cota, "veredicto": veredicto},
                  f, indent=1, ensure_ascii=False)
    print("-> results/mcnemar_bound_gold_standard.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
