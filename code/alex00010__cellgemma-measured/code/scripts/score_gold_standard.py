"""Scores responses of a perturbation model against the literature gold standard of
`ZhaojieC/cellgemma-bench` (Chai & Karniadakis, Apache 2.0), WITHOUT running their code.

Own implementation of the rule that their README documents, so it can be checked:
  - a pair gets it right when MORE complete responses name the gene in the expected direction
    than against it;
  - a pair whose source found no change ("none") gets it right when NO complete response
    names it;
  - the mean-change reference gives a number to everything, so it is only scored on the pairs
    with a direction.

Usage (third-party files are passed as a path, never imported):

  # validate itself by reproducing the four published numbers of their repo
  .venv/Scripts/python.exe -I scripts/score_gold_standard.py --validate third_party_data/zhaojie-bench

  # score a table of ours:  question,gene,up,down,n
  .venv/Scripts/python.exe -I scripts/score_gold_standard.py third_party_data/zhaojie-bench mis.csv

No numpy or scipy: standard library only.
"""
import csv, json, os, sys

# The Windows console is cp1252 and the check/cross symbols make it blow up with a
# UnicodeEncodeError. The 06/12 dry run with dummy runs found it, before
# having the real ones: without this, scoring the globin run would have died on printing.
try:
    sys.stdout.reconfigure(encoding="utf-8", errors="replace")
except Exception:
    pass

# Their README: "--none-below 0.05" is OPTIONAL; by default only the sign decides. Setting 0.05 by
# default gave 2 of 11 instead of 6: the threshold swallows all the changes of the reference, which are
# from 0.009 to 0.17. It stays at 0 (off), which is what reproduces their numbers.
NADA = 0.0


def cargar_oro(carpeta):
    """-> {(question, gene): expected direction}, in the order of the file."""
    d = json.load(open(os.path.join(carpeta, "ground_truth.json"), encoding="utf-8"))
    oro = {}
    for p in d["pairs"]:
        for g in p["genes"]:
            oro[(p["question"], g)] = p["expected"]
        
    return oro


def leer_tabla(ruta):
    """Lee question,gene,up,down,n  o  question,gene,change."""
    with open(ruta, encoding="utf-8-sig", newline="") as f:
        filas = list(csv.DictReader(f))
    t = {}
    for r in filas:
        clave = (r["question"].strip(), r["gene"].strip())
        if r.get("change") not in (None, ""):
            t[clave] = ("cambio", float(r["change"]))
        else:
            t[clave] = ("cuentas", int(r["up"]), int(r["down"]), int(r["n"]))
    return t


def llamada(entrada):
    """What the table says for this pair: 'up', 'down', 'none' or None (unknown)."""
    if entrada is None:
        return None
    if entrada[0] == "cambio":
        c = entrada[1]
        if NADA > 0 and abs(c) < NADA:
            return "none"
        return "up" if c > 0 else "down"
    _, up, down, _n = entrada
    if up == 0 and down == 0:
        return "none"
    if up > down:
        return "up"
    if down > up:
        return "down"
    return "empate"


def puntuar(oro, tabla, solo_con_direccion=False):
    """-> (hits, scorable, detail). Follows the README rule, pair by pair."""
    aciertos = puntuables = 0
    detalle = []
    for (preg, gen), esperado in oro.items():
        e = tabla.get((preg, gen))
        if esperado == "none" and solo_con_direccion:
            continue                      # the reference is not scored on the "none" pairs
        puntuables += 1
        c = llamada(e)
        ok = (c == esperado) if esperado != "none" else (c == "none")
        aciertos += bool(ok)
        detalle.append((preg, gen, esperado, c if c is not None else "no data", bool(ok)))
    return aciertos, puntuables, detalle


def bloques(oro):
    """Separates monocyte from fetal globin, as their README does."""
    mono = {k: v for k, v in oro.items() if "monocytes" in k[0]}
    glob = {k: v for k, v in oro.items() if k[0] not in {p for p, _ in mono}}
    return mono, glob


def validar(carpeta):
    """Reproduces the four numbers that their README publishes. Fails if it does not add up."""
    oro = cargar_oro(carpeta)
    cg = leer_tabla(os.path.join(carpeta, "cellgemma_answers.csv"))
    ref = leer_tabla(os.path.join(carpeta, "dataset_average.csv"))
    mono, glob = bloques(oro)
    esperados = [
        ("monocito, CellGemma", mono, cg, False, 6, 12),
        ("monocyte, mean change", mono, ref, True, 6, 11),
        ("globina, CellGemma", glob, cg, False, 5, 8),
        ("globin, mean change", glob, ref, True, 2, 8),
    ]
    fallos = 0
    for nombre, o, t, solo_dir, ac_esp, n_esp in esperados:
        ac, n, _ = puntuar(o, t, solo_dir)
        bien = (ac, n) == (ac_esp, n_esp)
        fallos += not bien
        print(f'  {"OK " if bien else "MAL"} {nombre:<24} {ac} de {n}   (publicado {ac_esp} de {n_esp})')
    if fallos:
        print(f"\n{fallos} of 4 do not add up: the rule is not the one we think, do NOT use the scorer.")
        return 1
    print("\n4 of 4 reproduced: our rule is theirs. Scorer validated.")
    return 0


def main(argv):
    if "--validate" in argv:
        sueltos = [a for a in argv[1:] if not a.startswith("--")]
        if not sueltos:
            sys.exit("The folder with the gold standard files is missing. Example: python -I scripts/score_gold_standard.py --validate third_party_data/zhaojie-bench")
        carpeta = sueltos[0]
        print(f"Validating against the tables published in {carpeta}\n")
        return validar(carpeta)
    if len(argv) < 3:
        print(__doc__)
        return 2
    carpeta, mia = argv[1], argv[2]
    oro = cargar_oro(carpeta)
    tabla = leer_tabla(mia)
    ref = leer_tabla(os.path.join(carpeta, "dataset_average.csv"))
    mono, glob = bloques(oro)
    for nombre, o in (("monocito", mono), ("globina fetal", glob)):
        ac, n, det = puntuar(o, tabla, False)
        ar, nr, _ = puntuar(o, ref, True)
        print(f"\n{nombre}: nuestra tabla {ac} de {n}   ·   cambio medio {ar} de {nr}")
        for preg, gen, esp, dicho, ok in det:
            print(f'   {"✔" if ok else "✘"} {preg:<22} {gen:<8} esperado {esp:<5} dicho {dicho}')
    sin = [k for k in oro if k not in tabla]
    if sin:
        print(f"\nNo data in our table ({len(sin)} of {len(oro)}): count as failures.")
    return 0


if __name__ == "__main__":
    sys.exit(main(sys.argv))
