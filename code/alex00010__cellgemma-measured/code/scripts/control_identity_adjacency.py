#!/usr/bin/env python
"""The control that the identity Success was missing: what if the similarity were drift?

Found in the cold review of 07/12/2026. The null of `analysis_identity.py` shuffles the
label **run by run**, which destroys the replicate blocks. That answers "there is some
block structure", not "the blocks are the compound": a generation drift (GPU
status, cache, order) would make the test pass without the compound mattering at all.

The control, without a GPU and without regenerating: FALSE labels assigned to CONTIGUOUS blocks in
generation order (file mtime). If drift explained the result, the false ones would also
score high. And on the side it counts whether the generation was grouped or interleaved, which is what
decides whether the confounder is even possible.

Usage:  python -I scripts/control_identity_adjacency.py [folder] [condition]
"""
import glob, json, os, sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from analysis_identity import recuperacion, degenerada, firma

CARPETA = sys.argv[1] if len(sys.argv) > 1 else "results/identity"
CONDICION = sys.argv[2] if len(sys.argv) > 2 else "normal"


def main():
    reg = []
    for f in glob.glob(os.path.join(CARPETA, "r_*.json")):
        d = json.load(open(f, encoding="utf-8"))
        if CONDICION and d.get("condicion") != CONDICION:
            continue
        if degenerada(d.get("salida"), d.get("termino")):
            continue
        reg.append((os.path.getmtime(f), str(d["compuesto"]), firma(d["salida"])))
    if len(reg) < 10:
        print(f"not enough runs in {CARPETA} (condition {CONDICION!r})")
        return 1
    reg.sort()                                   # orden de generacion
    sec = [r[1] for r in reg]
    firmas = [r[2] for r in reg]
    k = len(set(sec))
    cambios = sum(1 for a, b in zip(sec, sec[1:]) if a != b)
    print(f"{len(reg)} usable runs ({CONDICION}), {k} compounds, in generation order")
    print(f"consecutive with a DIFFERENT compound: {cambios} of {len(sec)-1}")
    print(f"  -> grouped it would give ~{k-1}; interleaved, nearly {len(sec)-1}. "
          f"{'INTERLEAVED' if cambios > (len(sec)-1) * 0.8 else 'CLUSTERED: the confounder is possible'}")

    s_real, _ = recuperacion(sec, firmas)
    tam = len(firmas) // k
    falsas = [f"bloque{min(i // tam, k - 1)}" for i in range(len(firmas))]
    s_falso, _ = recuperacion(falsas, firmas)
    print(f"\n  TRUE label (the compound)              Success {s_real:.3f}")
    print(f"  FALSE label (contiguous blocks of {tam})  Success {s_falso:.3f}   <- the control")
    print(f"\nVEREDICTO: {'PASSES, the blocks are the compound and not the drift' if s_falso < 0.6 <= s_real else 'FAILS: drift explains part of the result'}")
    json.dump({"corridas": len(reg), "compuestos": k, "condicion": CONDICION,
               "consecutivas_distintas": cambios, "de": len(sec) - 1,
               "success_verdadera": s_real, "success_bloques_contiguos": s_falso},
              open("results/control_identity_adjacency.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("-> results/control_identity_adjacency.json")
    return 0


if __name__ == "__main__":
    sys.exit(main())
