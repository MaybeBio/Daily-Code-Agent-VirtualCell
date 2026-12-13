#!/usr/bin/env python
"""Can the two 4-bit batches be merged, or are they the same run counted twice?

The study of discordant genes (v2, k562, cap 8,192) was done in TWO different batches
and on different days, because one session does not reach the end:
  - batch A: 46 runs, replicates 0-11
  - batch B: 66 runs, replicates 0-16
The file names COLLIDE (`run_17-AAG_0.json` is in both) and replicates 0-11
overlap. Before merging them and running the preregistered test, two things have to be ruled out, and it has to be
done BEFORE looking at any result of the test:

  1. DUPLICATES. If the notebook fixed a seed, replicate 7 of one batch would be identical to that of the
     other and we would believe we had 112 runs while having 66. The generated text is compared.
  2. BATCH EFFECT. Two different sessions, on different days, with possibly different library
     versions. If one batch generates systematically longer lists or closes on its own
     more often, merging them brings in a bias that the test would not see. The three measures
     that describe a run without touching the question of the study are compared: length of the list,
     alternation and whether it closed on its own.

Criterion written before seeing it: they are merged if (a) there is not a single identical pair and (b) none of the
three measures separates the batches with p < 0.01 in a permutation of 10,000. If (b) fails, they are analyzed
separately and compared, which is poorer but honest.

Usage:  python -I scripts/merge_batches.py [folder_a] [folder_b]
"""
import glob, hashlib, json, os, random, statistics, sys

A = "results/k562_v2_partial/batch_a_46"
B = "results/k562_v2_partial/batch_b_66"
N_PERM = 10000
SEMILLA = 20261206
LIMITE_P = 0.01


def carga(carpeta):
    out = []
    for f in sorted(glob.glob(os.path.join(carpeta, "run_*.json"))):
        d = json.load(open(f, encoding="utf-8"))
        s = d.get("salida") or ""
        n = os.path.basename(f)[4:-5].rsplit("_", 1)
        out.append({"fichero": os.path.basename(f), "compuesto": n[0], "replica": int(n[1]),
                    "salida": s, "sha": hashlib.sha256(s.encode("utf-8")).hexdigest(),
                    "n_tokens": len(s.split()),
                    "termino": 1.0 if str(d.get("termino")).lower() in ("true", "1") else 0.0,
                    "alternancia": float(d.get("alternancia", "nan"))})
    return out


def permuta(xa, xb, rnd, n=N_PERM):
    """Two-tailed p for the difference of means, shuffling the batch label."""
    obs = abs(statistics.mean(xa) - statistics.mean(xb))
    todo = list(xa) + list(xb)
    k = len(xa)
    peor = 0
    for _ in range(n):
        rnd.shuffle(todo)
        if abs(statistics.mean(todo[:k]) - statistics.mean(todo[k:])) >= obs:
            peor += 1
    return obs, (peor + 1) / (n + 1)


def main():
    ca = sys.argv[1] if len(sys.argv) > 1 else A
    cb = sys.argv[2] if len(sys.argv) > 2 else B
    a, b = carga(ca), carga(cb)
    if not a or not b:
        sys.exit(f"missing runs: {len(a)} in {ca}, {len(b)} in {cb}")
    print(f"batch A: {len(a)} runs ({ca})")
    print(f"batch B: {len(b)} runs ({cb})")
    print()

    print("1. DUPLICADOS (texto generado identico)")
    sa = {x["sha"]: x["fichero"] for x in a}
    iguales = [(x["fichero"], sa[x["sha"]]) for x in b if x["sha"] in sa]
    # and the case that really worries: same compound+replicate pair
    pares = {(x["compuesto"], x["replica"]): x for x in a}
    mismo_par = [(x["compuesto"], x["replica"]) for x in b
                 if (x["compuesto"], x["replica"]) in pares
                 and pares[(x["compuesto"], x["replica"])]["sha"] == x["sha"]]
    print(f"   identical texts between lots: {len(iguales)}")
    print(f"   of those, same compound+replicate pair: {len(mismo_par)}")
    if iguales:
        for x, y in iguales[:5]:
            print(f"     {y}  ==  {x}")
    solapan = sum(1 for x in b if (x["compuesto"], x["replica"]) in pares)
    print(f"   compound+replicate pairs that overlap: {solapan} "
          f"(if there are no duplicates, they are independent samples with the same name)")
    print()

    print("2. BATCH EFFECT (label permutation, 10,000)")
    rnd = random.Random(SEMILLA)
    filas = {}
    print(f"   {'measure':16s} {'lot A':>10s} {'lot B':>10s} {'diff':>9s} {'p':>8s}")
    print("   " + "-" * 56)
    for clave, etiq in (("n_tokens", "genes emitted"), ("alternancia", "alternation"),
                        ("termino", "closed on its own")):
        xa = [x[clave] for x in a if x[clave] == x[clave]]
        xb = [x[clave] for x in b if x[clave] == x[clave]]
        dif, p = permuta(xa, xb, rnd)
        filas[clave] = {"a": statistics.mean(xa), "b": statistics.mean(xb), "dif": dif, "p": p}
        print(f"   {etiq:16s} {statistics.mean(xa):10.3f} {statistics.mean(xb):10.3f} "
              f"{dif:9.3f} {p:8.4f}")
    print()

    hay_dup = len(iguales) > 0
    hay_lote = any(f["p"] < LIMITE_P for f in filas.values())
    print("VERDICT (criterion written before looking):")
    if hay_dup:
        print("   They are NOT merged: there are repeated runs between batches.")
    elif hay_lote:
        print(f"   they are NOT pooled as they are: some measurement separates the lots at p < {LIMITE_P}.")
        print("   They are analyzed separately and the two results are compared.")
    else:
        print(f"   THEY POOL: {len(a)} + {len(b)} = {len(a)+len(b)} independent runs.")
        print("   When merging they must be RENAMED: the names collide. Suggestion: prefix a_ and b_.")
    os.makedirs("results", exist_ok=True)
    json.dump({"lote_a": {"carpeta": ca, "n": len(a)}, "lote_b": {"carpeta": cb, "n": len(b)},
               "duplicados": len(iguales), "solapan_nombre": solapan,
               "efecto_lote": filas, "limite_p": LIMITE_P,
               "se_juntan": not (hay_dup or hay_lote)},
              open("results/merge_batches.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/merge_batches.json")


if __name__ == "__main__":
    main()
