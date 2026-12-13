"""Does the prompt of a knockdown already carry the gene of the answer written in it? 06/12/2026, 04:40.

WHY. The fetal globin draw is the only measure in the repo that compares CellGemma against the
LITERATURE instead of against itself: four knockdowns (BCL11A, ZBTB7A, KLF1 -> HBG1/HBG2
go up; GATA1 -> they go down). But the prompt of a knockdown does not carry the bare gene symbol: it carries
the KNOWLEDGE GRAPH SENTENCE (`kg_sentences.json`), which is the gene with its functional
neighbors. If that sentence already names HBG1, then getting "HBG1" right does not demonstrate biology: the gene
was written in front of it. It is the same problem as the window of 1,000 in the discordant test, and
it has to be measured BEFORE seeing the result, not after.

WHAT IS MEASURED, for each scored gold standard pair that is a knockdown:
  - arista_directa : the sentence has the line "<perturbed> functional <ANSWER_GENE>".
  - en_la_frase    : the gene appears in the sentence, but in a second-order line (among
                     neighbors), not hanging from the perturbed gene.
  - no_esta        : the sentence does not name it.

THE NULL, which is what makes the datum interpretable: for each answer gene it is counted in
how many of the 19,881 sentences it appears. If HBG1 appears in 50, the probability that the sentence of
any gene names it is 0.25 %, and finding it in 3 of 4 knockdowns chosen by the
literature is no accident. The exact probability under that null is given.

WHAT THE LEAK IS NOT. The graph has ONE SINGLE type of relation, "functional" (checked here:
1,248,735 edges, a single word in the middle). So the sentence says WHICH GENES are
related and never HOW: no direction, no sign, no mechanism. The leak gives away the gene, not the
answer. The gold standard scores the DIRECTION, which is not in the prompt.

READING CRITERION, written before having the globin runs:
  If an answer gene is in the sentence, getting its DIRECTION right still counts, but
  "naming" it does not count as a finding. And the question whose gene is NOT in the sentence becomes
  the important one: it is the only one that measures prediction and not reading.

Usage:  python -I scripts/graph_leak.py [bench_folder] [model_folder]
"""
import json, math, os, sys
from collections import Counter
import numpy as np

BENCH = "third_party_data/zhaojie-bench"
MODELO = "model"


def carga(bench=BENCH, modelo=MODELO):
    kg = json.load(open(os.path.join(modelo, "kg_sentences.json"), encoding="utf-8"))
    q = json.load(open(os.path.join(bench, "questions.json"), encoding="utf-8"))
    gt = json.load(open(os.path.join(bench, "ground_truth.json"), encoding="utf-8"))
    preg = {v["tag"]: v for v in q["questions"]}
    return kg, preg, gt["pairs"], q.get("watch", [])


def relaciones(kg):
    """The whole graph: how many edges and how many relation types."""
    rel = Counter(); aristas = 0
    for s in kg.values():
        for l in s.split("\n"):
            p = l.split()
            if len(p) == 3:
                rel[p[1]] += 1; aristas += 1
    return aristas, rel


def nivel(kg, perturbado, gen):
    """arista_directa / en_la_frase / no_esta (stored labels), and the first-order neighbours."""
    s = kg.get(perturbado)
    if s is None:
        return "sin_frase", []
    lineas = [l.split() for l in s.split("\n")]
    vecinos = [p[2] for p in lineas if len(p) == 3 and p[0] == perturbado]
    if gen in vecinos:
        return "arista_directa", vecinos
    nombrados = {w for p in lineas for w in p if w != "functional"}
    return ("en_la_frase" if gen in nombrados else "no_esta"), vecinos


def frecuencia(kg, gen):
    """In how many sentences of the graph `gen` appears (the null)."""
    n = 0
    for s in kg.values():
        if gen in {w for l in s.split("\n") for w in l.split() if w != "functional"}:
            n += 1
    return n


def contexto(ds, modelo=MODELO, k=1000):
    """What the prompt carries of that cell: control expression, rank and the two windows.

    It is needed to try to KNOCK DOWN the reading of the leak. If the gene that stays clean is not
    expressed in the control, or is not in the vocabulary, its cleanliness is worth nothing: it could not
    be named for reasons unrelated to biology.
    """
    ca = json.load(open(os.path.join(modelo, "controls_sample.json"), encoding="utf-8"))[ds]
    md = json.load(open(os.path.join(modelo, "decoders", ds, "mean_delta_global.json"),
                        encoding="utf-8"))
    md = {kk.upper(): float(v) for kk, v in md.get("mean_delta_global", md).items()}
    genes = [g.upper() for g in ca["genes"]]
    ctrl = np.array(ca["cells"][0]["expression"], dtype=np.float64)
    base = np.maximum(0.0, ctrl + np.array([md.get(g, 0.0) for g in genes]))
    orden = [genes[i] for i in np.argsort(ctrl)[::-1] if ctrl[i] > 0]
    ordb = [genes[i] for i in np.argsort(base)[::-1] if base[i] > 0]
    return {"expr": {g: float(ctrl[i]) for i, g in enumerate(genes)},
            "puesto": {g: i for i, g in enumerate(orden)}, "vivos": len(orden),
            "source": set(orden[:k]), "mean": set(ordb[:k])}


def al_menos(k, n, p):
    """P(X >= k) with X ~ Bin(n, p): the probability of the leak by chance."""
    return sum(math.comb(n, i) * p ** i * (1 - p) ** (n - i) for i in range(k, n + 1))


def main():
    bench = sys.argv[1] if len(sys.argv) > 1 else BENCH
    modelo = sys.argv[2] if len(sys.argv) > 2 else MODELO
    kg, preg, pares, watch = carga(bench, modelo)

    aristas, rel = relaciones(kg)
    print(f"THE GRAPH: {len(kg)} genes | {aristas} edges | relation types {dict(rel)}")
    print("  One single type: the sentence says WHICH genes are related, never HOW. No direction")
    print("  no sign no mechanism. What can leak is the GENE, not the answer.")
    tam = sorted(len({w for l in s.split("\n") for w in l.split() if w != "functional"})
                 for s in kg.values())
    print(f"  genes named per sentence: median {tam[len(tam)//2]} | max {tam[-1]}")
    print()

    # scored pairs that are knockdowns
    filas = []
    for p in pares:
        tags = [t for t in p["tags"] if t in preg and preg[t].get("kind") == "knockdown"]
        if not tags:
            continue
        pert = preg[tags[0]]["target"]
        for gen in p["genes"]:
            niv, vecinos = nivel(kg, pert, gen)
            filas.append({"pregunta": p["question"], "perturbado": pert, "gen": gen,
                          "espera": p["expected"], "nivel": niv, "vecinos": len(vecinos),
                          "tags": tags})
    if not filas:
        sys.exit("no scored pair is a knockdown")

    frec = {g: frecuencia(kg, g) for g in sorted({f["gen"] for f in filas})}
    print("THE LEAK, pair by pair (only the knockdowns that the gold standard scores):")
    print(f"  {'question':<22}{'gene':<7}{'expects':<8}{'level':<16}neighbours")
    for f in filas:
        print(f"  {f['pregunta']:<22}{f['gen']:<7}{f['espera']:<8}{f['nivel']:<16}{f['vecinos']}")
    print()
    print("THE NULL: in how many of the graph sentences each answer gene appears")
    for g, n in frec.items():
        print(f"  {g:<7} in {n:5d} / {len(kg)} sentences  (any given gene names it in the "
              f"{100*n/len(kg):.2f} %)")
    print()
    for g in frec:
        sub = [f for f in filas if f["gen"] == g]
        k = sum(f["nivel"] in ("arista_directa", "en_la_frase") for f in sub)
        p0 = frec[g] / len(kg)
        print(f"  {g}: {k} of the {len(sub)} scored knockdowns name it. "
              f"By chance, P(>= {k}) = {al_menos(k, len(sub), p0):.3g}")
    print()

    # --- intentar tumbarlo ---------------------------------------------------------------
    ds = {preg[f["tags"][0]]["dataset"] for f in filas}
    ctx = contexto(sorted(ds)[0], modelo) if len(ds) == 1 else None
    if ctx:
        print(f"CAN IT BE KNOCKED DOWN? The gene that stays clean, can it be named? (cell "
              f"{sorted(ds)[0]}, basal cell:0)")
        for g in sorted({f["gen"] for f in filas}):
            e = ctx["expr"].get(g)
            if e is None:
                print(f"  {g:<7} is NOT in that cell's vocabulary: its cleaning does NOT count")
                continue
            print(f"  {g:<7} expression {e:7.3f} | rank {ctx['puesto'].get(g, '-')} of "
                  f"{ctx['vivos']} · en Source {g in ctx['source']} · "
                  f"en Mean Global {g in ctx['mean']}")
        print("  And the PERTURBED gene, is it expressed in the control that it is given?")
        for pg in sorted({f["perturbado"] for f in filas}):
            e = ctx["expr"].get(pg)
            print(f"  {pg:<7} expression {e if e is None else round(e, 3)}"
                  f"{'  <- ZERO in the control: the knockdown of a silent gene' if e == 0 else ''}")
        print()

    limpios = [f for f in filas if f["nivel"] == "no_esta"]
    print("READING (criterion written before having the globin runs):")
    print(f"  Pairs with the gene ALREADY in the prompt: {len(filas)-len(limpios)} of {len(filas)}.")
    if limpios:
        print("  CLEAN pairs, those that measure prediction and not reading:")
        for f in limpios:
            print(f"    - {f['pregunta']} -> {f['gen']} ({f['espera']})")
    else:
        print("  NO pair stays clean: the answer gene goes in the prompt in all of them.")
    print("  In the dirty ones, getting the DIRECTION right still counts (the graph does not carry it);")
    print("  naming the gene, it does not.")

    os.makedirs("results", exist_ok=True)
    if ctx:
        for f in filas:
            f["expr_control"] = ctx["expr"].get(f["gen"])
            f["puesto_control"] = ctx["puesto"].get(f["gen"])
            f["en_ventana"] = f["gen"] in ctx["source"] or f["gen"] in ctx["mean"]
            f["perturbado_expr"] = ctx["expr"].get(f["perturbado"])
    json.dump({"genes_en_el_grafo": len(kg), "aristas": aristas, "relaciones": dict(rel),
               "frecuencia_nulo": frec, "pares": filas,
               "limpios": [f"{f['pregunta']} -> {f['gen']}" for f in limpios]},
              open("results/graph_leak.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/graph_leak.json")


if __name__ == "__main__":
    main()
