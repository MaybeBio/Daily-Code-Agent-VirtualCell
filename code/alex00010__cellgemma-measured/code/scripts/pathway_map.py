#!/usr/bin/env python
"""What biology is written in the vocabulary of CellGemma and what is not: the pathways, in bulk.

Next step of RESEARCH-LINE.md. We already know that the embedding of a gene carries pathway membership, and that
it is not spelling (`findings/the-prior-is-in-the-token.md`, section 6). This does it at scale: measures
ALL the pathways of a public collection and ranks them.

The measure, per pathway: mean cosine among the genes of the pathway, with the embeddings centered and
normalized, against a null of groups of the SAME SIZE drawn at random from the universe of genes.
Trick to make it fast: the mean cosine of a group is (||sum of unit vectors||^2 - n)
/ (n(n-1)), so each group costs n x 2560 and not n^2 x 2560.

It is measured twice: with the embedding as is and with the residualized prior (all the linear
information about how much the gene moves removed), to see whether the order is the same.

Criterion written BEFORE seeing it (RESEARCH-LINE.md): that the pathways of the training tissues come out
on top and those of brain at the bottom.

Foreign files are passed as a path and never imported.

Usage:  python -I scripts/pathway_map.py <ReactomePathways.gmt> <emb.npy> <genes.json> [model]
            [ReactomePathwaysRelation.txt] [ReactomePathways.txt]
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_minus_the_prior import residualiza

REL = NOM = None
SEMILLA = 20261206
N_NULO = 1000
MIN_GENES, MAX_GENES = 5, 200
# AMENDMENT 06/12 02:05: the first attempt classified the nervous system pathways by words
# of the name. WRONG, and it showed in the result: "Presynaptic phase of homologous DNA pairing" is
# recombinacion de ADN, "Translocation of ZAP-70 to Immunological synapse" es inmunidad, "Meiotic
# synapsis" are chromosomes, and "glut" picked up GLUT4. The Reactome HIERARCHY is used: each pathway is
# assigned to its top-level domains (29 in human, among them "Neuronal System").
NEURONAL = "R-HSA-112316"


def unitarios(E):
    E = E - E.mean(0, keepdims=True)
    return E / np.linalg.norm(E, axis=1, keepdims=True)


def coseno_grupo(U, idx):
    """Mean cosine among pairs of the group, in O(n x d)."""
    s = U[idx].sum(0)
    n = len(idx)
    return float((s @ s - n) / (n * (n - 1)))


def tabla_de_nulos(U, rnd, n_nulo=N_NULO, nmax=MAX_GENES):
    """Nulls for ALL sizes at once: returns a matrix (nmax+1) x n_null, sorted.

    First version: a `choice` without replacement over the 19,720 genes for each group of the null,
    190,000 times. It took more than ten minutes. It is the same idea but done right: `n_nulo`
    PERMUTATIONS of the universe are drawn, and from each one the first `nmax` genes are taken; the cumulative
    sum of those unit vectors gives, in one pass, the value for all sizes at once
    (the mean cosine of a group is (||sum||^2 - n) / (n(n-1))). Two orders of magnitude
    faster, and each size still has `n_nulo` uniform subsets of that size.
    """
    N = len(U)
    V = np.empty((nmax + 1, n_nulo))
    V[:2] = np.nan                      # with fewer than 2 genes there are no pairs
    for k in range(n_nulo):
        idx = rnd.permutation(N)[:nmax]
        S = np.cumsum(U[idx], axis=0)   # S[j] = sum of the first j+1
        cuad = np.einsum("ij,ij->i", S, S)
        for n in range(2, nmax + 1):
            V[n, k] = (cuad[n - 1] - n) / (n * (n - 1))
    V[2:].sort(axis=1)
    return V


def jerarquia(rel, nombres):
    """-> (child -> parents, id -> name, roots). Human only."""
    padres = {}
    todos, con_padre = set(), set()
    with open(rel, encoding="utf-8") as fh:
        for l in fh:
            c = l.split()
            if len(c) == 2 and c[0].startswith("R-HSA") and c[1].startswith("R-HSA"):
                padres.setdefault(c[1], []).append(c[0])
                todos.update(c); con_padre.add(c[1])
    nom = {}
    with open(nombres, encoding="utf-8") as fh:
        for l in fh:
            c = l.rstrip(chr(10)).split(chr(9))   # without escapes: the heredoc eats them
            if len(c) >= 3 and c[2] == "Homo sapiens":
                nom[c[0]] = c[1]
    return padres, nom, sorted(todos - con_padre)


def dominios(rid, padres, raices):
    """The top-level domains to which a pathway belongs (can be more than one)."""
    vistos, pila, out = set(), [rid], set()
    rz = set(raices)
    while pila:
        x = pila.pop()
        if x in vistos:
            continue
        vistos.add(x)
        if x in rz:
            out.add(x)
        pila.extend(padres.get(x, []))
    return out


def carga_gmt(ruta, uni):
    """-> [(name, id, [genes of the universe])] with the admitted sizes."""
    out = []
    with open(ruta, encoding="utf-8") as fh:
        for linea in fh:
            p = linea.rstrip("\n").split("\t")
            if len(p) < 3:
                continue
            genes = sorted({g.strip().upper() for g in p[2:]} & uni)
            if MIN_GENES <= len(genes) <= MAX_GENES:
                out.append((p[0], p[1], genes))
    return out


def mide(U, rutas, pos, rnd):
    V = tabla_de_nulos(U, rnd)
    filas = []
    for nombre, rid, genes in rutas:
        n = len(genes)
        obs = coseno_grupo(U, [pos[g] for g in genes])
        v = V[n]
        pct = float(np.searchsorted(v, obs) / len(v) * 100)
        z = float((obs - v.mean()) / (v.std() + 1e-12))
        filas.append({"ruta": nombre, "id": rid, "n": n, "coseno": obs, "percentil": pct, "z": z})
    return filas


def main():
    global REL, NOM
    GMT, EMB, GEN = sys.argv[1], sys.argv[2], sys.argv[3]
    MODELO = sys.argv[4] if len(sys.argv) > 4 else "model"
    REL = sys.argv[5] if len(sys.argv) > 5 else None
    NOM = sys.argv[6] if len(sys.argv) > 6 else None

    genes = json.load(open(GEN, encoding="utf-8"))
    pos = {g: i for i, g in enumerate(genes)}
    E = np.load(EMB).astype(np.float64)
    U = unitarios(E)

    md = {k.upper(): float(v) for k, v in
          json.load(open(os.path.join(MODELO, "decoders", "tahoe", "mean_delta_global.json"),
                         encoding="utf-8")).items()}
    y = np.array([np.log10(abs(md.get(g, 0.0)) + 1e-9) for g in genes])
    U_sin = unitarios(residualiza(E - E.mean(0, keepdims=True), y))

    rutas = carga_gmt(GMT, set(genes))
    print(f"{len(rutas)} pathways of {MIN_GENES} to {MAX_GENES} genes | universe {len(genes)} genes\n")

    f = mide(U, rutas, pos, np.random.default_rng(SEMILLA))
    f_sin = {d["id"]: d for d in mide(U_sin, rutas, pos, np.random.default_rng(SEMILLA))}
    for d in f:
        d["z_sin_prior"] = f_sin[d["id"]]["z"]
        d["percentil_sin_prior"] = f_sin[d["id"]]["percentil"]

    cuantas = sum(1 for d in f if d["percentil"] >= 99)
    print(f"Pathways above the 99th percentile of their null: {cuantas} of {len(f)} "
          f"({cuantas/len(f)*100:.0f} %)")
    print(f"Median z: {np.median([d['z'] for d in f]):.1f}\n")

    f.sort(key=lambda d: -d["z"])
    print("THE 15 MOST WRITTEN in the vocabulary (z against its null)")
    print(f"{'ruta':58s} {'n':>4s} {'coseno':>8s} {'z':>7s} {'z without prior':>12s}")
    print("-" * 94)
    for d in f[:15]:
        print(f"{d['ruta'][:58]:58s} {d['n']:4d} {d['coseno']:8.4f} {d['z']:7.1f} {d['z_sin_prior']:12.1f}")

    print("\nTHE 10 LEAST written")
    print("-" * 94)
    for d in f[-10:]:
        print(f"{d['ruta'][:58]:58s} {d['n']:4d} {d['coseno']:8.4f} {d['z']:7.1f} {d['z_sin_prior']:12.1f}")

    if REL and NOM:
        padres, nom, raices = jerarquia(REL, NOM)
        for d in f:
            d["dominios"] = sorted(dominios(d["id"], padres, raices))
        print()
        print("BY top-level DOMAIN of Reactome (hierarchy, not words of the name)")
        print(f"{'dominio':44s} {'rutas':>6s} {'z mediano':>10s} {'over p99':>10s}")
        print("-" * 74)
        tabla = []
        for r in raices:
            dd = [d for d in f if r in d.get("dominios", ())]
            if len(dd) < 5:
                continue
            z = float(np.median([x["z"] for x in dd]))
            sobre = sum(1 for x in dd if x["percentil"] >= 99) / len(dd) * 100
            tabla.append((z, nom.get(r, r), len(dd), sobre, r))
        tabla.sort(reverse=True)
        for z, n_, k, sobre, r in tabla:
            marca = "  <-- cerebro" if r == NEURONAL else ""
            print(f"{n_[:44]:44s} {k:6d} {z:10.1f} {sobre:9.0f}%{marca}")
        neuro = [d for d in f if NEURONAL in d.get("dominios", ())]
        if neuro:
            print()
            print(f"The 'Neuronal System' pathways ({len(neuro)}), best to worst:")
            for d in neuro[:10]:
                print(f"    {d['ruta'][:56]:56s} {d['n']:4d} z {d['z']:6.1f}")
            print(f"    ... and the worst: {neuro[-1]['ruta'][:46]:46s} z {neuro[-1]['z']:6.1f}")

        # SIZE CONTROL: z grows with n for the same per-pair effect (the null narrows),
        # so comparing domains by z favors those with large pathways. For the
        # comparison to be valid, each brain pathway is measured against the pathways of SIMILAR SIZE
        # (+-25 %) of the rest, and it is looked at in what percentile of them it falls.
        pcts = []
        otras = [d for d in f if NEURONAL not in d.get("dominios", ())]
        for d in neuro:
            par = [o for o in otras if 0.75 * d["n"] <= o["n"] <= 1.33 * d["n"]]
            if len(par) >= 20:
                zs = sorted(o["z"] for o in par)
                import bisect
                pcts.append(bisect.bisect_left(zs, d["z"]) / len(zs) * 100)
        if pcts:
            print()
            print(f"SIZE CONTROL: each brain pathway against similarly sized ones from the rest")
            print(f"  median brain percentile: {np.median(pcts):.0f} (50 would be indistinguishable)")
            print(f"  brain pathways below the 25th percentile of the rest: "
                  f"{sum(1 for x in pcts if x < 25)} de {len(pcts)}")
            print(f"  above the 75th percentile: {sum(1 for x in pcts if x > 75)} of {len(pcts)}")

    json.dump(f, open("results/pathway_map.json", "w", encoding="utf-8"), ensure_ascii=False, indent=1)
    print("\n-> results/pathway_map.json")


if __name__ == "__main__":
    main()
