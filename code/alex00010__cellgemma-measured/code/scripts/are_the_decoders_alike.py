#!/usr/bin/env python
"""Are the 13 decoders different from each other, or do they say almost the same thing?

The model ships 13 `mean_delta_global`, one per dataset, and the model card presents them as if choosing
yours mattered. If they correlate very highly among themselves, choosing a decoder changes little and the
piece is more ornamental than functional. And since we now have a BRAIN vector built by
us (`results/mean_delta_global_brain.json`, human iPSC neurons, scPerturb), it
can be put in the same matrix: a tissue that is NOT among the 13.

Two opposite readings, both informative:
  - high correlations -> the "mean response to a perturbation" is almost universal, and the
    brain would not be an exception: the lack of a neural decoder would matter little.
  - low correlations -> each tissue responds to its own thing, and then using k562 to ask
    about a neuron is as bad as it seemed.

CONFOUNDER, stated before looking: a highly expressed gene moves more in any tissue, so
part of any correlation is that (measured: rho |delta| vs expression = +0,53 to +0,71, see
`findings/brain-decoder.md`). That is why the correlation between the genes of the
same DECILE of mean |delta| is also given, which is the size-controlled version, and a null by
shuffling.

Usage:  python -I scripts/are_the_decoders_alike.py [model_folder]
"""
import glob, json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

MODELO = sys.argv[1] if len(sys.argv) > 1 else "model"


def spearman(a, b):
    ra = np.argsort(np.argsort(a)).astype(np.float64)
    rb = np.argsort(np.argsort(b)).astype(np.float64)
    ra -= ra.mean(); rb -= rb.mean()
    d = np.sqrt((ra @ ra) * (rb @ rb))
    return float(ra @ rb / d) if d > 0 else float("nan")


def main():
    vec = {}
    for p in sorted(glob.glob(os.path.join(MODELO, "decoders", "*", "mean_delta_global.json"))):
        n = os.path.basename(os.path.dirname(p))
        vec[n] = {k.upper(): float(v) for k, v in json.load(open(p, encoding="utf-8")).items()}
    cer = "results/mean_delta_global_brain.json"
    if os.path.exists(cer):
        vec["CEREBRO*"] = {k.upper(): float(v) for k, v in json.load(open(cer, encoding="utf-8")).items()}
    nombres = list(vec)
    print(f"{len(nombres)} vectors: {', '.join(nombres)}")
    print("(* the brain one we built ourselves with public data, it does not ship with the model)\n")

    rng = np.random.default_rng(0)
    M = np.full((len(nombres), len(nombres)), np.nan)
    comunes = np.zeros_like(M, dtype=int)
    for i, a in enumerate(nombres):
        for j, b in enumerate(nombres):
            if j <= i:
                continue
            g = sorted(set(vec[a]) & set(vec[b]))
            if len(g) < 500:
                continue
            x = np.array([vec[a][k] for k in g]); y = np.array([vec[b][k] for k in g])
            M[i, j] = M[j, i] = spearman(x, y)
            comunes[i, j] = comunes[j, i] = len(g)
    anc = max(len(n) for n in nombres)
    print("SPEARMAN between the vectors (common genes):")
    print(" " * (anc + 1) + " ".join(f"{n[:6]:>6s}" for n in nombres))
    for i, a in enumerate(nombres):
        print(f"{a:{anc}s} " + " ".join("     ." if i == j else
              (f"{M[i,j]:6.2f}" if M[i, j] == M[i, j] else "     -") for j in range(len(nombres))))

    fuera = [M[i, j] for i in range(len(nombres)) for j in range(i + 1, len(nombres))
             if M[i, j] == M[i, j]]
    print(f"\n{len(fuera)} pairs · median {np.median(fuera):+.3f} · "
          f"min {min(fuera):+.3f} · max {max(fuera):+.3f}")

    # null: shuffle the genes of one of the two
    nulos = []
    for _ in range(30):
        a, b = rng.choice(nombres, 2, replace=False)
        g = sorted(set(vec[a]) & set(vec[b]))
        x = np.array([vec[a][k] for k in g]); y = np.array([vec[b][k] for k in g])
        nulos.append(spearman(x, rng.permutation(y)))
    print(f"null (one shuffled vector, 30 pairs): median {np.median(nulos):+.3f} · "
          f"sd {np.std(nulos):.3f}")

    print("\nAnd the BRAIN one against each (the tissue that is NOT among the 13):")
    if "CEREBRO*" in nombres:
        ic = nombres.index("CEREBRO*")
        orden = sorted((j for j in range(len(nombres)) if j != ic and M[ic, j] == M[ic, j]),
                       key=lambda j: -M[ic, j])
        for j in orden:
            print(f"   {nombres[j]:12s} {M[ic, j]:+.3f}   ({comunes[ic, j]} genes comunes)")

    # with size controlled: correlation within each decile of mean |delta|
    print("\nWITH SIZE CONTROLLED (within each decile of mean |delta| of the pair):")
    def cond(a, b):
        g = sorted(set(vec[a]) & set(vec[b]))
        x = np.array([vec[a][k] for k in g]); y = np.array([vec[b][k] for k in g])
        esc = (np.abs(x) / (np.abs(x).std() or 1) + np.abs(y) / (np.abs(y).std() or 1))
        bordes = np.quantile(esc, np.linspace(0, 1, 11))
        dec = np.clip(np.searchsorted(bordes, esc, side="right") - 1, 0, 9)
        rs = [spearman(x[dec == d], y[dec == d]) for d in range(10) if (dec == d).sum() > 50]
        return float(np.median(rs))
    pares = [("k562", "tahoe"), ("k562", "hepg2"), ("tahoe", "vcc")]
    if "CEREBRO*" in nombres:
        pares += [("CEREBRO*", "k562"), ("CEREBRO*", "tahoe"), ("CEREBRO*", "l1000")]
    for a, b in pares:
        if a in vec and b in vec:
            i, j = nombres.index(a), nombres.index(b)
            print(f"   {a:10s} vs {b:10s} raw {M[i,j]:+.3f}  ->  by deciles {cond(a,b):+.3f}")

    json.dump({"nombres": nombres,
               "spearman": [[None if x != x else float(x) for x in fila] for fila in M],
               "mediana_parejas": float(np.median(fuera)),
               "nulo_mediana": float(np.median(nulos))},
              open("results/are_the_decoders_alike.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/are_the_decoders_alike.json")


if __name__ == "__main__":
    main()
