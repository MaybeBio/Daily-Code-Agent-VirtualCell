#!/usr/bin/env python
"""What can be READ from the embedding of a gene? Linear probe, CPU, without sklearn.

From `findings/gene-embeddings.md` we know that the embedding of each gene carries structure. The
next question is of what. Hypothesis: it does not carry biology of the gene, it carries **statistics of the
screens**: how much it is expressed and how much it moves. If a linear regression on the embedding predicts
those two things, it is measured.

Hypothesis discarded beforehand (left written so as not to repeat it): that the distance to the centroid measured
"how much the model learned about that gene". The farthest are MYL2, CSRP3 and CYP11B1 -- heart and
adrenal, which are not in any training line. It does not measure that.

Targets, both from the model itself, without outside data:
  - log |mean_delta_global| of tahoe: how much that gene moves in the screen.
  - log1p of the baseline expression of the tahoe cell: how much it is expressed.
Control: the same targets shuffled. Without it, a small R2 cannot be interpreted.

Usage:  python -I scripts/probe_embedding_readout.py <emb.npy> <genes.json> [model_folder]
"""
import json, os, sys
import numpy as np

# the arguments are read in main(), so that the functions can be imported from another script
SEMILLA = 20261206


def rho(a, b):
    """Spearman by hand (without scipy): Pearson over the ranks."""
    ra, rb = np.argsort(np.argsort(a)).astype(float), np.argsort(np.argsort(b)).astype(float)
    ra -= ra.mean(); rb -= rb.mean()
    return float((ra @ rb) / (np.linalg.norm(ra) * np.linalg.norm(rb)))


def sonda(X, y, lam=10.0, semilla=SEMILLA):
    """Ridge with 80/20. -> (out-of-sample R2, out-of-sample Spearman rho)."""
    rnd = np.random.default_rng(semilla)
    i = rnd.permutation(len(y))
    corte = int(0.8 * len(y))
    tr, te = i[:corte], i[corte:]
    Xtr = np.hstack([X[tr], np.ones((len(tr), 1))])
    Xte = np.hstack([X[te], np.ones((len(te), 1))])
    A = Xtr.T @ Xtr + lam * np.eye(Xtr.shape[1])
    w = np.linalg.solve(A, Xtr.T @ y[tr])
    p = Xte @ w
    r2 = 1 - np.sum((y[te] - p) ** 2) / np.sum((y[te] - y[te].mean()) ** 2)
    return float(r2), rho(y[te], p)


def main():
    EMB, GEN = sys.argv[1], sys.argv[2]
    MODELO = sys.argv[3] if len(sys.argv) > 3 else "model"
    E = np.load(EMB).astype(np.float64)
    genes = json.load(open(GEN, encoding="utf-8"))
    E = E - E.mean(0, keepdims=True)
    E = E / np.linalg.norm(E, axis=1, keepdims=True)      # direction only

    md = {k.upper(): float(v) for k, v in
          json.load(open(os.path.join(MODELO, "decoders", "tahoe", "mean_delta_global.json"),
                         encoding="utf-8")).items()}
    ctrls = json.load(open(os.path.join(MODELO, "controls_sample.json"), encoding="utf-8"))["tahoe"]
    expr = dict(zip((g.upper() for g in ctrls["genes"]), ctrls["cells"][0]["expression"]))

    dianas = {
        "cuanto MUEVE (log |mean_delta|)": np.array([np.log10(abs(md.get(g, 0.0)) + 1e-9) for g in genes]),
        "how much it is EXPRESSED (log1p baseline)": np.array([np.log1p(expr.get(g, 0.0)) for g in genes]),
    }
    print(f"{len(genes)} genes · embedding {E.shape[1]} dimensiones · ridge 80/20\n")
    print(f"{'diana':34s} {'R2':>7s} {'Spearman':>9s}   {'R2 shuffled':>12s} {'rho shuffled':>13s}")
    print("-" * 82)
    out = {}
    rnd = np.random.default_rng(SEMILLA)
    for nombre, y in dianas.items():
        ok = np.isfinite(y)
        r2, rr = sonda(E[ok], y[ok])
        yb = y[ok].copy(); rnd.shuffle(yb)
        r2b, rrb = sonda(E[ok], yb)
        out[nombre] = {"r2": r2, "spearman": rr, "r2_barajado": r2b, "spearman_barajado": rrb,
                       "n": int(ok.sum())}
        print(f"{nombre:34s} {r2:7.3f} {rr:9.3f}   {r2b:12.3f} {rrb:13.3f}")
    print("\nReading: if the R2 is high and the shuffled one ~0, the direction of the embedding of a gene carries")
    print("written the statistics that that gene has in the screens. That would explain the structure")
    print("of the embeddings report without the model needing to know the biology of the gene.")
    json.dump(out, open("results/probe_embedding_readout.json", "w", encoding="utf-8"), indent=1)
    print("\n-> results/probe_embedding_readout.json")


if __name__ == "__main__":
    main()
