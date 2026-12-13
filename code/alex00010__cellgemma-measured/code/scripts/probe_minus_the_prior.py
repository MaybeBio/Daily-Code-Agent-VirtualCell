#!/usr/bin/env python
"""If you remove "how much it moves" from the embedding of a gene, is there biology left?

Step 5 of RESEARCH-LINE.md, and the measure that closes `findings/the-prior-is-in-the-token.md`. There it was established
that the direction of the embedding predicts log |mean_delta_global| with rho 0.93. The question that is missing:
if that single direction is projected out, does the structure of gene families survive?

  - if it does NOT survive -> the embedding of a gene is, for practical purposes, that magnitude and little else;
  - if it DOES survive -> there is biology below the prior, and that is the interesting thing about the model.

Criterion written BEFORE seeing it (RESEARCH-LINE.md): that the positive controls (interferon, globins)
fall to the level of chance when that direction is projected out.

AMENDMENT of 06/12 01:30, first attempt FAILED and why: I started by projecting out the
DIRECTION of the ridge weights. It does not work. With correlated variables, removing the direction of
w does not erase the predictability: the probe went down from R2 0.804 to 0.781, that is, the information of
"how much it moves" is spread out, not on one axis. An ablation that does not ablate proves nothing, and
presenting "the families survive" with that would have been an error.
The right thing is to RESIDUALIZE: remove from each coordinate of the embedding its part explained by y,
E_res = E - y (y'E / y'y). That way no coordinate stays correlated with y and no linear probe
can predict it. It is checked by demanding R2 ~ 0 before looking at the families.

Essential control: do the same with a RANDOM y. Removing 1 of 2,560 dimensions
should not change anything by itself; if chance also knocks down the families, the measure is no good.

Usage:  python -I scripts/probe_minus_the_prior.py <emb.npy> <genes.json> [model_folder]
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from probe_embeddings import GRUPOS            # the same families, untouched
from probe_embedding_readout import rho, sonda

SEMILLA = 20261206
N_NULO = 2000


def direccion_del_prior(E, y, lam=10.0):
    """The (unit) direction that best predicts y linearly. Ridge over the whole set."""
    X = np.hstack([E, np.ones((len(E), 1))])
    w = np.linalg.solve(X.T @ X + lam * np.eye(X.shape[1]), X.T @ y)[:-1]
    return w / np.linalg.norm(w)


def residualiza(E, y):
    """Removes from each coordinate of the embedding its part linearly explained by y.

    E_res = E - y (y'E / y'y). It leaves all the coordinates uncorrelated with y, so no linear
    probe can predict y. It is what has to be done, and not projecting out the direction of
    the weights (see the amendment in the header).
    """
    yc = y - y.mean()
    b = (yc @ E) / (yc @ yc)
    F = E - np.outer(yc, b)
    n = np.linalg.norm(F, axis=1, keepdims=True)
    return F / np.where(n > 0, n, 1.0)


def dentro(M):
    A = M / np.linalg.norm(M, axis=1, keepdims=True)
    C = A @ A.T
    return float(C[np.triu_indices(len(M), 1)].mean())


def familias(E, pos, uni, fondo, rnd, etiqueta):
    """-> {family: (cosine within, percentile against the null)}"""
    out = {}
    for nombre, gs in GRUPOS.items():
        hay = [g for g in gs if g in uni]
        if len(hay) < 3:
            continue
        obs = dentro(E[[pos[g] for g in hay]])
        nulos = np.sort(np.array([dentro(E[[pos[g] for g in rnd.sample(fondo, len(hay))]])
                                  for _ in range(N_NULO)]))
        pct = float(np.searchsorted(nulos, obs) / len(nulos) * 100)
        out[nombre] = (obs, pct)
    return out


def main():
    import random
    EMB, GEN = sys.argv[1], sys.argv[2]
    MODELO = sys.argv[3] if len(sys.argv) > 3 else "model"

    genes = json.load(open(GEN, encoding="utf-8"))
    E0 = np.load(EMB).astype(np.float64)
    E0 = E0 - E0.mean(0, keepdims=True)
    uni = set(genes)
    pos = {g: i for i, g in enumerate(genes)}

    md = {k.upper(): float(v) for k, v in
          json.load(open(os.path.join(MODELO, "decoders", "tahoe", "mean_delta_global.json"),
                         encoding="utf-8")).items()}
    y = np.array([np.log10(abs(md.get(g, 0.0)) + 1e-9) for g in genes])

    rnd_np = np.random.default_rng(SEMILLA)
    y_azar = y.copy(); rnd_np.shuffle(y_azar)      # same distribution, unrelated to the genes

    E_pri = residualiza(E0, y)
    E_azar = residualiza(E0, y_azar)
    En = E0 / np.linalg.norm(E0, axis=1, keepdims=True)

    print("1) Check that the projection does what it says (probe to 'how much it moves'):")
    for etq, M in (("as is", En), ("prior residualised out", E_pri), ("something random residualised out", E_azar)):
        r2, rr = sonda(M, y)
        print(f"   {etq:30s} R2 {r2:7.3f}   Spearman {rr:6.3f}")

    rnd = random.Random(SEMILLA)
    fondo = rnd.sample(sorted(uni), 400)
    a = familias(En, pos, uni, fondo, random.Random(SEMILLA), "tal cual")
    b = familias(E_pri, pos, uni, fondo, random.Random(SEMILLA), "without prior")
    c = familias(E_azar, pos, uni, fondo, random.Random(SEMILLA), "without chance")

    print("\n2) Family structure, before and after (cosine within - percentile against the null)")
    print(f"\n{'familia':22s} {'tal cual':>18s} {'without the prior':>18s} {'shuffled control':>18s}")
    print("-" * 80)
    for k in a:
        print(f"{k:22s} {a[k][0]:9.4f} {a[k][1]:6.1f}% "
              f"{b[k][0]:9.4f} {b[k][1]:6.1f}% {c[k][0]:9.4f} {c[k][1]:6.1f}%")
    json.dump({"tal_cual": a, "sin_prior": b, "sin_azar": c},
              open("results/probe_minus_the_prior.json", "w", encoding="utf-8"), indent=1)
    print("\nCriterion written before seeing it: if the positive controls fall to the level of chance when")
    print("the prior is removed (and do NOT fall when an arbitrary direction is removed), the embedding of a gene is")
    print("that magnitude and little else. If they hold up, there is biology below.")
    print("\n-> results/probe_minus_the_prior.json")


if __name__ == "__main__":
    main()
