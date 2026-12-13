#!/usr/bin/env python
"""Does the prior written in the token work for a tissue that the model never saw?

Analysis PREREGISTERED in `preregistrations/does-the-prior-work-for-brain.md` (06/12/2026, 04:19).
It is run only once.

It was already measured that a gene's embedding predicts how much that gene moves in `tahoe` (rho 0.930).
Now we have a BRAIN `mean_delta_global` built by us and validated against the model's
`norman` (rho +0.935). So it can be asked whether the prior transfers.

Usage:  python -I scripts/does_the_prior_work_for_brain.py [emb.npy] [emb_genes.json] [model_folder]
"""
import json, os, sys
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import probe_embedding_readout as sl

EMB = sys.argv[1] if len(sys.argv) > 1 else "emb_genes.npy"
GEN = sys.argv[2] if len(sys.argv) > 2 else "emb_genes.json"
MODELO = sys.argv[3] if len(sys.argv) > 3 else "model"


def carga(nombre):
    p = ("results/mean_delta_global_brain.json" if nombre == "CEREBRO"
         else os.path.join(MODELO, "decoders", nombre, "mean_delta_global.json"))
    return {k.upper(): float(v) for k, v in json.load(open(p, encoding="utf-8")).items()}


def main():
    E = np.load(EMB)
    genes = [g.upper() for g in json.load(open(GEN, encoding="utf-8"))]
    pos = {g: i for i, g in enumerate(genes)}
    dianas = ["tahoe", "k562", "norman", "CEREBRO"]
    vec = {d: carga(d) for d in dianas}
    comunes = sorted(set(genes).intersection(*[set(v) for v in vec.values()]))
    print(f"embedding {E.shape} · {len(genes)} genes · {len(comunes)} common to the 4 targets\n")
    idx = np.array([pos[g] for g in comunes])
    X = E[idx].astype(np.float64)
    # tahoe baseline expression, as a reference for the confounder
    c = json.load(open(os.path.join(MODELO, "controls_sample.json"), encoding="utf-8"))["tahoe"]
    expr = {g.upper(): float(v) for g, v in zip(c["genes"], c["cells"][0]["expression"])}

    print(f"{'diana':14s} {'R2 out':>9s} {'Spearman':>9s} {'R2 baraj':>9s} {'rho baraj':>10s}")
    print("-" * 56)
    res = {}
    rng = np.random.default_rng(0)
    for d in dianas + ["baseline expression (confounder)"]:
        if d.startswith("expresion"):
            y = np.log1p(np.array([expr.get(g, 0.0) for g in comunes]))
        else:
            y = np.log(np.abs(np.array([vec[d][g] for g in comunes])) + 1e-12)
        r2, rho = sl.sonda(X, y)
        r2b, rhob = sl.sonda(X, rng.permutation(y))
        res[d] = {"r2": r2, "rho": rho, "r2_baraj": r2b, "rho_baraj": rhob}
        print(f"{d:14s} {r2:9.3f} {rho:9.3f} {r2b:9.3f} {rhob:10.3f}")

    ref, cer = res["tahoe"]["rho"], res["CEREBRO"]["rho"]
    caida = ref - cer
    print(f"\ndrop for BRAIN relative to tahoe: {caida:+.3f}")
    otras = max(ref - res[d]["rho"] for d in ("k562", "norman"))
    print(f"largest drop among the TRAINING ones (k562, norman): {otras:+.3f}")
    if otras > 0.25:
        v = ("THE CRITERION IS NOT INTERPRETED: the training targets already fall a lot among themselves, "
             "the probe measures 'similar to tahoe'")
    elif caida < 0.15:
        v = "THE PRIOR TRANSFERS to a new tissue"
    elif caida > 0.35:
        v = "DOES NOT TRANSFER: the prior belongs to the training tissue"
    else:
        v = "TRANSFERENCIA PARCIAL"
    print(f"VERDICT BY THE PREREGISTERED CRITERION: {v}")
    print(f"\nconfounder reference (predicting baseline EXPRESSION): "
          f"rho {res['baseline expression (confounder)']['rho']:.3f}")
    json.dump({"comunes": len(comunes), "results": res, "caida_cerebro": caida,
               "caida_entrenamiento": otras, "veredicto": v},
              open("results/does_the_prior_work_for_brain.json", "w", encoding="utf-8"),
              ensure_ascii=False, indent=1)
    print("\n-> results/does_the_prior_work_for_brain.json")


if __name__ == "__main__":
    main()
