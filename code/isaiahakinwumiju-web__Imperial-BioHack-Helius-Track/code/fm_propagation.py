"""
Experiment v6.4: propagate genetic evidence through the foundation model's gene representation.

Input: out/v6/gene_emb_gf.npz (modal_gene_emb.py): Geneformer contextual gene embeddings averaged over
CD_inflamed and Healthy focus cells, plus the static token embeddings.
Seeds: genes with top-tier human-genetic evidence (genetics >= 0.75). No list of drug targets is used.
Score: for every gene, mean cosine similarity to its K most similar seeds (a seed never counts itself).
Writes out/v6/fm_prox.csv and prints leave-one-out checks.
"""
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

import target_pipeline_v6 as p
import target_pipeline_v6_3 as q

K = 5
MIN_CELLS = 25
SEED_GEN = 0.75


def embeddings(kind):
    z = np.load(p.OUT / "gene_emb_gf.npz", allow_pickle=True)
    sym = z["symbols"].astype(str)
    if kind == "static":
        E, keep = z["static"], np.ones(len(sym), bool)
    elif kind == "inflamed":
        E, keep = z["ctx_CD_inflamed"], z["n_CD_inflamed"] >= MIN_CELLS
    elif kind == "healthy":
        E, keep = z["ctx_Healthy"], z["n_Healthy"] >= MIN_CELLS
    elif kind == "shift":  # how the gene's context changes from healthy to inflamed cells
        keep = (z["n_CD_inflamed"] >= MIN_CELLS) & (z["n_Healthy"] >= MIN_CELLS)
        E = z["ctx_CD_inflamed"] - z["ctx_Healthy"]
    E = E[keep].astype(np.float64)
    E = E - E.mean(0)
    E = E / (np.linalg.norm(E, axis=1, keepdims=True) + 1e-9)
    return pd.DataFrame(E, index=sym[keep])


def prox(E, seeds, k=K):
    seeds = [s for s in seeds if s in E.index]
    S = E.loc[seeds].values
    sim = E.values @ S.T
    pos = {g: i for i, g in enumerate(seeds)}
    for g, j in pos.items():  # leave-one-out for the seeds themselves
        sim[E.index.get_loc(g), j] = -np.inf
    top = -np.sort(-sim, axis=1)[:, :k]
    return pd.Series(top.mean(1), index=E.index)


def main():
    t = pd.read_csv(p.v3.OT_TSV, sep="\t", na_values=["No data"], low_memory=False).groupby("symbol").max(numeric_only=True)
    c = p.final_table()
    gen_all = p.load_genetics(pd.Index(t.index))["genetics"]
    seeds_all = set(gen_all.index[gen_all >= SEED_GEN])
    R = q.reference_sets()
    U = set().union(*[v for k, v in R.items() if k.startswith("OT")])
    clin = R["clinical ph2+"]
    out = {}
    for kind in ("static", "inflamed", "healthy", "shift"):
        E = embeddings(kind)
        s = prox(E, sorted(seeds_all & set(E.index)))
        out[kind] = s
        g = s.index
        is_seed = np.array([x in seeds_all for x in g])
        res = [f"{kind:9s} genes {len(g):5d} seeds {int(is_seed.sum()):3d}",
               f"LOO AUC seed-vs-rest {roc_auc_score(is_seed, s.values):.3f}"]
        cand = c.index[c.passes_gate & (c.genetics < SEED_GEN) & c.index.isin(g)]
        y = np.array([x in U for x in cand])
        yc = np.array([x in clin for x in cand])
        res.append(f"non-anchor candidates {len(cand)}: AUC rubric {roc_auc_score(y, s[cand].values):.3f} (n={int(y.sum())}), "
                   f"AUC clinical ph2+ {roc_auc_score(yc, s[cand].values):.3f} (n={int(yc.sum())})")
        # the same check with genetics regressed out is not needed: these candidates all have genetics < seed level
        print(" | ".join(res))
    df = pd.DataFrame(out)
    df.to_csv(p.OUT / "fm_prox.csv")
    for g in ("JAK1", "IL23A", "STAT3", "ATG16L1", "ITGB7", "IL1B", "OSMR", "TNF", "MMP9", "PTGS2", "IL6", "TREM1", "PDE4B", "ACTB", "GAPDH", "COL1A1"):
        if g in df.index:
            print(f"  {g:8s}", " ".join(f"{k} pct {df[k].rank(pct=True)[g]:.2f}" for k in df if pd.notna(df.at[g, k])))


if __name__ == "__main__":
    main()
