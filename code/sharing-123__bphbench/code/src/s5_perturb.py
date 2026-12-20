"""Step 5: Geneformer in-silico deletion with a rank-matched random-gene null (hypothesis-generating).

For each target gene, in cells whose top-`max_len` tokens contain it, delete that token and measure the
cosine shift of the cell embedding. The null deletes a random OTHER token at a similar rank in the same
cell, which removes the trivial effect that high-ranked tokens always move the embedding more.
Usage: python -m src.s5_perturb [max_len=512] [cells_per_gene=300]
"""
import sys

import anndata as ad
import numpy as np
import pandas as pd
import pickle
from scipy.stats import wilcoxon
from statsmodels.stats.multitest import multipletests

from .common import H5AD, OUT, PERTURB_GENES
from .gf import GF

rng = np.random.default_rng(0)


def main(max_len: int = 512, n_cells: int = 300) -> None:
    a = ad.read_h5ad(H5AD / "combined.h5ad", backed="r")
    tk = pickle.load(open(OUT / f"gf_tokens_L{max_len}.pkl", "rb"))
    emb = np.load(OUT / f"gf_emb_L{max_len}.npy")
    obs = a.obs.iloc[: len(tk["seqs"])]
    g = GF(max_len=max_len)
    col_of = {v: i for i, v in enumerate(tk["var_names"])}
    # BPH tissue cells only (exclude leukocyte-sorted fractions); keep labelled lineages
    ok = ((obs.fraction != "leukocytes") & (obs.lineage != "ambiguous")).values
    rows = []
    for gene in PERTURB_GENES:
        if gene not in col_of:
            continue
        c = col_of[gene]
        cand = [i for i in np.flatnonzero(ok) if c in set(tk["cols"][i][: max_len].tolist())]
        if len(cand) < 50:
            rows.append(dict(gene=gene, n_cells=len(cand)))
            continue
        cand = rng.choice(cand, size=min(n_cells, len(cand)), replace=False)
        seqs = [tk["seqs"][i] for i in cand]
        pos = np.array([int(np.flatnonzero(tk["cols"][i] == c)[0]) for i in cand])
        npos = []
        for s, p in zip(seqs, pos):
            lo, hi = max(0, p - max(5, p // 10)), min(len(s) - 1, p + max(5, p // 10))
            pool = [q for q in range(lo, hi + 1) if q != p] or [q for q in range(len(s)) if q != p]
            npos.append(rng.choice(pool))
        sh = g.delete_shift(seqs, emb[cand], pos)
        nl = g.delete_shift(seqs, emb[cand], np.array(npos))
        d = sh - nl
        p = wilcoxon(d).pvalue if np.any(d != 0) else 1.0
        per_lin = pd.Series(d).groupby(obs.lineage.values[cand]).mean().round(5).to_dict()
        rows.append(dict(gene=gene, n_cells=len(cand), median_rank=float(np.median(pos)), shift=float(sh.mean()),
                         null_shift=float(nl.mean()), excess_shift=float(d.mean()), frac_above_null=float((d > 0).mean()),
                         p_wilcoxon=float(p), by_lineage=str(per_lin)))
        print(gene, rows[-1], flush=True)
    df = pd.DataFrame(rows)
    ok_p = df.p_wilcoxon.notna()
    df.loc[ok_p, "fdr_bh"] = multipletests(df.loc[ok_p, "p_wilcoxon"], method="fdr_bh")[1]
    df.to_csv(OUT / "perturbation_deletion.csv", index=False)
    print(df.drop(columns=["by_lineage"], errors="ignore").round(4).to_string())


if __name__ == "__main__":
    main(int(sys.argv[1]) if len(sys.argv) > 1 else 512, int(sys.argv[2]) if len(sys.argv) > 2 else 300)
