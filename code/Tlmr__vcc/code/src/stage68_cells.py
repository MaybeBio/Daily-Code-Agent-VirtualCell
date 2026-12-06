"""Stage 68.1 per-cell test — does the target's own level track the response, cell by cell?

A real knockdown makes the response follow the transcript: within one
perturbation, cells that kept more of the target respond less (negative
coupling between target level and response score). A readout artifact lowers
the counted target without touching the gene, so it should show as weaker
coupling, and only for guides whose RNA is antisense to the mRNA.

K562 essential (10x 3', library 1+2). Cells of each perturbation are split by
parity; the response direction comes from half A (target gene excluded), half B
is scored on it, so the score is not fitted to the cells it ranks.

    python -m src.stage68_cells

Writes reports/stage68_cells.csv (one row per perturbation) and prints the
class comparison.
"""
import h5py
import scipy.sparse as sp
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
import statsmodels.formula.api as smf

F = "data/raw/replogle2022/K562_essential_raw_singlecell_01.h5ad"
CHUNK = 20000
MIN_CTRL_UMI = 1.0           # target must be readable in control cells


def cat(h, name):
    o = h["obs"]
    return np.array([x.decode() for x in o["__categories"][name][:]])[o[name][:]]


def main():
    h = h5py.File(F, "r")
    X = h["X"]
    n, G = X.shape
    gt = cat(h, "gene_transcript")
    gene = cat(h, "gene")
    umi = h["obs"]["UMI_count"][:].astype(np.float64)
    gname = np.array([x.decode() for x in h["var"]["__categories"]["gene_name"][:]])[h["var"]["gene_name"][:]] \
        if "gene_name" in h["var"]["__categories"] else np.array([x.decode() for x in h["var"]["gene_name"][:]])
    gpos = {g: i for i, g in enumerate(gname)}
    ctrl = gene == "non-targeting"
    keys, code = np.unique(gt, return_inverse=True)
    half = np.zeros(n, int)
    for k in range(len(keys)):                       # alternate within each perturbation
        idx = np.flatnonzero(code == k)
        half[idx[1::2]] = 1

    # pass 1: control moments and half-A sums of log CP10k
    s1, s2, nc = np.zeros(G), np.zeros(G), 0
    sumA = np.zeros((len(keys), G), np.float32)
    nA = np.bincount(code[half == 0], minlength=len(keys))
    for a in range(0, n, CHUNK):
        x = np.log1p(X[a:a + CHUNK] / umi[a:a + CHUNK, None] * 1e4)
        c = ctrl[a:a + CHUNK]
        s1 += x[c].sum(0); s2 += (x[c] ** 2).sum(0); nc += c.sum()
        m = half[a:a + CHUNK] == 0
        ind = sp.csr_matrix((np.ones(m.sum()), (code[a:a + CHUNK][m], np.arange(m.sum()))),
                            shape=(len(keys), m.sum()))
        sumA += ind @ x[m]
    mu = s1 / nc
    sd = np.sqrt(np.maximum(s2 / nc - mu ** 2, 1e-6))
    dirA = (sumA / np.maximum(nA, 1)[:, None] - mu) / sd
    ctrl_umi_mean = None

    # pass 2: score half-B cells; record raw target UMI per cell
    short = np.array(["_".join(k.split("_")[1:3]) for k in keys])   # "2_AAAS_P1P2_ENSG.." -> AAAS_P1P2
    tpos = np.array([gpos.get(k.split("_")[0], -1) for k in short])
    for k, j in enumerate(tpos):
        if j >= 0:
            dirA[k, j] = 0.0
    nrm = np.linalg.norm(dirA, axis=1) + 1e-9
    rec = []
    tsum = np.zeros(G);
    for a in range(0, n, CHUNK):
        raw = X[a:a + CHUNK]
        tsum += raw[ctrl[a:a + CHUNK]].sum(0)
        x = (np.log1p(raw / umi[a:a + CHUNK, None] * 1e4) - mu) / sd
        cc = code[a:a + CHUNK]
        m = (half[a:a + CHUNK] == 1) & ~ctrl[a:a + CHUNK] & (tpos[cc] >= 0)
        for i in np.flatnonzero(m):
            k = cc[i]
            rec.append((k, float(x[i] @ dirA[k] / nrm[k]),
                        float(raw[i, tpos[k]] / umi[a + i] * 1e4)))
    ctrl_umi_mean = tsum / nc
    R = pd.DataFrame(rec, columns=["k", "score", "tgt"])

    rows = []
    for k, d in R.groupby("k"):
        j = tpos[k]
        if len(d) < 20 or ctrl_umi_mean[j] < MIN_CTRL_UMI:
            continue
        rho = spearmanr(d.tgt, d.score).correlation
        rows.append(dict(key=short[k], n=len(d), ctrl_umi=ctrl_umi_mean[j],
                         resp=d.score.mean(), rho=rho,
                         frac_kept=(d.tgt >= np.exp(mu[j]) - 1).mean()))
    P = pd.DataFrame(rows)
    t = pd.read_csv("data/proc/stage68_targets.tsv", sep="\t")
    t["key"] = t.gene + "_" + t.transcript
    P = P.merge(t[["key", "n_anti", "n_sense"]], on="key", how="inner")
    P.to_csv("reports/stage68_cells.csv", index=False)

    P["lc"] = np.log10(P.ctrl_umi); P["lr"] = np.log10(P.resp.clip(0.05))
    S = P[P.resp > 0.5]                          # perturbations with a response to couple to
    print(f"perturbations scored {len(P)}, with response {len(S)}")
    print("median coupling rho (negative = response follows knockdown):",
          S.groupby("n_anti").rho.median().round(3).to_dict(),
          S.n_anti.value_counts().to_dict())
    r = smf.ols("rho ~ lc + lr + np.log10(n) + n_anti + n_sense", S.dropna()).fit()
    print(r.summary().tables[1])
    print("antisense - sense:", r.t_test("n_anti - n_sense = 0").summary_frame().round(4).to_string())


if __name__ == "__main__":
    main()
