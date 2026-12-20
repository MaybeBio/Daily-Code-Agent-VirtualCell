"""Gene-level link between the NV-Rep knockout screen and survival after optic nerve crush in the Tran et al. 2019 atlas.
For every gene, Spearman rho between its mean control expression per type and the type's 2-week survival (45 types, and the
39 types outside the NV-Rep atlas). Compared with the NV-Rep screen shift across genes. Writes tran_gene_rho.csv."""
import os, numpy as np, pandas as pd, anndata as ad, scipy.sparse as sp
from scipy.stats import spearmanr, rankdata, mannwhitneyu
import sys as _sys, os as _os; _sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__))); from candidates import CFG, FOCUS   # gene names, see candidates.py
HERE = os.path.dirname(os.path.abspath(__file__)); D = os.path.join(os.environ.get("NVREP_TF", os.path.join(os.path.abspath(os.path.join(os.path.dirname(os.path.abspath(__file__)), "..")), "04_tf_analysis")), "data/processed")
TRAIN = ["22_M5", "28_FmidiOFF", "33_M1", "35_Novel", "36_Novel", "43_AlphaONS"]
a = ad.read_h5ad(os.path.join(D, "control_all_types_counts.h5ad"))
X = sp.csr_matrix(a.X); X = sp.diags(1e4 / np.asarray(X.sum(1)).ravel()) @ X; X.data = np.log1p(X.data)
S = pd.read_csv(os.path.join(D, "type_survival_estimate.csv")).set_index("type")
typ = a.obs["type"].astype(str).values
types = [t for t in S.index if t in set(typ) and t not in ("Unassigned", "46")]
M = np.vstack([np.asarray(X[typ == t].mean(0)).ravel() for t in types])        # types x genes
up = np.array([g.upper() for g in a.var_names])
scr = pd.read_csv(os.path.join(HERE, "screen_all.csv")).drop_duplicates("gene").set_index("gene")
keep = np.where(np.isin(up, scr.index) & (M.max(0) > 0))[0]
_, first = np.unique(up[keep], return_index=True); keep = keep[first]
surv = S.loc[types, "rel_2w"].values; held = np.array([t not in TRAIN for t in types])
def rho_all(Mx, s):
    R = np.apply_along_axis(rankdata, 0, Mx); rs = rankdata(s)
    R = (R - R.mean(0)) / (R.std(0) + 1e-12); rs = (rs - rs.mean()) / rs.std()
    return (R * rs[:, None]).mean(0)
G = pd.DataFrame(dict(gene=up[keep], rho_all=rho_all(M[:, keep], surv), rho_held=rho_all(M[held][:, keep], surv[held])))
G = G.merge(scr[["shift", "dec", "lfc_target_vs_res"]].reset_index(), on="gene")
G.to_csv(os.path.join(HERE, "tran_gene_rho.csv"), index=False)
print(len(G), "genes")
for col in ["rho_all", "rho_held"]:
    print(col, "spearman(shift, rho):", spearmanr(G["shift"], G[col]))
    top = G["shift"].rank(ascending=False) <= 100
    print("  top100 shift genes median rho", G.loc[top, col].median().round(3), "rest", G.loc[~top, col].median().round(3),
          mannwhitneyu(G.loc[top, col], G.loc[~top, col], alternative="less").pvalue)
    c = G[G.gene == FOCUS].iloc[0]
    print(f"  {FOCUS} rho", round(c[col], 3), "pct (more negative)", round((G[col] <= c[col]).mean(), 4),
          "within decile", round((G[G.dec == c.dec][col] <= c[col]).mean(), 4))
