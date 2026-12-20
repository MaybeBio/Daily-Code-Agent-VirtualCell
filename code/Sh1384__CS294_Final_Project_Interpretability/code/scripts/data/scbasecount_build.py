"""scBaseCount -- step 2 (CPU job): per-experiment QC + subsample, Ensembl -> symbol, concatenate.

Input : data/raw/scbasecount/manifest.csv, data/raw/scbasecount/h5ad/<SRX>.h5ad (untrusted downloads; read with
        anndata only), data/raw/gencode/gencode.v44.basic.annotation.gtf.gz, models/scgpt_human/vocab.json
Output: data/processed/scbasecount_human.h5ad  (raw integer counts, CSR int32, var_names = gene symbols)
        data/raw/scbasecount/build_summary.json, data/raw/scbasecount/per_experiment.csv

QC per cell: >= 500 UMIs, >= 200 genes, < 20 % mitochondrial counts; then at most --cap cells per experiment
(uniform random, seed 0). Experiments with < --min_keep cells after QC are dropped.

Gene names: scBaseCount matrices are indexed by Ensembl gene ID (10x GRCh38-2020-A / GENCODE v32 gene set, 36,601
genes) and ship a `gene_symbols` column. For every ID we consider (a) the symbol shipped with the matrix and
(b) the GENCODE v44 gene_name of the same Ensembl ID, and use whichever is in the scGPT vocabulary (shipped symbol
first); if neither is, the shipped symbol is kept. IDs that resolve to the same symbol are summed.
"""
import argparse
import gzip
import json
import os
import re

import anndata as ad
import numpy as np
import pandas as pd
import scipy.sparse as sp

p = argparse.ArgumentParser()
p.add_argument("--raw", default="data/raw/scbasecount")
p.add_argument("--out", default="data/processed/scbasecount_human.h5ad")
p.add_argument("--cap", type=int, default=2000)
p.add_argument("--min_umi", type=int, default=500)
p.add_argument("--min_genes", type=int, default=200)
p.add_argument("--max_mito", type=float, default=20.0)
p.add_argument("--min_keep", type=int, default=200)
p.add_argument("--min_cells_gene", type=int, default=10)
p.add_argument("--suffix", default="", help="e.g. _1M: reads manifest_1M.csv + h5ad_1M/, writes build_summary_1M.json ...")
p.add_argument("--delete_raw", action="store_true", help="delete each raw h5ad once it has been subsampled")
a = p.parse_args()

man = pd.read_csv(f"{a.raw}/manifest{a.suffix}.csv")
rng = np.random.default_rng(0)
ref_ids, ref_sym = None, None
mats, obs, rows = [], [], []
for r in man.itertuples():
    f = f"{a.raw}/h5ad{a.suffix}/{r.srx_accession}.h5ad"
    if not os.path.exists(f):
        rows.append(dict(srx=r.srx_accession, tissue=r.tissue, status="missing"))
        continue
    try:
        x = ad.read_h5ad(f)
    except Exception as e:  # truncated / corrupt download
        rows.append(dict(srx=r.srx_accession, tissue=r.tissue, status=f"unreadable: {type(e).__name__}"))
        continue
    ids = np.array([str(v).split(".")[0] for v in x.var_names])
    if ref_ids is None:
        ref_ids, ref_sym = ids, x.var["gene_symbols"].astype(str).values
        mito = np.array([s.startswith("MT-") for s in ref_sym])
    if len(ids) != len(ref_ids) or not (ids == ref_ids).all():
        rows.append(dict(srx=r.srx_accession, tissue=r.tissue, status="gene set differs from reference"))
        continue
    X = sp.csr_matrix(x.X)
    if X.nnz and np.abs(X.data - np.round(X.data)).max() > 1e-6:
        rows.append(dict(srx=r.srx_accession, tissue=r.tissue, status="non-integer counts"))
        continue
    umi = np.asarray(X.sum(1)).ravel()
    ng = np.asarray((X > 0).sum(1)).ravel()
    pm = 100 * np.asarray(X[:, mito].sum(1)).ravel() / np.maximum(umi, 1)
    ok = np.where((umi >= a.min_umi) & (ng >= a.min_genes) & (pm < a.max_mito))[0]
    n_qc = len(ok)
    if n_qc < a.min_keep:
        rows.append(dict(srx=r.srx_accession, tissue=r.tissue, status="too few cells after QC", n_raw=x.n_obs, n_qc=n_qc))
        continue
    if n_qc > a.cap:
        ok = np.sort(rng.choice(ok, a.cap, replace=False))
    mats.append(X[ok].astype(np.int32))
    o = pd.DataFrame(index=[f"{r.srx_accession}_{b}" for b in x.obs_names[ok]])
    o["srx"] = r.srx_accession
    o["tissue"] = r.tissue
    for c in ("disease", "perturbation", "cell_line", "tech_10x", "cell_prep"):
        o[c] = str(getattr(r, c))
    o["n_counts"], o["n_genes"], o["pct_mito"] = umi[ok], ng[ok], pm[ok]
    obs.append(o)
    rows.append(dict(srx=r.srx_accession, tissue=r.tissue, status="ok", n_raw=x.n_obs, n_qc=n_qc, n_kept=len(ok),
                     median_umi=float(np.median(umi[ok])), median_genes=float(np.median(ng[ok]))))
    print(rows[-1], flush=True)
    del x, X
    if a.delete_raw:
        os.remove(f)

per = pd.DataFrame(rows)
per.to_csv(f"{a.raw}/per_experiment{a.suffix}.csv", index=False)
X = sp.vstack(mats, format="csr")
del mats
obs = pd.concat(obs)
print("concatenated", X.shape, flush=True)

# ---- Ensembl ID -> symbol
g44 = {}
with gzip.open("data/raw/gencode/gencode.v44.basic.annotation.gtf.gz", "rt") as fh:
    for line in fh:
        if line.startswith("#"):
            continue
        f = line.split("\t", 9)
        if f[2] != "gene":
            continue
        gid = re.search(r'gene_id "([^".]+)', f[8]).group(1)
        g44[gid] = re.search(r'gene_name "([^"]+)"', f[8]).group(1)
vocab = set(json.load(open("models/scgpt_human/vocab.json")))
sym, how = [], []
for i, s in zip(ref_ids, ref_sym):
    s44 = g44.get(i)
    if s in vocab:
        sym.append(s), how.append("shipped_in_vocab")
    elif s44 is not None and s44 in vocab:
        sym.append(s44), how.append("gencode44_in_vocab")
    else:
        sym.append(s if s and s != "nan" else (s44 or i)), how.append("not_in_vocab")
sym, how = np.array(sym), np.array(how)
n_ids = len(ref_ids)
has44 = np.array([i in g44 for i in ref_ids])
has_ship = np.array([bool(s) and s != "nan" and not s.startswith("ENSG") for s in ref_sym])
# collapse duplicate symbols (sum)
u, inv = np.unique(sym, return_inverse=True)
C = sp.csr_matrix((np.ones(n_ids, np.int32), (np.arange(n_ids), inv)), shape=(n_ids, len(u)))
Xs = (X @ C).tocsr().astype(np.int32)
del X
det = np.asarray((Xs > 0).sum(0)).ravel()
keep = det >= a.min_cells_gene
in_vocab = np.array([s in vocab for s in u])
tot = Xs.sum()
summary = dict(
    release="scBaseCount 2025-02-25, GeneFull_Ex50pAS, Homo_sapiens",
    n_experiments_selected=int(len(man)), n_experiments_used=int((per["status"] == "ok").sum()),
    status_counts=per["status"].value_counts().to_dict(),
    n_cells=int(Xs.shape[0]), n_tissues=int(obs["tissue"].nunique()),
    cells_by_tissue=obs["tissue"].value_counts().to_dict(),
    experiments_by_tissue=obs.groupby("tissue")["srx"].nunique().to_dict(),
    n_ensembl_ids=int(n_ids),
    frac_ids_with_shipped_symbol=float(has_ship.mean()),
    frac_ids_in_gencode_v44=float(has44.mean()),
    frac_ids_with_any_symbol=float((has_ship | has44).mean()),
    n_ids_shipped_symbol_in_vocab=int((how == "shipped_in_vocab").sum()),
    n_ids_rescued_by_gencode44=int((how == "gencode44_in_vocab").sum()),
    n_unique_symbols=int(len(u)), n_symbols_in_scgpt_vocab=int(in_vocab.sum()),
    frac_scgpt_vocab_covered=float(in_vocab.sum() / len(vocab)),
    n_genes_kept=int(keep.sum()), n_genes_kept_in_vocab=int((keep & in_vocab).sum()),
    frac_umis_in_vocab_genes=float(np.asarray(Xs.sum(0)).ravel()[in_vocab].sum() / tot),
    median_umi=float(obs["n_counts"].median()), median_genes=float(obs["n_genes"].median()),
)
var = pd.DataFrame(index=u[keep])
var["in_scgpt_vocab"] = in_vocab[keep]
first = pd.Series(ref_ids).groupby(inv).first().values  # one representative Ensembl ID per symbol
var["ensembl_id"] = first[keep]
var["mt"] = [s.startswith("MT-") for s in var.index]
obs["condition"] = "atlas"
obs["condition_detail"] = obs["tissue"]
obs["cell_type"] = "unknown"  # scBaseCount has no cell-type annotation
obs["donor"] = obs["srx"]
obs["split"] = "train"
for c in obs.columns:
    if obs[c].dtype == object:
        obs[c] = obs[c].astype("category")
Xk = Xs[:, keep].tocsr()
del Xs
out = ad.AnnData(X=Xk, obs=obs, var=var)
out.uns["source"] = ("scBaseCount (Arc Institute Virtual Cell Atlas) release 2025-02-25, GeneFull_Ex50pAS, Homo sapiens; "
                     "https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/")
out.write_h5ad(a.out, compression="gzip")
json.dump(summary, open(f"{a.raw}/build_summary{a.suffix}.json", "w"), indent=1)
print(json.dumps({k: v for k, v in summary.items() if not isinstance(v, dict)}, indent=1))
print(out)
print("DONE", a.out, flush=True)
