import json, os, sys, time
import numpy as np, pandas as pd, scanpy as sc, anndata as ad, scipy.sparse as sp
if hasattr(sp, "csr_array") and not hasattr(sp.csr_array, "getnnz"):
    sp.csr_array.getnnz = lambda self, axis=None: self._getnnz(axis=axis)
sp.spmatrix.A = property(lambda self: self.toarray())
if hasattr(sp, "csr_array"):
    sp.csr_array.A = property(lambda self: self.toarray())
from scipy.stats import spearmanr, kendalltau
from sklearn.neighbors import NearestNeighbors
import torch

sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/table5")
from prepare_splits import load_csr_rows
import eval_fm_column_v2 as efm

CACHE_DIR = "/data2/brainwm/bench_final/case_study_cache"
BGI_ROOT = "/data/brainwm/bgi_ood/eval/bgi_H20241213_v3"
HS_ROOT = "/data2/brainwm/hm_heldout_spatial"
ZS_DIR = "/data2/brainwm/bench_final/zs"

def eval_traj(emb, stages_int, root_stage=0, valid_adj=None):
    """Compute unsupervised DPT Spearman rho, Kendall tau, and 15-NN adjacent-stage transition purity."""
    emb = np.asarray(emb, dtype=np.float32)
    norms = np.linalg.norm(emb, axis=-1, keepdims=True)
    emb_n = emb / np.maximum(norms, 1e-8)
    adata = ad.AnnData(X=np.zeros((len(emb_n), 2), dtype=np.float32))
    adata.obsm["X_emb"] = emb_n
    sc.pp.neighbors(adata, use_rep="X_emb", n_neighbors=30, metric="cosine")
    sc.tl.diffmap(adata, n_comps=10)
    r_idx = np.where(stages_int == root_stage)[0]
    r_mean = emb_n[r_idx].mean(axis=0)
    adata.uns["iroot"] = int(r_idx[np.argmax(emb_n[r_idx] @ r_mean)])
    sc.tl.dpt(adata)
    dpt = adata.obs["dpt_pseudotime"].to_numpy()
    fin = np.isfinite(dpt)
    if fin.sum() < 50:
        return 0.0, 0.0, 0.0
    rho = abs(float(spearmanr(dpt[fin], stages_int[fin])[0]))
    tau = abs(float(kendalltau(dpt[fin], stages_int[fin])[0]))
    nn = NearestNeighbors(n_neighbors=16, metric="cosine").fit(emb_n).kneighbors(emb_n, return_distance=False)[:, 1:]
    if valid_adj is None:
        trans = float((np.abs(stages_int[nn] - stages_int[:, None]) <= 1).mean())
    else:
        s_i = stages_int[:, None]
        s_j = stages_int[nn]
        ok = np.zeros_like(s_j, dtype=bool)
        for a, b in valid_adj:
            ok |= ((s_i == a) & (s_j == b)) | ((s_i == b) & (s_j == a))
        for u in np.unique(stages_int):
            ok |= ((s_i == u) & (s_j == u))
        trans = float(ok.mean())
    return rho, tau, trans

# =========================================================================
# TASK A: Adult Cortical Laminar Continuum on Held-Out BGI Test Cohort
# =========================================================================
bgi_c = np.load(f"{CACHE_DIR}/bgi_cache.npz", allow_pickle=True)
bgi_idx = bgi_c["idx"]
lf_all = np.load(f"{BGI_ROOT}/label_fine.npy")[bgi_idx]
lfv = json.load(open(f"{BGI_ROOT}/label_fine_vocab.json"))
lf_cats = lfv["categories"] if isinstance(lfv, dict) and "categories" in lfv else lfv
lf_names = np.array([lf_cats[int(i)] if i >= 0 else "NA" for i in lf_all])
lam_order = ["L2 IT", "L2/3 IT", "L3 IT", "L3/4 IT", "L4 IT", "L4/5 IT", "L6 IT"]
m_it = np.isin(lf_names, lam_order)
bgi_it_rows = bgi_idx[m_it]
lam_stages = np.array([lam_order.index(x) for x in lf_names[m_it]], dtype=np.int32)
print(f"[Task A: BGI Laminar Continuum] n = {len(bgi_it_rows)} test cells across {len(lam_order)} layers")

def load_bgi_emb(path):
    if path.endswith(".npy"):
        arr = np.load(path, mmap_mode="r")
        return np.asarray(arr[bgi_it_rows], dtype=np.float32)
    z = np.load(path)
    return np.asarray(z["mu"][bgi_it_rows], dtype=np.float32)

bgi_models = [
    ("PCA", f"{ZS_DIR}/cpca_bgi.npy"),
    ("Harmony", f"{ZS_DIR}/charmony_bgi.npz"),
    ("scVI", f"{ZS_DIR}/cscvi_bgi.npz"),
    ("UCE (33L)", f"{ZS_DIR}/h_uce_bgi.npz"),
    ("scGPT (Human)", f"{ZS_DIR}/h_scgpt_human_bgi.npz"),
    ("scGPT-spatial", f"{ZS_DIR}/h_scgpt_spatial_bgi.npz"),
    ("BMFM-RNA (BERT-110M)", f"{ZS_DIR}/h_bmfm_bert_bgi.npz"),
    ("scCello", f"{ZS_DIR}/h_sccello_bgi.npz"),
    ("NovaBrain (Ours)", "/data2/brainwm/bench_final/cajal_v4_147k_locked/bgi/h_l2.npz"),
]
res_bgi = {}
for name, path in bgi_models:
    if os.path.exists(path):
        emb = load_bgi_emb(path)
        res_bgi[name] = eval_traj(emb, lam_stages, root_stage=0)
        print(f"  [BGI Laminar] {name:22s}: rho={res_bgi[name][0]:.3f}  tau={res_bgi[name][1]:.3f}  Trans@15={res_bgi[name][2]:.3f}", flush=True)

# =========================================================================
# TASK B: Prenatal Human Cortical Neurogenesis on Strictly Disjoint Test Cells (UMB5900)
# =========================================================================
smp = np.load(f"{HS_ROOT}/sample.npy")
ct_hs = np.load(f"{HS_ROOT}/cell_type.npy")
xy_hs = np.load(f"{HS_ROOT}/spatial.npy")[:, :2]
vb_hs = json.load(open(f"{HS_ROOT}/cell_type_vocab.json"))
vb_tr = json.load(open("/data2/brainwm/hm_1m_ref/cell_type_vocab.json"))
cl2tr = {x["cl_id"]: x["index"] for x in vb_tr["cell_type"]}
hs2tr = np.array([cl2tr.get(x["cl_id"], -1) for x in vb_hs["cell_type"]], dtype=np.int32)

# Strictly exclude ANY row used in hm_eval_spatial_10k_ref validation!
val_rows = set(np.load("/data2/brainwm/hm_eval_spatial_10k_ref/source_row.npy").tolist())
m3_all = np.where((smp == 3) & (ct_hs >= 0) & np.isfinite(xy_hs).all(axis=1))[0]
is_pure_test = np.array([int(r) not in val_rows for r in m3_all], dtype=bool)
print(f"[UMB5900] Total={len(m3_all)}, Pure disjoint test cells={is_pure_test.sum()}")

gt3_tr = hs2tr[ct_hs[m3_all]]
gt3_names = np.array([vb_tr["cell_type"][int(c)]["name"] for c in gt3_tr])

neuro_order = [
    "radial glial cell",
    "neural progenitor cell",
    "glutamatergic neuron",
    "intratelencephalic-projecting glutamatergic cortical neuron",
    "extratelencephalic-projecting glutamatergic cortical neuron",
]
# Ordinal developmental stage: 0=RG, 1=IPC, 2=Newborn Glut, 3=Mature Layer IT/ET
rng = np.random.default_rng(42)
sub_local = []
for nm in neuro_order:
    pool = np.where((gt3_names == nm) & is_pure_test)[0]
    sub_local.append(rng.choice(pool, size=min(len(pool), 800), replace=False))
sub_local = np.concatenate(sub_local)
dev_rows_hs = m3_all[sub_local]
dev_stages = np.array([0 if gt3_names[i]==neuro_order[0] else (1 if gt3_names[i]==neuro_order[1] else (2 if gt3_names[i]==neuro_order[2] else 3)) for i in sub_local], dtype=np.int32)
valid_adj_dev = [(0,1), (1,2), (2,3)]

# Raw counts & log1p for PCA / scVI / scTour / scGPT on these 4,000 pure test cells
X_dev_raw = load_csr_rows(HS_ROOT, dev_rows_hs, log_cp10k=False)
g_sym, g_ens = efm.load_gene_maps()
nz_cols = np.where(np.asarray((X_dev_raw > 0).sum(axis=0)).ravel() > 0)[0]
X_panel_raw = X_dev_raw[:, nz_cols].tocsr().astype(np.float32)
panel_syms = [g_sym[i] for i in nz_cols]
panel_ens = [g_ens[i] for i in nz_cols]

# 1. PCA (50 PCs on log1p CP10K)
ad_pca = ad.AnnData(X=X_panel_raw.copy())
sc.pp.normalize_total(ad_pca, target_sum=1e4)
sc.pp.log1p(ad_pca)
sc.pp.pca(ad_pca, n_comps=50)
emb_dev_pca = ad_pca.obsm["X_pca"]

# 2. Cached embeddings from cortex_spatial
cs_dir = f"{CACHE_DIR}/cortex_spatial"
emb_dev_nb = np.load(f"{cs_dir}/novabrain_hs.npz")["mu"][dev_rows_hs]
emb_dev_bm = np.load(f"{cs_dir}/bmfm_bert_s3.npz")["mu"][sub_local]
emb_dev_sc = np.load(f"{cs_dir}/sccello_s3.npz")["mu"][sub_local]

# 3. scGPT (Human) & scGPT-spatial zero-shot on the 4,000 pure test cells

res_dev = {}
for name, emb in [
    ("PCA", emb_dev_pca),
    ("BMFM-RNA (BERT-110M)", emb_dev_bm),
    ("scCello", emb_dev_sc),
    ("NovaBrain (Ours)", emb_dev_nb),
]:
    res_dev[name] = eval_traj(emb, dev_stages, root_stage=0, valid_adj=valid_adj_dev)
    print(f"  [Prenatal Neurogenesis] {name:22s}: rho={res_dev[name][0]:.3f}  tau={res_dev[name][1]:.3f}  Trans@15={res_dev[name][2]:.3f}", flush=True)

# Save raw panel h5ad for venv_fm (scTour, scVI, scGPT)
ad_save = ad.AnnData(X=X_panel_raw, var=pd.DataFrame({"gene_symbol": panel_syms, "ensembl_id": panel_ens}, index=panel_syms))
ad_save.var_names_make_unique()
ad_save.write_h5ad(f"{cs_dir}/dev_pure_test_4k.h5ad")

# Also save BGI IT 2,246 cells raw counts for scTour!
X_bgi_it_raw = load_csr_rows(BGI_ROOT, bgi_it_rows, log_cp10k=False)
nz_bgi = np.where(np.asarray((X_bgi_it_raw > 0).sum(axis=0)).ravel() > 5)[0]
ad_bgi_it = ad.AnnData(X=X_bgi_it_raw[:, nz_bgi].tocsr().astype(np.float32),
                       var=pd.DataFrame({"gene_symbol": [g_sym[i] for i in nz_bgi]}, index=[g_sym[i] for i in nz_bgi]))
ad_bgi_it.var_names_make_unique()
ad_bgi_it.write_h5ad(f"{cs_dir}/bgi_it_test_2246.h5ad")

json.dump({"bgi": res_bgi, "dev": res_dev, "lam_stages": lam_stages.tolist(), "dev_stages": dev_stages.tolist()},
          open(f"{cs_dir}/traj_bench_part1.json", "w"), indent=2)
print("Saved part 1 + h5ads for scTour/scVI/scGPT/UCE")
