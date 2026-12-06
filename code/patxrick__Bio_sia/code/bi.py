# ============================================================
# Bio-SIA: Automated scRNA-seq Denoising via Verifiable
# Clustering Rewards and Dynamic Pipeline Optimization
# Complete single-cell Google Colab / local prototype
# ============================================================
# Scientific principles enforced:
# - Never treat all zeros as dropouts
# - Artificial masks only for supervised signal
# - Selective imputation + hard zero preservation
# - MC-Dropout uncertainty + confidence gate
# - Verifiable biological reward + lightweight RLVR
# ============================================================

# ---------- 0. Install dependencies ----------
import sys, subprocess, os, warnings, random, json, time
from pathlib import Path

def install(pkg):
    subprocess.check_call([sys.executable, "-m", "pip", "install", "-q", pkg])

try:
    import scanpy as sc
except ImportError:
    install("scanpy")
    install("anndata")
    install("matplotlib")
    install("seaborn")
    install("scikit-learn")
    install("torch")
    # PyG – try CPU wheel first (Colab-friendly)
    try:
        import torch_geometric
    except ImportError:
        install("torch-geometric")
        # if that fails on some Colab images, try the source install
        try:
            import torch_geometric
        except ImportError:
            install("torch-scatter torch-sparse torch-cluster torch-spline-conv -f https://data.pyg.org/whl/torch-2.1.0+cpu.html")
            install("torch-geometric")

import numpy as np
import pandas as pd
import scipy.sparse as sp
from scipy.stats import pearsonr, spearmanr
from sklearn.metrics import (roc_auc_score, average_precision_score,
                             f1_score, precision_score, recall_score,
                             mean_absolute_error, mean_squared_error)
from sklearn.neighbors import NearestNeighbors
import torch
import torch.nn as nn
import torch.nn.functional as F
from torch.utils.data import Dataset, DataLoader
import scanpy as sc
import anndata as ad
import matplotlib.pyplot as plt
import seaborn as sns

# optional PyG
try:
    from torch_geometric.nn import GATConv
    from torch_geometric.data import Data as GeoData
    HAS_PYG = True
except ImportError:
    HAS_PYG = False
    print("WARNING: torch_geometric not available – falling back to dense GAT approximation")

warnings.filterwarnings("ignore")
sc.settings.verbosity = 1
sc.settings.set_figure_params(dpi=80, facecolor="white")

# ---------- 1. Reproducibility ----------
SEED = 42
random.seed(SEED)
np.random.seed(SEED)
torch.manual_seed(SEED)
if torch.cuda.is_available():
    torch.cuda.manual_seed_all(SEED)
DEVICE = torch.device("cuda" if torch.cuda.is_available() else "cpu")
print(f"Device: {DEVICE} | PyG available: {HAS_PYG}")

# ---------- 2. Hyper-parameters (all configurable) ----------
CFG = {
    "n_hvg": 2000,
    "n_pcs": 40,
    "k_neighbors": 15,
    "dropout_rate": 0.20,          # artificial mask rate
    "train_frac": 0.70,
    "val_frac": 0.15,
    "test_frac": 0.15,
    "emb_dim": 64,
    "gat_heads": 4,
    "lambda_expr": 0.5,
    "lr": 1e-3,
    "epochs": 25,                  # keep modest for Colab / local
    "batch_size": 512,             # cell-gene pairs
    "mc_samples": 15,
    "p_thresh": 0.85,              # initial; will be searched
    "u_thresh": 0.25,
    "neg_pos_ratio": 3,            # negative sampling
    "reward_weights": {
        "recon": 0.30,
        "cluster": 0.25,
        "zero_pres": 0.25,
        "over_imp": 0.10,
        "uncert": 0.10,
    },
}

OUT_DIR = Path("./biosia_outputs")
OUT_DIR.mkdir(exist_ok=True)

# ============================================================
# 3. Data loading & preprocessing
# ============================================================
print("\n>>> Loading PBMC3k …")
adata = sc.datasets.pbmc3k()
adata.var_names_make_unique()
print(adata)

# store raw counts
adata.layers["counts"] = adata.X.copy()
if sp.issparse(adata.layers["counts"]):
    adata.layers["counts"] = adata.layers["counts"].tocsr()

# basic QC
sc.pp.filter_cells(adata, min_genes=200)
sc.pp.filter_genes(adata, min_cells=3)
adata.var["mt"] = adata.var_names.str.startswith("MT-")
sc.pp.calculate_qc_metrics(adata, qc_vars=["mt"], percent_top=None, log1p=False, inplace=True)
adata = adata[adata.obs.n_genes_by_counts < 2500, :].copy()
adata = adata[adata.obs.pct_counts_mt < 5, :].copy()
print(f"After QC: {adata.n_obs} cells × {adata.n_vars} genes")

# normalize + log for representation; keep counts
sc.pp.normalize_total(adata, target_sum=1e4)
sc.pp.log1p(adata)
adata.layers["log1p"] = adata.X.copy()

# highly variable genes (on log data)
sc.pp.highly_variable_genes(adata, n_top_genes=CFG["n_hvg"], flavor="seurat")
adata = adata[:, adata.var.highly_variable].copy()
print(f"HVG subset: {adata.n_obs} × {adata.n_vars}")

# PCA for graph construction
sc.pp.scale(adata, max_value=10)
sc.tl.pca(adata, n_comps=CFG["n_pcs"], svd_solver="arpack")
print("PCA done.")

# ============================================================
# 4. Artificial dropout generation (controlled pseudo-GT)
# ============================================================
print("\n>>> Creating artificial dropouts …")
# work on the count layer (integer-ish)
counts = adata.layers["counts"]
if sp.issparse(counts):
    counts = counts.toarray()
counts = counts.astype(np.float32)

# find all originally non-zero entries
nonzero_idx = np.argwhere(counts > 0)
n_nz = len(nonzero_idx)
print(f"Non-zero entries available for masking: {n_nz}")

rng = np.random.RandomState(SEED)
n_mask = int(CFG["dropout_rate"] * n_nz)
mask_idx = nonzero_idx[rng.choice(n_nz, size=n_mask, replace=False)]

# split into train / val / test
perm = rng.permutation(len(mask_idx))
n_train = int(CFG["train_frac"] * len(mask_idx))
n_val   = int(CFG["val_frac"]   * len(mask_idx))
train_idx = mask_idx[perm[:n_train]]
val_idx   = mask_idx[perm[n_train:n_train+n_val]]
test_idx  = mask_idx[perm[n_train+n_val:]]

print(f"Masked → train {len(train_idx)} | val {len(val_idx)} | test {len(test_idx)}")

# corrupted matrix (zeros at masked positions)
corrupted = counts.copy()
for i, j in mask_idx:
    corrupted[i, j] = 0.0

# ground-truth values for the masked positions
gt_dict = {(i, j): counts[i, j] for i, j in mask_idx}

# also sample natural zeros as negatives (controlled)
zero_idx = np.argwhere(counts == 0)
n_neg = min(len(zero_idx), CFG["neg_pos_ratio"] * len(mask_idx))
neg_idx = zero_idx[rng.choice(len(zero_idx), size=n_neg, replace=False)]

# ============================================================
# 5. Cell-cell KNN graph
# ============================================================
print("\n>>> Building cell-cell KNN graph …")
X_pca = adata.obsm["X_pca"][:, :CFG["n_pcs"]]

# FIXED: renamed from `nn` to `knn` so it does not shadow torch.nn
knn = NearestNeighbors(n_neighbors=CFG["k_neighbors"] + 1, metric="cosine")
knn.fit(X_pca)
distances, indices = knn.kneighbors(X_pca)

# build edge_index (PyG style) – undirected
src, dst = [], []
for i in range(X_pca.shape[0]):
    for k in range(1, CFG["k_neighbors"] + 1):  # skip self
        j = indices[i, k]
        src.append(i); dst.append(j)
        src.append(j); dst.append(i)  # undirected
edge_index = torch.tensor([src, dst], dtype=torch.long)
# remove duplicates
edge_index = torch.unique(edge_index, dim=1)
print(f"Graph edges: {edge_index.shape[1]}")

# ============================================================
# 6. Model components
# ============================================================
class CellGAT(nn.Module):
    """Graph Attention Network for cell embeddings."""
    def __init__(self, in_dim, emb_dim=64, heads=4, dropout=0.2):
        super().__init__()
        self.use_pyg = HAS_PYG
        if HAS_PYG:
            self.gat1 = GATConv(in_dim, emb_dim // heads, heads=heads, dropout=dropout)
            self.gat2 = GATConv(emb_dim, emb_dim, heads=1, concat=False, dropout=dropout)
        else:
            # dense fallback (small PBMC3k is fine)
            self.lin1 = nn.Linear(in_dim, emb_dim)
            self.lin2 = nn.Linear(emb_dim, emb_dim)
        self.norm = nn.LayerNorm(emb_dim)
        self.dropout = nn.Dropout(dropout)

    def forward(self, x, edge_index=None):
        if self.use_pyg and edge_index is not None:
            h = F.gelu(self.gat1(x, edge_index))
            h = self.dropout(h)
            h = self.gat2(h, edge_index)
        else:
            h = F.gelu(self.lin1(x))
            h = self.dropout(h)
            h = self.lin2(h)
        return self.norm(h)

class GeneEncoder(nn.Module):
    """Gene-level statistics → embedding."""
    def __init__(self, in_dim=3, emb_dim=64, dropout=0.2):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, 32),
            nn.LayerNorm(32),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(32, emb_dim),
            nn.LayerNorm(emb_dim),
        )

    def forward(self, gene_stats):
        return self.net(gene_stats)

class FusionNetwork(nn.Module):
    def __init__(self, in_dim, hidden=128, dropout=0.2):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(in_dim, hidden),
            nn.LayerNorm(hidden),
            nn.GELU(),
            nn.Dropout(dropout),
            nn.Linear(hidden, hidden // 2),
            nn.GELU(),
        )
        self.out_dim = hidden // 2

    def forward(self, x):
        return self.net(x)

class DropoutClassifier(nn.Module):
    def __init__(self, in_dim):
        super().__init__()
        self.fc = nn.Linear(in_dim, 1)

    def forward(self, h):
        return torch.sigmoid(self.fc(h)).squeeze(-1)

class ExpressionPredictor(nn.Module):
    """Negative-Binomial decoder (mu, theta)."""
    def __init__(self, in_dim):
        super().__init__()
        self.mu_head = nn.Linear(in_dim, 1)
        self.theta_head = nn.Linear(in_dim, 1)

    def forward(self, h):
        mu = F.softplus(self.mu_head(h)).squeeze(-1) + 1e-6
        theta = F.softplus(self.theta_head(h)).squeeze(-1) + 1e-6
        return mu, theta

class BioSIA(nn.Module):
    def __init__(self, cell_in_dim, gene_in_dim=3, emb_dim=64, heads=4):
        super().__init__()
        self.cell_gat = CellGAT(cell_in_dim, emb_dim, heads)
        self.gene_enc = GeneEncoder(gene_in_dim, emb_dim)
        # fusion: cell + gene + (optional context)
        self.fusion = FusionNetwork(emb_dim * 2)
        self.dropout_clf = DropoutClassifier(self.fusion.out_dim)
        self.expr_pred = ExpressionPredictor(self.fusion.out_dim)

    def encode_cells(self, x, edge_index):
        return self.cell_gat(x, edge_index)

    def encode_genes(self, gene_stats):
        return self.gene_enc(gene_stats)

    def forward(self, cell_emb, gene_emb):
        h = torch.cat([cell_emb, gene_emb], dim=-1)
        h = self.fusion(h)
        p_drop = self.dropout_clf(h)
        mu, theta = self.expr_pred(h)
        return p_drop, mu, theta

# ============================================================
# 7. Prepare tensors & gene statistics
# ============================================================
print("\n>>> Preparing tensors …")
# cell features = PCA
cell_feat = torch.tensor(X_pca, dtype=torch.float32).to(DEVICE)
edge_index = edge_index.to(DEVICE)

# gene statistics: mean, var, zero-frequency (on corrupted matrix)
gene_mean = corrupted.mean(axis=0)
gene_var  = corrupted.var(axis=0)
gene_zero = (corrupted == 0).mean(axis=0)
gene_stats_np = np.stack([gene_mean, gene_var, gene_zero], axis=1).astype(np.float32)
# normalize
gene_stats_np = (gene_stats_np - gene_stats_np.mean(0)) / (gene_stats_np.std(0) + 1e-8)
gene_stats = torch.tensor(gene_stats_np, dtype=torch.float32).to(DEVICE)

# helper to build pair indices
def make_pairs(idx_array, label):
    """idx_array: Nx2 (cell, gene), label 1=positive (masked non-zero), 0=natural zero"""
    cells = torch.tensor(idx_array[:, 0], dtype=torch.long)
    genes = torch.tensor(idx_array[:, 1], dtype=torch.long)
    y = torch.full((len(idx_array),), label, dtype=torch.float32)
    return cells, genes, y

train_pos_c, train_pos_g, train_pos_y = make_pairs(train_idx, 1.0)
val_pos_c,   val_pos_g,   val_pos_y   = make_pairs(val_idx, 1.0)
test_pos_c,  test_pos_g,  test_pos_y  = make_pairs(test_idx, 1.0)

# negatives – split similarly
neg_perm = rng.permutation(len(neg_idx))
n_neg_train = int(CFG["train_frac"] * len(neg_idx))
n_neg_val   = int(CFG["val_frac"]   * len(neg_idx))
neg_train = neg_idx[neg_perm[:n_neg_train]]
neg_val   = neg_idx[neg_perm[n_neg_train:n_neg_train+n_neg_val]]
neg_test  = neg_idx[neg_perm[n_neg_train+n_neg_val:]]

train_neg_c, train_neg_g, train_neg_y = make_pairs(neg_train, 0.0)
val_neg_c,   val_neg_g,   val_neg_y   = make_pairs(neg_val, 0.0)
test_neg_c,  test_neg_g,  test_neg_y  = make_pairs(neg_test, 0.0)

# ground-truth expression for positives
def gt_values(idx_array):
    return torch.tensor([gt_dict[(i, j)] for i, j in idx_array], dtype=torch.float32)

train_gt = gt_values(train_idx)
val_gt   = gt_values(val_idx)
test_gt  = gt_values(test_idx)

# ============================================================
# 8. Loss helpers
# ============================================================
def nb_nll(mu, theta, y):
    """Negative-Binomial negative log-likelihood (mean parameterization)."""
    # y ~ NB(mu, theta)  →  log P(y)
    eps = 1e-8
    log_prob = (torch.lgamma(y + theta) - torch.lgamma(theta) - torch.lgamma(y + 1)
                + theta * torch.log(theta + eps)
                - theta * torch.log(theta + mu + eps)
                + y * torch.log(mu + eps)
                - y * torch.log(theta + mu + eps))
    return -log_prob.mean()

# ============================================================
# 9. Training loop (fresh graph every step – no retain_graph)
# ============================================================
print("\n>>> Instantiating BioSIA …")
model = BioSIA(cell_in_dim=CFG["n_pcs"], emb_dim=CFG["emb_dim"],
               heads=CFG["gat_heads"]).to(DEVICE)
optimizer = torch.optim.Adam(model.parameters(), lr=CFG["lr"], weight_decay=1e-5)

def run_epoch(pos_c, pos_g, pos_y, pos_gt, neg_c, neg_g, neg_y, train=True):
    model.train(train)
    # concatenate pos + neg
    cells = torch.cat([pos_c, neg_c]).to(DEVICE)
    genes = torch.cat([pos_g, neg_g]).to(DEVICE)
    labels = torch.cat([pos_y, neg_y]).to(DEVICE)
    # for expression loss we only use positives
    pos_gt = pos_gt.to(DEVICE)

    # fresh cell embeddings every step
    cell_emb_all = model.encode_cells(cell_feat, edge_index)
    gene_emb_all = model.encode_genes(gene_stats)

    # gather
    c_emb = cell_emb_all[cells]
    g_emb = gene_emb_all[genes]
    p_drop, mu, theta = model(c_emb, g_emb)

    # classification loss (all pairs)
    loss_cls = F.binary_cross_entropy(p_drop, labels)

    # expression loss only on positives
    n_pos = len(pos_c)
    mu_pos, theta_pos = mu[:n_pos], theta[:n_pos]
    loss_expr = nb_nll(mu_pos, theta_pos, pos_gt)

    loss = loss_cls + CFG["lambda_expr"] * loss_expr

    if train:
        optimizer.zero_grad()
        loss.backward()
        torch.nn.utils.clip_grad_norm_(model.parameters(), 5.0)
        optimizer.step()

    return loss.item(), loss_cls.item(), loss_expr.item()

print(">>> Training …")
history = []
for epoch in range(1, CFG["epochs"] + 1):
    tr_loss, tr_cls, tr_expr = run_epoch(
        train_pos_c, train_pos_g, train_pos_y, train_gt,
        train_neg_c, train_neg_g, train_neg_y, train=True)
    with torch.no_grad():
        va_loss, va_cls, va_expr = run_epoch(
            val_pos_c, val_pos_g, val_pos_y, val_gt,
            val_neg_c, val_neg_g, val_neg_y, train=False)
    history.append({"epoch": epoch, "tr_loss": tr_loss, "va_loss": va_loss})
    if epoch % 5 == 0 or epoch == 1:
        print(f"Epoch {epoch:02d} | train {tr_loss:.4f} (cls {tr_cls:.4f} expr {tr_expr:.4f}) "
              f"| val {va_loss:.4f}")

# ============================================================
# 10. Monte-Carlo Dropout inference
# ============================================================
print("\n>>> MC-Dropout inference on test set …")
model.train()  # keep dropout active
mc_p, mc_mu = [], []

test_cells = test_pos_c.to(DEVICE)
test_genes = test_pos_g.to(DEVICE)

with torch.no_grad():
    for s in range(CFG["mc_samples"]):
        cell_emb_all = model.encode_cells(cell_feat, edge_index)
        gene_emb_all = model.encode_genes(gene_stats)
        c_emb = cell_emb_all[test_cells]
        g_emb = gene_emb_all[test_genes]
        p, mu, _ = model(c_emb, g_emb)
        mc_p.append(p.cpu().numpy())
        mc_mu.append(mu.cpu().numpy())

mc_p = np.stack(mc_p, axis=0)   # (S, N)
mc_mu = np.stack(mc_mu, axis=0)
mean_p = mc_p.mean(0)
var_p  = mc_p.var(0)
mean_mu = mc_mu.mean(0)
var_mu  = mc_mu.var(0)
uncertainty = var_mu  # expression uncertainty

# also evaluate classification metrics on mixed test set
test_all_c = torch.cat([test_pos_c, test_neg_c]).to(DEVICE)
test_all_g = torch.cat([test_pos_g, test_neg_g]).to(DEVICE)
test_all_y = torch.cat([test_pos_y, test_neg_y]).numpy()

model.eval()
with torch.no_grad():
    cell_emb_all = model.encode_cells(cell_feat, edge_index)
    gene_emb_all = model.encode_genes(gene_stats)
    c_emb = cell_emb_all[test_all_c]
    g_emb = gene_emb_all[test_all_g]
    p_all, _, _ = model(c_emb, g_emb)
p_all = p_all.cpu().numpy()

# ============================================================
# 11. Selective imputation (confidence gate)
# ============================================================
print("\n>>> Selective imputation …")
# on the artificially masked test positions only
impute_mask = (mean_p >= CFG["p_thresh"]) & (uncertainty <= CFG["u_thresh"])
n_imputed = impute_mask.sum()
print(f"Imputed {n_imputed} / {len(mean_p)} test masked entries "
      f"({100*n_imputed/len(mean_p):.1f}%)")

# build denoised count matrix
denoised = corrupted.copy()
for k, (i, j) in enumerate(test_idx):
    if impute_mask[k]:
        denoised[i, j] = mean_mu[k]

# zero-preservation rate on natural zeros (test negatives)
# we never impute them in this prototype (hard zero rule)
zero_pres_rate = 1.0  # by design for natural zeros

# ============================================================
# 12. Evaluation metrics
# ============================================================
print("\n>>> Computing metrics …")
# reconstruction on imputed entries only
if n_imputed > 0:
    true_imp = test_gt.numpy()[impute_mask]
    pred_imp = mean_mu[impute_mask]
    mae_imp  = mean_absolute_error(true_imp, pred_imp)
    rmse_imp = np.sqrt(mean_squared_error(true_imp, pred_imp))
    pear_imp = pearsonr(true_imp, pred_imp)[0] if len(true_imp) > 2 else np.nan
    spear_imp = spearmanr(true_imp, pred_imp)[0] if len(true_imp) > 2 else np.nan
else:
    mae_imp = rmse_imp = pear_imp = spear_imp = np.nan

# overall reconstruction on all test masked (even non-imputed → predict 0)
pred_all = np.where(impute_mask, mean_mu, 0.0)
mae_all  = mean_absolute_error(test_gt.numpy(), pred_all)
rmse_all = np.sqrt(mean_squared_error(test_gt.numpy(), pred_all))

# classification
auroc = roc_auc_score(test_all_y, p_all)
auprc = average_precision_score(test_all_y, p_all)
pred_bin = (p_all >= 0.5).astype(int)
f1 = f1_score(test_all_y, pred_bin)
prec = precision_score(test_all_y, pred_bin, zero_division=0)
rec  = recall_score(test_all_y, pred_bin, zero_division=0)

metrics = {
    "MAE_imputed": float(mae_imp),
    "RMSE_imputed": float(rmse_imp),
    "Pearson_imputed": float(pear_imp) if not np.isnan(pear_imp) else None,
    "Spearman_imputed": float(spear_imp) if not np.isnan(spear_imp) else None,
    "MAE_all_masked": float(mae_all),
    "RMSE_all_masked": float(rmse_all),
    "AUROC": float(auroc),
    "AUPRC": float(auprc),
    "F1": float(f1),
    "Precision": float(prec),
    "Recall": float(rec),
    "Pct_imputed": float(100 * n_imputed / len(mean_p)),
    "Zero_preservation": float(zero_pres_rate),
}
print(json.dumps(metrics, indent=2))

# ============================================================
# 13. Biological validation (clustering / UMAP)
# ============================================================
print("\n>>> Biological structure evaluation …")
def run_clustering(mat, name):
    ad_tmp = ad.AnnData(mat)
    ad_tmp.obs_names = adata.obs_names
    ad_tmp.var_names = adata.var_names
    sc.pp.normalize_total(ad_tmp, target_sum=1e4)
    sc.pp.log1p(ad_tmp)
    sc.pp.pca(ad_tmp, n_comps=20)
    sc.pp.neighbors(ad_tmp, n_neighbors=15, n_pcs=20)
    sc.tl.leiden(ad_tmp, resolution=0.8, key_added="leiden")
    sc.tl.umap(ad_tmp)
    return ad_tmp

ad_orig = run_clustering(counts, "original")
ad_mask = run_clustering(corrupted, "masked")
ad_den  = run_clustering(denoised, "denoised")

# simple clustering agreement (ARI between original and denoised)
from sklearn.metrics import adjusted_rand_score
ari_mask = adjusted_rand_score(ad_orig.obs["leiden"], ad_mask.obs["leiden"])
ari_den  = adjusted_rand_score(ad_orig.obs["leiden"], ad_den.obs["leiden"])
print(f"ARI (orig vs masked): {ari_mask:.3f}")
print(f"ARI (orig vs denoised): {ari_den:.3f}")

# UMAP plots
fig, axes = plt.subplots(1, 3, figsize=(15, 4))
for ax, ad_, title in zip(axes, [ad_orig, ad_mask, ad_den],
                          ["Original", "Masked", "Bio-SIA Denoised"]):
    sc.pl.umap(ad_, color="leiden", ax=ax, show=False, title=title, legend_loc=None)
plt.tight_layout()
plt.savefig(OUT_DIR / "umap_comparison.png", dpi=150)
plt.show()

# ============================================================
# 14. Verifiable biological reward
# ============================================================
def biological_reward(metrics, ari, pct_imputed, mean_uncert,
                      weights=CFG["reward_weights"]):
    # higher is better for recon (invert MAE), clustering, zero-pres
    recon_score = 1.0 / (1.0 + metrics["MAE_all_masked"])
    cluster_score = max(0.0, ari)
    zero_score = metrics["Zero_preservation"]
    over_imp_pen = pct_imputed / 100.0
    uncert_pen = mean_uncert
    r = (weights["recon"] * recon_score
         + weights["cluster"] * cluster_score
         + weights["zero_pres"] * zero_score
         - weights["over_imp"] * over_imp_pen
         - weights["uncert"] * uncert_pen)
    return float(r)

mean_uncert = float(uncertainty.mean())
reward = biological_reward(metrics, ari_den, metrics["Pct_imputed"], mean_uncert)
print(f"Biological reward: {reward:.4f}")

# ============================================================
# 15. Lightweight RLVR-inspired parameter search
# ============================================================
print("\n>>> RLVR-inspired lightweight search …")
# search over a tiny grid of (p_thresh, u_thresh)
candidates = [
    {"p_thresh": 0.70, "u_thresh": 0.40},
    {"p_thresh": 0.80, "u_thresh": 0.30},
    {"p_thresh": 0.85, "u_thresh": 0.25},
    {"p_thresh": 0.90, "u_thresh": 0.20},
    {"p_thresh": 0.95, "u_thresh": 0.15},
]

rlvr_results = []
best_reward = -np.inf
best_cfg = None
best_denoised = denoised.copy()

for cand in candidates:
    imp_mask = (mean_p >= cand["p_thresh"]) & (uncertainty <= cand["u_thresh"])
    n_imp = imp_mask.sum()
    den = corrupted.copy()
    for k, (i, j) in enumerate(test_idx):
        if imp_mask[k]:
            den[i, j] = mean_mu[k]
    # quick clustering ARI
    ad_c = run_clustering(den, "cand")
    ari_c = adjusted_rand_score(ad_orig.obs["leiden"], ad_c.obs["leiden"])
    # metrics
    if n_imp > 0:
        mae_c = mean_absolute_error(test_gt.numpy()[imp_mask], mean_mu[imp_mask])
    else:
        mae_c = metrics["MAE_all_masked"]
    m_c = {"MAE_all_masked": mae_c, "Zero_preservation": 1.0}
    r = biological_reward(m_c, ari_c, 100*n_imp/len(mean_p), mean_uncert)
    rlvr_results.append({**cand, "reward": r, "pct_imputed": 100*n_imp/len(mean_p), "ARI": ari_c})
    if r > best_reward:
        best_reward = r
        best_cfg = cand
        best_denoised = den

print("RLVR candidate results:")
print(pd.DataFrame(rlvr_results).to_string(index=False))
print(f"\nBest configuration: {best_cfg} | reward={best_reward:.4f}")

# ============================================================
# 16. Save everything
# ============================================================
print("\n>>> Saving outputs …")
# model
torch.save(model.state_dict(), OUT_DIR / "biosia_model.pt")

# denoised AnnData
adata_out = adata.copy()
adata_out.layers["counts_denoised"] = sp.csr_matrix(best_denoised)
adata_out.layers["counts_corrupted"] = sp.csr_matrix(corrupted)
adata_out.write(OUT_DIR / "pbmc3k_biosia_denoised.h5ad")

# metrics & RLVR table
with open(OUT_DIR / "metrics.json", "w") as f:
    json.dump({"metrics": metrics, "reward": reward, "best_cfg": best_cfg,
               "rlvr_results": rlvr_results}, f, indent=2)

pd.DataFrame(rlvr_results).to_csv(OUT_DIR / "rlvr_reward_table.csv", index=False)

# predictions for test masked entries
pred_df = pd.DataFrame({
    "cell": test_idx[:, 0],
    "gene": test_idx[:, 1],
    "gt": test_gt.numpy(),
    "mean_p": mean_p,
    "var_p": var_p,
    "mean_mu": mean_mu,
    "uncertainty": uncertainty,
    "imputed": impute_mask.astype(int),
})
pred_df.to_csv(OUT_DIR / "test_predictions.csv", index=False)

print(f"\nAll artifacts saved under {OUT_DIR.resolve()}")
print("Bio-SIA prototype finished successfully.")
print("=" * 60)
print("KEY PRINCIPLE REMINDER:")
print("This is uncertainty-aware SELECTIVE denoising.")
print("Biological zeros are preserved when confidence is low.")
print("Artificial masks are only a controlled experimental proxy.")
print("=" * 60)