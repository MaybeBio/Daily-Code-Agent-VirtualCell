"""
GraphST embedding extraction with default settings (datatype='Stereo'), run per section.
Applies a sparse CSR KNN graph patch so large sections fit within 12.7 GB Colab RAM
without changing the underlying algorithm.
Inputs:  .h5ad files with obsm['spatial'] and obs['section'] in DATA_DIR.
Outputs: GraphST_<dataset>.npy and GraphST_<dataset>_obs.npy in OUT_DIR.
"""

import gc
import os
import sys
import time

GRAPHST_REPO = "/content/GraphST"


def apply_sparse_patch(repo_dir=GRAPHST_REPO):
    prep_path = f"{repo_dir}/GraphST/preprocess.py"
    with open(prep_path, "r") as f:
        code = f.read()
    old_knn = """def construct_interaction_KNN(adata, n_neighbors=3):
    position = adata.obsm['spatial']
    n_spot = position.shape[0]
    nbrs = NearestNeighbors(n_neighbors=n_neighbors+1).fit(position)  
    _ , indices = nbrs.kneighbors(position)
    x = indices[:, 0].repeat(n_neighbors)
    y = indices[:, 1:].flatten()
    interaction = np.zeros([n_spot, n_spot])
    interaction[x, y] = 1
    
    adata.obsm['graph_neigh'] = interaction
    
    #transform adj to symmetrical adj
    adj = interaction
    adj = adj + adj.T
    adj = np.where(adj>1, 1, adj)
    
    adata.obsm['adj'] = adj
    print('Graph constructed!')"""
    new_knn = """def construct_interaction_KNN(adata, n_neighbors=3):
    position = adata.obsm['spatial']
    n_spot = position.shape[0]
    nbrs = NearestNeighbors(n_neighbors=n_neighbors+1).fit(position)
    _, indices = nbrs.kneighbors(position)
    x = indices[:, 0].repeat(n_neighbors)
    y = indices[:, 1:].flatten()
    interaction = sp.csr_matrix((np.ones(len(x), dtype=np.float32), (x, y)), shape=(n_spot, n_spot))
    adata.obsm['graph_neigh'] = interaction
    adj = interaction + interaction.T
    adj.data[:] = 1.0
    adata.obsm['adj'] = adj.tocsr()
    print('Graph constructed (sparse)!')"""
    if old_knn in code:
        with open(prep_path, "w") as f:
            f.write(code.replace(old_knn, new_knn))

    gst_path = f"{repo_dir}/GraphST/GraphST.py"
    with open(gst_path, "r") as f:
        gcode = f.read()
    old_gn = "self.graph_neigh = torch.FloatTensor(self.adata.obsm['graph_neigh'].copy() + np.eye(self.adj.shape[0])).to(self.device)"
    new_gn = """gn = (self.adata.obsm['graph_neigh'] + sp.eye(self.adj.shape[0], dtype=np.float32)).tocoo()
        self.graph_neigh = torch.sparse_coo_tensor(
            torch.LongTensor(np.vstack((gn.row, gn.col))),
            torch.FloatTensor(gn.data),
            torch.Size(gn.shape)
        ).coalesce().to(self.device)"""
    if old_gn in gcode:
        if "import scipy.sparse as sp" not in gcode:
            gcode = "import scipy.sparse as sp\n" + gcode
        with open(gst_path, "w") as f:
            f.write(gcode.replace(old_gn, new_gn))

    mod_path = f"{repo_dir}/GraphST/model.py"
    with open(mod_path, "r") as f:
        mcode = f.read()
    old_read = """    def forward(self, emb, mask=None):
        vsum = torch.mm(mask, emb)
        row_sum = torch.sum(mask, 1)
        row_sum = row_sum.expand((vsum.shape[1], row_sum.shape[0])).T
        global_emb = vsum / row_sum 
          
        return F.normalize(global_emb, p=2, dim=1)"""
    new_read = """    def forward(self, emb, mask=None):
        if mask.is_sparse:
            vsum = torch.sparse.mm(mask, emb)
            row_sum = torch.sparse.sum(mask, dim=1).to_dense().unsqueeze(1)
        else:
            vsum = torch.mm(mask, emb)
            row_sum = torch.sum(mask, 1).unsqueeze(1)
        global_emb = vsum / row_sum
        return F.normalize(global_emb, p=2, dim=1)"""
    if old_read in mcode:
        with open(mod_path, "w") as f:
            f.write(mcode.replace(old_read, new_read))


apply_sparse_patch()
sys.path.insert(0, GRAPHST_REPO)

import anndata as ad  # noqa: E402
import numpy as np  # noqa: E402
import torch  # noqa: E402
from GraphST import GraphST  # noqa: E402

DATA_DIR = os.environ.get("DATA_DIR", "/content/drive/MyDrive/geneformer_project/data")
OUT_DIR = os.environ.get("OUT_DIR", "/content/drive/MyDrive/geneformer_project/outputs")
os.makedirs(OUT_DIR, exist_ok=True)
device = torch.device("cuda" if torch.cuda.is_available() else "cpu")

DATASETS = [
    ("CosMx_Lung9Rep1", f"{DATA_DIR}/CosMx_Lung9Rep1_counts.h5ad"),
    ("Xenium_BreastCancer_Rep1", f"{DATA_DIR}/Xenium_BreastCancer_Rep1_counts.h5ad"),
    ("merfish_Zhuang-ABCA-4", f"{DATA_DIR}/merfish_Zhuang-ABCA-4.h5ad"),
]

for name, path in DATASETS:
    t0 = time.time()
    adata_full = ad.read_h5ad(path)
    embs_list, obs_list = [], []

    for sec in adata_full.obs["section"].unique():
        ad_sec = adata_full[adata_full.obs["section"] == sec].copy()
        ad_sec.var_names_make_unique()

        model = GraphST.GraphST(ad_sec, datatype="Stereo", device=device)
        ad_sec = model.train()

        embs_list.append(ad_sec.obsm["emb"].astype(np.float32))
        obs_list.append(ad_sec.obs_names.to_numpy(dtype=str))

        del model, ad_sec
        torch.cuda.empty_cache()
        gc.collect()

    emb_mat = np.vstack(embs_list)
    obs_ids = np.concatenate(obs_list)
    assert len(obs_ids) == len(emb_mat) and np.isfinite(emb_mat).all()

    np.save(f"{OUT_DIR}/GraphST_{name}.npy", emb_mat)
    np.save(f"{OUT_DIR}/GraphST_{name}_obs.npy", obs_ids)
    print(f"Saved GraphST_{name}: emb={emb_mat.shape}, time={time.time() - t0:.1f}s")