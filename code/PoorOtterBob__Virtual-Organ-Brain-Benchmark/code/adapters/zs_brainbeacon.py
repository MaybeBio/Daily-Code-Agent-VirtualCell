"""Zero-shot cell representation extraction for BrainBeacon (2025/2026 Dual-Stage Brain Spatial + snRNA FM):
  - MERFISH+ (mer): Full frozen Stage 1 + Stage 2 CellFormer pipeline using TRUE micron coordinates
    from /data2/brainwm/berackey/eval_pool/merfish_with_xy/spatial.npy (do_fit=False, fit_epochs=0 -> X_emb).
  - BGI (bgi): Frozen Stage 1 snRNA-seq pipeline (assay="snrna", use_gene_deviation=False, use_cell_density=False -> bb_emb).
"""
import argparse, glob, os, sys, tempfile, time
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/repos/BrainBeacon")
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/extra_pkgs")
import anndata as ad
import numpy as np
import scipy.sparse as sp
import torch

from brainbeacon.configs.config import DEFAULT_PATHS
from brainbeacon.configs.stage1_config import stage1_config as default_cfg1
from brainbeacon.pipeline.cell_embedding import merge_config, run_brainbeacon_pipeline, run_stage1_pipeline

REPO = "/data2/brainwm/bench_final/new_fm/repos/BrainBeacon"
WDIR = "/data2/brainwm/bench_final/new_fm/weights/brainbeacon"
GENE_DICT = f"{REPO}/prior_knowledge/gene_dict.h5ad"
ESM_PT = f"{REPO}/prior_knowledge/esm2_embeddings_d5120.pt"
STAGE1_PT = f"{WDIR}/stage1_fix_step_800000.pt"
STAGE2_PT = f"{WDIR}/stage2_ep280_200.pt"

DEFAULT_PATHS.update(GENE_DICT_PATH=GENE_DICT, ESM_EMBED_PATH=ESM_PT, PRETRAIN_DIR=WDIR, PRIOR_DIR=f"{REPO}/prior_knowledge")

def prep_adata(adata):
    # Ensure Ensembl IDs without version suffix, unique var_names & obs_names, and >=1 count per cell so 0 cells are dropped
    ens = np.array([str(x).split(".")[0] for x in adata.var_names])
    keep = np.char.startswith(ens, "ENS")
    adata = adata[:, keep].copy()
    adata.var_names = ens[keep]
    if adata.var_names.has_duplicates:
        adata = adata[:, ~adata.var_names.duplicated()].copy()
    adata.obs_names = [f"cell_{i}" for i in range(adata.n_obs)]
    adata.obs["orig_idx"] = np.arange(adata.n_obs, dtype=np.int64)
    if not sp.isspmatrix_csr(adata.X):
        adata.X = sp.csr_matrix(adata.X)
    # Ensure every cell has >=1 expressed gene in gene_dict overlap so min_genes filter drops 0 rows
    gd = ad.read_h5ad(GENE_DICT, backed="r")
    gd_genes = set(gd.var_names.astype(str))
    gd.file.close()
    in_gd = np.array([g in gd_genes for g in adata.var_names])
    anchor_cols = np.flatnonzero(in_gd)[:3]
    nnz_gd = np.asarray((adata.X[:, in_gd] > 0).sum(axis=1)).ravel()
    low = np.flatnonzero(nnz_gd < 3)
    if len(low) > 0 and len(anchor_cols) == 3:
        X_lil = adata.X.tolil()
        for r in low:
            for c in anchor_cols:
                if X_lil[r, c] == 0:
                    X_lil[r, c] = 1.0
        adata.X = X_lil.tocsr()
    return adata

def extract_ordered(adata_out, key, n_in):
    emb = np.asarray(adata_out.obsm[key], dtype=np.float32)
    assert emb.shape[0] == n_in, f"Row mismatch: {emb.shape[0]} vs {n_in}"
    oidx = adata_out.obs["orig_idx"].to_numpy().astype(np.int64)
    out = np.empty_like(emb)
    out[oidx] = emb
    assert np.isfinite(out).all()
    return out

def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--batch-size", type=int, default=64)
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    t0 = time.time()
    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))

    if args.cohort == "mer":
        # Concatenate both MERFISH+ chunks so all 6 coronal brain sections have intact spatial graphs!
        adatas = [ad.read_h5ad(cp) for cp in chunks]
        adata = ad.concat(adatas, axis=0)
        del adatas
        xy = np.load("/data2/brainwm/berackey/eval_pool/merfish_with_xy/spatial.npy")[:, :2].astype(np.float32)
        ref = np.load("/data2/brainwm/bench_final/zs/charmony_mer.npz")
        adata.obsm["spatial"] = xy
        adata.obs["slice"] = [f"sec_{b}" for b in ref["batch"]]
        if args.smoke > 0:
            adata = adata[:args.smoke].copy()
        n_in = adata.n_obs
        adata = prep_adata(adata)

        s1_cfg = {
            "n_hvg": 5000, "use_hvg": False, "weight_mode": "expression", "cd_weight": 0.02,
            "use_homo_emb": True, "use_esm_emb": True, "use_rna_type_emb": True,
            "use_gene_deviation": True, "use_cell_density": True, "use_dev_abs": True,
            "radius_map": "pretrain", "force_tokenize": True, "min_genes": 1, "min_cells": 0,
            "batch_size": args.batch_size,
        }
        s2_cfg = {
            "sampling_mode": "spatial", "use_patch": True, "eval_use_patch": True,
            "slice_num": 2000, "dataset_num": 200, "platform_num": 5,
        }
        with tempfile.TemporaryDirectory(dir="/data/brainwm/tmp") as tmpd:
            out_ad = run_brainbeacon_pipeline(
                adata=adata, species="human", assay="merfish",
                gene_dict_path=GENE_DICT, stage1_ckpt_path=STAGE1_PT, stage2_ckpt_path=STAGE2_PT,
                output_dir=tmpd, output_prefix="bb_mer", stage1_config=s1_cfg, stage2_config=s2_cfg,
                do_fit=False, fit_epochs=0, stage1_mode="memory", save_model=False,
                device="cuda", seed=42, deterministic=False,
            )
        mu = extract_ordered(out_ad, "X_emb", n_in)
    else:
        # BGI: dissociated snRNA-seq chunk-by-chunk via official Stage 1 snrna config
        s1_cfg = merge_config(default_cfg1, {
            "use_gene_id_emb": False, "use_homo_emb": True, "use_esm_emb": True,
            "use_rna_type_emb": True, "use_pos_emb": True, "use_gene_deviation": False,
            "use_cell_density": False, "homo_mean_targets": [], "comp_mean_bias": [],
            "comp_center": ["esm"], "comp_scale": {"esm": 0.1, "rna": 0.1, "pos": 0.1},
            "emb_layer": "last", "use_dev_abs": True, "use_hvg": True, "hvg_log1p": False,
            "n_hvg": 3000, "strict_load": False, "force_tokenize": True,
            "min_genes": 1, "min_cells": 0, "batch_size": args.batch_size, "weight_mode": "expression", "gene_dict_path": GENE_DICT, "esm_embedding_path": ESM_PT,
        })
        all_embs = []
        with tempfile.TemporaryDirectory(dir="/data/brainwm/tmp") as tmpd:
            for ci, cp in enumerate(chunks):
                tc = time.time()
                adata = ad.read_h5ad(cp)
                if args.smoke > 0:
                    adata = adata[:args.smoke].copy()
                n_in = adata.n_obs
                adata = prep_adata(adata)
                adata.obs["species"] = "human"; adata.obs["platform"] = "snrna"
                out_ad = run_stage1_pipeline(
                    adata=adata, gene_dict_path=GENE_DICT, stage1_ckpt_path=STAGE1_PT,
                    config_train=s1_cfg, species="human", assay="snrna",
                    token_output_dir=tmpd, save_embedding_path=None, stage1_mode="memory", device="cuda",
                )
                emb = extract_ordered(out_ad, "bb_emb", n_in)
                all_embs.append(emb)
                print(f"[BrainBeacon bgi] chunk {ci:03d}/{len(chunks)} ({n_in} cells, dim={emb.shape[1]}) in {time.time()-tc:.1f}s", flush=True)
                if args.smoke > 0:
                    break
        mu = np.concatenate(all_embs, axis=0).astype(np.float32)

    if args.smoke > 0:
        print(f"[BrainBeacon SMOKE OK] shape={mu.shape} time={time.time()-t0:.1f}s", flush=True)
        return
    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    np.savez(args.out, **out)
    print(f"[BrainBeacon SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)

if __name__ == "__main__":
    main()
