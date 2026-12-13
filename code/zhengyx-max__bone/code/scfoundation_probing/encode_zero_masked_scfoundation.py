#!/usr/bin/env python3
"""Frozen 3,072-dimensional scFoundation encoding under Full, simultaneous dual-axis Mask-26, extended pathway Mask-86, and 85% binomial UMI dropout across primary osteosarcoma and adult bone-metastasis macrophages."""
import argparse
import json
import os
from pathlib import Path
import subprocess
import sys
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from utils.paths import CONFIG_DIR, DATA_ROOT, OUTPUT_ROOT, SCFOUNDATION_CKPT, SCFOUNDATION_SOURCE_DIR, resolve_scfoundation_gene_index
import numpy as np
import pandas as pd
import scipy.sparse as sp
import torch

ROOT = DATA_ROOT
INP_DIR = DATA_ROOT / "scfoundation_inputs/mapped_19264"
ENC_DIR = OUTPUT_ROOT / "scfoundation_probing/embeddings"
LOG_DIR = ENC_DIR / "logs"
ENC_DIR.mkdir(parents=True, exist_ok=True)
LOG_DIR.mkdir(parents=True, exist_ok=True)

SOURCE = SCFOUNDATION_SOURCE_DIR
CHECKPOINT = SCFOUNDATION_CKPT

sys.path.insert(0, str(SOURCE))
sys.path.insert(0, str(SOURCE / "model"))

from load import convertconfig, gatherData
from pretrainmodels import select_model


def load_model(device="cuda:0"):
    torch.set_num_threads(3)
    torch.manual_seed(0)
    np.random.seed(0)
    torch.backends.cudnn.deterministic = True
    torch.backends.cudnn.benchmark = False
    ckpt = torch.load(CHECKPOINT, map_location="cpu", weights_only=False)
    conv = convertconfig(ckpt["cell"])
    del ckpt
    cfg = conv["config"]
    model = select_model(cfg)
    model.load_state_dict(conv["model_state_dict"], strict=True)
    del conv
    model.eval().requires_grad_(False).to(device)
    return model, cfg


@torch.inference_mode()
def embed_raw_cell(model, cfg, counts_19264: np.ndarray, fallback_gene_idx: int, device="cuda:0") -> np.ndarray:
    total = float(counts_19264.sum())
    if total <= 0.0:
        counts_19264 = counts_19264.copy()
        counts_19264[fallback_gene_idx] = 1.0
        total = 1.0
    tmpdata = np.log1p(counts_19264 / total * 1e4).tolist()
    pretrain_gene_x = torch.tensor(tmpdata + [4.0, np.log10(max(total, 1.0))], device=device).unsqueeze(0)
    value_labels = pretrain_gene_x > 0
    data_gene_ids = torch.arange(19266, device=device).repeat(1, 1)
    x, x_padding = gatherData(pretrain_gene_x, value_labels, cfg["pad_token_id"])
    position_gene_ids, _ = gatherData(data_gene_ids, value_labels, cfg["pad_token_id"])
    x = model.token_emb(torch.unsqueeze(x, 2).float(), output_weight=0)
    x += model.pos_emb(position_gene_ids)
    geneemb = model.encoder(x, x_padding)
    g1 = geneemb[:, -1, :]
    g2 = geneemb[:, -2, :]
    g3, _ = torch.max(geneemb[:, :-2, :], dim=1)
    g4 = torch.mean(geneemb[:, :-2, :], dim=1)
    return torch.concat([g1, g2, g3, g4], dim=1).cpu().numpy()[0]


TASKS = [
    ("os_mask26_dual", "os_7919_19264_counts.npz", "mask26_dual"),
    ("os_mask86_extended", "os_7919_19264_counts.npz", "mask86_extended"),
    ("os_mask26_drop85", "os_7919_19264_drop85_p15.npz", "mask26_dual"),
    ("bmet_full", "bmet_20patients_19264_counts.npz", "none"),
    ("bmet_mask26_dual", "bmet_20patients_19264_counts.npz", "mask26_dual"),
]


def init_memmaps():
    bmet_df = pd.read_csv(INP_DIR / "bmet_20patients_cells.tsv.gz", sep="\t")
    arch_path = ROOT / "scfoundation_inputs/bone_metastasis_embeddings/cell_embeddings.npy"
    archived_gse20 = np.load(arch_path, mmap_mode="r") if arch_path.exists() else None

    for tname, mat_file, _ in TASKS:
        X = sp.load_npz(INP_DIR / mat_file)
        n = X.shape[0]
        d = ENC_DIR / tname
        d.mkdir(parents=True, exist_ok=True)
        emb_p = d / "cell_embeddings.npy"
        done_p = d / "completed.npy"
        if not emb_p.exists():
            mm = np.lib.format.open_memmap(emb_p, mode="w+", dtype=np.float32, shape=(n, 3072))
            mm[:] = np.nan
            mm.flush()
        if not done_p.exists():
            dm = np.lib.format.open_memmap(done_p, mode="w+", dtype=np.bool_, shape=(n,))
            dm[:] = False
            if tname == "bmet_full" and archived_gse20 is not None and "archived_scf_row" in bmet_df.columns:
                mm = np.load(emb_p, mmap_mode="r+")
                has_arch = bmet_df["archived_scf_row"].notna().to_numpy()
                arch_rows = bmet_df.loc[has_arch, "archived_scf_row"].astype(int).to_numpy()
                dest_rows = np.where(has_arch)[0]
                mm[dest_rows] = archived_gse20[arch_rows]
                dm[dest_rows] = True
                mm.flush()
                print(f"[init] Reused {len(dest_rows)} verified GSE202813 full scFoundation embeddings in bmet_full.")
            dm.flush()


def run_worker(worker_id: int, n_workers: int):
    mask_defs = json.loads((CONFIG_DIR / "mask_definitions.json").read_text())
    model_genes = pd.read_csv(resolve_scfoundation_gene_index(), sep="\t")["gene_name"].str.upper().tolist()
    actb_idx = model_genes.index("ACTB") if "ACTB" in model_genes else 0

    model, cfg = load_model("cuda:0")
    t0 = time.monotonic()
    total_done = 0
    X_os_ref = sp.load_npz(INP_DIR / "os_7919_19264_counts.npz").tocsr()

    for tname, mat_file, mask_key in TASKS:
        X = sp.load_npz(INP_DIR / mat_file).tocsr()
        mcols = mask_defs[mask_key] if mask_key != "none" else []
        d = ENC_DIR / tname
        emb_mm = np.load(d / "cell_embeddings.npy", mmap_mode="r+")
        done_mm = np.load(d / "completed.npy", mmap_mode="r+")

        n = X.shape[0]
        for row in range(n):
            nnz = int(X.indptr[row + 1] - X.indptr[row])
            owner = 0 if nnz > 5200 else (row % n_workers)
            if owner != worker_id or done_mm[row]:
                continue
            v = X.getrow(row).toarray().ravel().astype(np.float64)
            if mcols:
                v[mcols] = 0.0
            fb_idx = actb_idx
            if v.sum() <= 0.0 and tname.startswith("os_"):
                v_ref = X_os_ref.getrow(row).toarray().ravel()
                if mcols:
                    v_ref[mcols] = 0
                if v_ref.sum() > 0:
                    fb_idx = int(np.argmax(v_ref))
            emb = embed_raw_cell(model, cfg, v, fb_idx, "cuda:0")
            if nnz > 5000:
                torch.cuda.empty_cache()
            assert emb.shape == (3072,) and np.isfinite(emb).all()
            emb_mm[row] = emb
            done_mm[row] = True
            total_done += 1
            if total_done % 250 == 0:
                emb_mm.flush(); done_mm.flush()
                dt = time.monotonic() - t0
                print(json.dumps({
                    "worker": worker_id, "task": tname, "row": row, "n": n,
                    "encoded": total_done, "rate_cps": round(total_done / max(dt, 1e-3), 2),
                    "peak_gb": round(torch.cuda.max_memory_allocated() / 1e9, 2),
                }), flush=True)
        emb_mm.flush(); done_mm.flush()
        print(f"[worker {worker_id}] finished task {tname} (total_encoded={total_done})", flush=True)


def coordinate(n_workers: int = 2, gpu_id: str = "0"):
    init_memmaps()
    bmet_df = pd.read_csv(INP_DIR / "bmet_20patients_cells.tsv.gz", sep="\t")
    X_bm = sp.load_npz(INP_DIR / "bmet_20patients_19264_counts.npz").tocsr()
    mm_bm = np.load(ENC_DIR / "bmet_full/cell_embeddings.npy", mmap_mode="r")
    arch_idx = np.where(bmet_df["archived_scf_row"].notna().to_numpy())[0][:5] if "archived_scf_row" in bmet_df.columns else np.array([], dtype=int)
    if len(arch_idx) > 0 and (ROOT / "scfoundation_inputs/bone_metastasis_embeddings/cell_embeddings.npy").exists():
        os.environ["CUDA_VISIBLE_DEVICES"] = str(gpu_id)
        m_tmp, c_tmp = load_model("cuda:0")
        max_d = 0.0
        for r in arch_idx:
            e_check = embed_raw_cell(m_tmp, c_tmp, X_bm.getrow(int(r)).toarray().ravel().astype(np.float64), 0, "cuda:0")
            max_d = max(max_d, float(np.max(np.abs(e_check - mm_bm[int(r)]))))
        del m_tmp
        torch.cuda.empty_cache()
        print(f"[sentinel] GSE202813 archived vs fresh encoder max_abs_diff = {max_d:.3e}")
        assert max_d < 1e-5, f"GSE202813 sentinel mismatch: {max_d}"

    procs = []
    fhandles = []
    t_start = time.monotonic()
    for wid in range(n_workers):
        env = dict(
            os.environ,
            CUDA_VISIBLE_DEVICES=str(gpu_id),
            OMP_NUM_THREADS="3",
            MKL_NUM_THREADS="3",
            OPENBLAS_NUM_THREADS="3",
            PYTHONDONTWRITEBYTECODE="1",
        )
        lf = (LOG_DIR / f"worker_{wid}.log").open("w")
        fhandles.append(lf)
        p = subprocess.Popen(
            [sys.executable, "-u", str(Path(__file__).resolve()), "worker", "--worker-id", str(wid), "--n-workers", str(n_workers)],
            env=env, stdout=lf, stderr=subprocess.STDOUT,
        )
        procs.append(p)
        print(f"Launched worker {wid} on GPU {gpu_id} (PID {p.pid})", flush=True)

    codes = [p.wait() for p in procs]
    for lf in fhandles:
        lf.close()
    if any(codes):
        raise RuntimeError(f"Worker exited nonzero: {codes}")

    receipt = {"status": "PASS", "seconds": round(time.monotonic() - t_start, 2), "tasks": {}}
    for tname, _, _ in TASKS:
        emb = np.load(ENC_DIR / tname / "cell_embeddings.npy", mmap_mode="r")
        done = np.load(ENC_DIR / tname / "completed.npy", mmap_mode="r")
        assert done.all() and np.isfinite(emb).all()
        receipt["tasks"][tname] = {"shape": list(emb.shape), "complete": True}
    (ENC_DIR / "encoding_receipt.json").write_text(json.dumps(receipt, indent=2) + "\n")
    print("ALL ENCODING TASKS COMPLETE:", json.dumps(receipt), flush=True)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("mode", choices=["run", "worker"])
    ap.add_argument("--worker-id", type=int, default=0)
    ap.add_argument("--n-workers", type=int, default=2)
    ap.add_argument("--gpu", type=str, default=os.environ.get("CUDA_VISIBLE_DEVICES", "0"))
    args = ap.parse_args()
    if args.mode == "run":
        coordinate(args.n_workers, args.gpu)
    else:
        run_worker(args.worker_id, args.n_workers)
