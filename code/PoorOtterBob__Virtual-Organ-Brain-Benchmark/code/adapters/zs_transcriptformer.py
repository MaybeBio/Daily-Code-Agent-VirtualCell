"""Zero-shot cell embedding for CZI TranscriptFormer (TF-Sapiens) on MERFISH+ and BGI.
Supports cooperative multi-GPU chunk caching via atomic lock directories in
`/data2/brainwm/bench_final/new_fm/cache/tformer_<cohort>/`.
"""
import argparse, glob, json, os, sys, tempfile, time
sys.path.insert(0, "/data2/brainwm/bench_final/new_fm/extra_pkgs")
import anndata as ad
import numpy as np
from omegaconf import OmegaConf
from transcriptformer.model.inference import run_inference


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--cohort", required=True, choices=["mer", "bgi"])
    ap.add_argument("--ckpt-dir", default="/data2/brainwm/bench_final/new_fm/weights/transcriptformer/tf_sapiens")
    ap.add_argument("--batch-size", type=int, default=32)
    ap.add_argument("--reverse", action="store_true")
    ap.add_argument("--start-idx", type=int, default=-1)
    ap.add_argument("--helper-only", action="store_true")
    ap.add_argument("--smoke", type=int, default=0)
    ap.add_argument("--out", required=True)
    args = ap.parse_args()

    t0 = time.time()
    cache_dir = f"/data2/brainwm/bench_final/new_fm/cache/tformer_{args.cohort}"
    if args.smoke == 0:
        os.makedirs(cache_dir, exist_ok=True)

    base_cfg = OmegaConf.create(json.load(open(f"{args.ckpt_dir}/config.json")))
    inf_over = OmegaConf.create({
        "model": {
            "checkpoint_path": args.ckpt_dir,
            "model_type": "transcriptformer",
            "model_config": {"compile_block_mask": True},
            "loss_config": {"softplus_approx": True},
            "inference_config": {
                "_target_": "transcriptformer.data.dataclasses.InferenceConfig",
                "batch_size": args.batch_size,
                "output_keys": ["embeddings"],
                "obs_keys": ["orig_idx"],
                "load_checkpoint": f"{args.ckpt_dir}/model_weights.pt",
                "pretrained_embedding": None,
                "precision": "16-mixed",
                "emb_type": "cell",
                "num_gpus": 1,
                "device": "cuda",
                "use_oom_dataloader": False,
            },
            "data_config": {
                "gene_col_name": "ensembl_id",
                "clip_counts": 30,
                "filter_to_vocabs": True,
                "filter_outliers": 0.0,
                "normalize_to_scale": 0,
                "sort_genes": False,
                "randomize_genes": False,
                "min_expressed_genes": 0,
                "use_raw": False,
                "remove_duplicate_genes": True,
                "n_data_workers": 2,
                "aux_vocab_path": f"{args.ckpt_dir}/vocabs",
                "esm2_mappings_path": f"{args.ckpt_dir}/vocabs",
            },
        }
    })
    cfg = OmegaConf.merge(base_cfg, inf_over)
    assay_str = "MERFISH" if args.cohort == "mer" else "10x 3' v3"

    chunks = sorted(glob.glob(f"/data2/brainwm/bench_final/zs/nb/{args.cohort}/chunk*.h5ad"))
    idxs = list(range(len(chunks)))
    if args.reverse:
        idxs.reverse()
    elif args.start_idx >= 0:
        idxs = idxs[args.start_idx:] + idxs[:args.start_idx]

    with tempfile.TemporaryDirectory(dir="/data/brainwm/tmp") as tmpd:
        for ci in idxs:
            cp = chunks[ci]
            c_npy = f"{cache_dir}/c{ci:03d}.npy"
            c_lock = f"{cache_dir}/c{ci:03d}.lock"
            if args.smoke == 0:
                if os.path.exists(c_npy):
                    print(f"[TranscriptFormer {args.cohort}] chunk {ci:03d} already cached", flush=True)
                    continue
                try:
                    os.mkdir(c_lock)
                except FileExistsError:
                    print(f"[TranscriptFormer {args.cohort}] chunk {ci:03d} claimed by another worker, skipping", flush=True)
                    continue

            tc = time.time()
            adata = ad.read_h5ad(cp)
            if args.smoke > 0:
                adata = adata[:args.smoke].copy()
            n_in = adata.n_obs
            adata.var["ensembl_id"] = [str(x).split(".")[0] for x in adata.var_names]
            adata.obs["assay"] = assay_str
            adata.obs["orig_idx"] = np.arange(n_in, dtype=np.int64)
            tmp_h5 = os.path.join(tmpd, f"tf_c{ci:03d}_{os.getpid()}.h5ad")
            adata.write_h5ad(tmp_h5)

            out_ad = run_inference(cfg, data_files=[tmp_h5])
            os.remove(tmp_h5)
            emb = np.asarray(out_ad.obsm["embeddings"], dtype=np.float32)
            assert emb.shape[0] == n_in, f"Row count changed: {emb.shape[0]} vs {n_in}"
            if "orig_idx" in out_ad.obs.columns:
                oidx = out_ad.obs["orig_idx"].to_numpy().astype(np.int64)
                reord = np.empty_like(emb)
                reord[oidx] = emb
                emb = reord
            assert np.isfinite(emb).all()
            if args.smoke > 0:
                print(f"[TranscriptFormer SMOKE OK] shape={emb.shape} time={time.time()-t0:.1f}s", flush=True)
                return
            tmp_npy = f"{c_npy}.{os.getpid()}.tmp.npy"
            np.save(tmp_npy, emb)
            os.replace(tmp_npy, c_npy)
            print(f"[TranscriptFormer {args.cohort}] chunk {ci:03d}/{len(chunks)} ({n_in} cells, dim={emb.shape[1]}) saved in {time.time()-tc:.1f}s", flush=True)

    if args.helper_only:
        print(f"[TranscriptFormer {args.cohort}] helper finished!", flush=True)
        return

    while not all(os.path.exists(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))):
        done_n = sum(os.path.exists(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks)))
        print(f"[TranscriptFormer {args.cohort}] waiting for helper chunks ({done_n}/{len(chunks)} ready)...", flush=True)
        time.sleep(30)

    all_embs = [np.load(f"{cache_dir}/c{i:03d}.npy") for i in range(len(chunks))]
    mu = np.concatenate(all_embs, axis=0).astype(np.float32)
    ref = np.load(f"/data2/brainwm/bench_final/zs/charmony_{args.cohort}.npz")
    out = {k: ref[k] for k in ref.files if k != "mu"}
    out["mu"] = mu
    os.makedirs(os.path.dirname(args.out), exist_ok=True)
    np.savez(args.out, **out)
    print(f"[TranscriptFormer SAVED] {args.out} shape={mu.shape} total={time.time()-t0:.1f}s", flush=True)


if __name__ == "__main__":
    main()
