"""Zero-shot CellPLM (85M, ICLR 2024) cell embedding extractor."""

import argparse
import json
import sys
import time
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "work" / "CellPLM_source"))

import anndata as ad
import numpy as np
import torch
from scipy import sparse

from CellPLM.pipeline.cell_embedding import CellEmbeddingPipeline


def prepare_for_cellplm(adata: ad.AnnData) -> tuple[ad.AnnData, bool]:
    """Return a copy of AnnData ready for CellPLM; use existing Ensembl IDs if present."""
    X = adata.X.tocsr().astype(np.float32) if sparse.issparse(adata.X) else sparse.csr_matrix(adata.X, dtype=np.float32)
    out = ad.AnnData(X=X, obs=adata.obs.copy(), var=adata.var.copy())

    # Check if var_names are already Ensembl IDs
    sample_names = [str(g) for g in out.var_names[:50]]
    if sum(g.startswith("ENSG") for g in sample_names) > len(sample_names) * 0.5:
        return out, False

    # Check if var has an Ensembl ID column
    for col in ("ensembl_id", "feature_id", "gene_ids", "ensembl_gene_id", "gene_id"):
        if col in out.var.columns:
            vals = ["" if v is None or (isinstance(v, float) and np.isnan(v)) else str(v) for v in out.var[col].tolist()]
            if sum(v.startswith("ENSG") for v in vals[:50]) > 25:
                out.var_names = [v.split(".")[0] if v.startswith("ENSG") else str(orig) for v, orig in zip(vals, out.var_names)]
                out.var_names_make_unique()
                return out, False

    # Otherwise let CellPLM auto-convert symbols -> Ensembl via mygene
    return out, True


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--input", required=True)
    parser.add_argument("--output", required=True)
    parser.add_argument("--pretrain-prefix", default="20231027_85M")
    parser.add_argument("--pretrain-dir", default=str(ROOT / "work" / "cellplm_assets" / "ckpt" / "ckpt"))
    parser.add_argument("--batch-size", type=int, default=512)
    parser.add_argument("--device", default="auto")
    args = parser.parse_args()

    if args.device == "auto":
        device = "cuda:0" if torch.cuda.is_available() else "cpu"
    else:
        device = args.device

    t0 = time.perf_counter()
    print(f"[CellPLM] Loading {args.input} | device={device} | prefix={args.pretrain_prefix}", flush=True)
    adata_orig = ad.read_h5ad(args.input)
    adata_in, auto_conv = prepare_for_cellplm(adata_orig)
    print(f"  Input shape={adata_in.shape}, ensembl_auto_conversion={auto_conv}", flush=True)

    _orig_torch_load = torch.load
    def _safe_torch_load(*largs, **lkwargs):
        lkwargs.setdefault("map_location", torch.device(device))
        lkwargs.setdefault("weights_only", False)
        return _orig_torch_load(*largs, **lkwargs)
    torch.load = _safe_torch_load

    pipeline = CellEmbeddingPipeline(
        pretrain_prefix=args.pretrain_prefix,
        pretrain_directory=args.pretrain_dir,
    )
    emb_tensor = pipeline.predict(
        adata_in,
        inference_config={"batch_size": args.batch_size},
        ensembl_auto_conversion=auto_conv,
        device=device,
    )
    emb = emb_tensor.detach().cpu().numpy().astype(np.float32)
    if emb.shape[0] != adata_orig.n_obs or not np.isfinite(emb).all():
        raise ValueError(f"Invalid CellPLM embedding shape/values: {emb.shape} vs n_obs={adata_orig.n_obs}")

    elapsed = round(time.perf_counter() - t0, 2)
    out_adata = ad.AnnData(X=emb, obs=adata_orig.obs.copy())
    out_adata.uns["cellplm_meta"] = json.dumps({
        "pretrain_prefix": args.pretrain_prefix,
        "embed_dim": int(emb.shape[1]),
        "device": device,
        "ensembl_auto_conversion": auto_conv,
        "elapsed_seconds": elapsed,
    })
    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    out_adata.write_h5ad(out_path)
    print(f"Saved {out_path}: shape={out_adata.shape}, elapsed={elapsed}s", flush=True)


if __name__ == "__main__":
    main()
