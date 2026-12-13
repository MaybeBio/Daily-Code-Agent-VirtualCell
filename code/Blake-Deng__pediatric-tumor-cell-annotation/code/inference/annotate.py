"""Annotate a raw human single-cell H5AD with one published three-seed ensemble."""
import argparse
import json
import tempfile
from pathlib import Path

import anndata as ad
import numpy as np
import pandas as pd
from scipy import sparse
import torch

from extract_embeddings import EXTRACTORS, inference_eligibility
from pipeline_lib import common_mlp, sha256

ROOT = Path(__file__).resolve().parents[1]
MODELS = sorted(p.name for p in (ROOT / "models").iterdir() if p.is_dir())


def panel_counts(input_path, start, stop):
    panel = pd.read_csv(ROOT / "data/gene_panel.tsv", sep="\t", keep_default_na=False)
    panel = panel.set_index("gene_id", verify_integrity=True)
    panel["ensembl_id"] = panel.index
    source = ad.read_h5ad(input_path, backed="r")
    try:
        stop = source.n_obs if stop is None else stop
        if not 0 <= start < stop <= source.n_obs:
            raise ValueError("Expected a nonempty cell interval inside the input")
        if not source.obs_names.is_unique:
            raise ValueError("obs_names must contain unique cell identifiers")
        ids = source.var.get("ensembl_id", source.var_names)
        ids = pd.Index(ids).astype(str).str.split(".", n=1, regex=False).str[0]
        target = panel.index.get_indexer(ids)
        keep = np.flatnonzero(target >= 0)
        if not len(keep):
            raise ValueError("No Ensembl gene IDs match data/gene_panel.tsv")
        matrix = sparse.csr_matrix(source[start:stop].X)
        cell_ids = source.obs_names[start:stop].copy()
    finally:
        source.file.close()
    if not np.isfinite(matrix.data).all() or np.any(matrix.data < 0) or np.any(matrix.data != np.floor(matrix.data)):
        raise ValueError("X must contain raw nonnegative integer counts")
    mapping = sparse.csr_matrix((np.ones(len(keep), np.int32), (keep, target[keep])),
                                shape=(matrix.shape[1], len(panel)))
    counts = (matrix.astype(np.float32) @ mapping).tocsr()
    counts.eliminate_zeros()
    counts.sort_indices()
    return ad.AnnData(counts, obs=pd.DataFrame(index=cell_ids), var=panel)


def checkpoints(folder, config, calibration):
    for seed in config["seeds"]:
        path = folder / "weights" / f"seed_{seed}.pt"
        if sha256(path) != calibration["checkpoint_sha256"][str(seed)]:
            raise ValueError(f"Checksum mismatch: {path.name}")
        ck = torch.load(path, map_location="cpu", weights_only=True)
        if ck["classes"] != calibration["classes"] or ck["seed"] != seed:
            raise ValueError("Checkpoint class order or seed mismatch")
        yield ck


def mean_logits(args, data, cfg, cal, folder):
    params = list(checkpoints(folder, cfg, cal))
    logits = []
    if cfg["variant"] == "frozen":
        embeddings, _ = EXTRACTORS[cfg["backbone"]](args, data)
        if embeddings.shape != (len(data), cfg["embedding_dim"]) or not np.isfinite(embeddings).all():
            raise ValueError("Unexpected embedding shape or nonfinite values")
        for ck in params:
            head = common_mlp(ck["input_dim"], len(cal["classes"]), ck["hidden_dim"], ck["dropout"]).cuda().eval()
            head.load_state_dict(ck["state_dict"])
            batches = []
            with torch.inference_mode():
                for start in range(0, len(data), 4096):
                    batch = torch.as_tensor(embeddings[start:start + 4096], device="cuda", dtype=torch.float32)
                    batches.append(head(batch).float().cpu().numpy())
            logits.append(np.concatenate(batches))
    else:
        from scgpt_arm import Encoder, predict
        encoder = Encoder(args.model_root, args.source, data, cfg["max_tokens"])
        prefixes = encoder.unfreeze()
        base_hash = cfg["asset_sha256"]["checkpoints/whole-human/best_model.pt"]
        expected = {key for key in encoder.model.state_dict() if key.startswith(tuple(prefixes))}
        for ck in params:
            if ck["prefixes"] != prefixes or set(ck["delta"]) != expected or ck["base_checkpoint_sha256"] != base_hash:
                raise ValueError("Fine-tuning checkpoint and base encoder differ")
            encoder.model.load_state_dict(ck["delta"], strict=False)
            head = common_mlp(encoder.width, len(cal["classes"]), ck["hidden_dim"], ck["dropout"]).cuda()
            head.load_state_dict(ck["head"])
            logits.append(predict(encoder, head, np.arange(len(data)), args.batch_size))
    result = np.mean(logits, axis=0, dtype=np.float64)
    if not np.isfinite(result).all():
        raise ValueError("Nonfinite seed-ensemble logits")
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--model", choices=MODELS, required=True)
    parser.add_argument("--model-root", type=Path, required=True, help="Upstream model folder containing checkpoints/ and source/")
    parser.add_argument("--source", type=Path, help="Override the upstream Python source directory")
    parser.add_argument("--input", type=Path, required=True)
    parser.add_argument("--output", type=Path, required=True, help="Output TSV or TSV.GZ")
    parser.add_argument("--start", type=int, default=0, help="First observation, zero-based")
    parser.add_argument("--stop", type=int, help="Exclusive observation end")
    parser.add_argument("--batch-size", type=int)
    parser.add_argument("--workers", type=int, default=2)
    args = parser.parse_args()
    if not torch.cuda.is_available():
        raise RuntimeError("The released encoder inference pipeline requires a CUDA GPU")
    release_name = args.model
    folder = ROOT / "models" / release_name
    cfg = json.loads((folder / "config.json").read_text())
    cal = json.loads((folder / "calibration.json").read_text())
    args.model = cfg["backbone"]
    args.model_root = args.model_root.resolve()
    args.source = (args.source or (args.model_root / cfg["source_subdir"])).resolve()
    args.batch_size = cfg["batch_size"] if args.batch_size is None else args.batch_size
    if args.batch_size <= 0 or args.workers < 1:
        raise ValueError("Batch size and worker count must be positive")
    for rel, expected in cfg["asset_sha256"].items():
        if sha256(args.model_root / rel) != expected:
            raise ValueError(f"Upstream asset checksum mismatch: {rel}")
    for rel, expected in cfg.get("source_sha256", {}).items():
        if sha256(args.source / rel) != expected:
            raise ValueError(f"Upstream source asset checksum mismatch: {rel}")
    data = panel_counts(args.input, args.start, args.stop)
    ok, statuses = inference_eligibility(args, data)
    classes = np.array(cal["classes"])
    probs = np.full((len(data), len(classes)), np.nan)
    if ok.any():
        with tempfile.TemporaryDirectory(prefix="ped-annotation-") as work:
            args.work_dir = Path(work)
            z = mean_logits(args, data[ok].copy(), cfg, cal, folder) / cal["final_temperature"]
        exp = np.exp(z - z.max(axis=1, keepdims=True))
        probs[ok] = exp / exp.sum(axis=1, keepdims=True)
    idx = probs[ok].argmax(axis=1)
    out = pd.DataFrame({"cell_id": data.obs_names.astype(str), "model": release_name,
                        "inference_status": statuses, "predicted_label": "unavailable",
                        "accepted": False, "annotation_prediction": "Unavailable_input",
                        "confidence": np.nan})
    thresholds = np.array([cal["class_acceptance_rules"][c]["threshold"] for c in classes])
    confidence = probs[ok].max(axis=1)
    accept = confidence >= thresholds[idx]
    out.loc[ok, "confidence"] = confidence
    out.loc[ok, "predicted_label"] = classes[idx]
    out.loc[ok, "accepted"] = accept
    out.loc[ok, "annotation_prediction"] = np.where(accept, classes[idx], "Uncertain_or_out_of_scope")
    out = pd.concat([out, pd.DataFrame(probs, columns=["prob__" + c for c in classes])], axis=1)
    args.output.parent.mkdir(parents=True, exist_ok=True)
    out.to_csv(args.output, sep="\t", index=False)


if __name__ == "__main__":
    main()
