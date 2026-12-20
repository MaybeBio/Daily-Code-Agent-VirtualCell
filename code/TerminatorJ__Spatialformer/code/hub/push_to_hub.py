"""Publish the released SpatialFormer checkpoints to the Hugging Face Hub.

Maintainer script. It builds a staging folder with

* inference-ready copies of the checkpoints (``state_dict`` + hyper-parameters;
  optimizer and scheduler states are dropped, which makes the files ~3x smaller
  and does not change the model; the full training states stay on figshare),
* the training configurations and the gene vocabulary,
* the model card (``hub/model_card.md`` -> ``README.md``),

and uploads it to ``--repo-id`` (default: ``TerminatorJ/SpatialFormer``).

Usage::

    hf auth login                      # once; or export HF_TOKEN=...
    python hub/push_to_hub.py --ckpt-dir /path/to/downloaded/checkpoints \
        --staging-dir /tmp/spatialformer_hub [--dry-run] [--allow-missing]

``--ckpt-dir`` must contain the figshare files renamed to the basenames of the
Hub layout in :data:`spatialformer.checkpoint.RELEASED_CHECKPOINTS`
(``single_input_checkpoint_5k.ckpt``, ``61slides.ckpt``, ``merfish_lung_10k.ckpt``, ...).
"""
import argparse
import os
import shutil
import sys

import torch

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
from spatialformer.checkpoint import HF_REPO_ID, PKG_ROOT, RELEASED_CHECKPOINTS  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
KEEP_KEYS = ("state_dict", "hyper_parameters", "hparams_name", "epoch", "global_step",
             "pytorch-lightning_version")
EXTRA_FILES = {
    "config/_config_train_large_single.json": os.path.join(PKG_ROOT, "config", "_config_train_large_single.json"),
    "config/_config_train_large_pair.json": os.path.join(PKG_ROOT, "config", "_config_train_large_pair.json"),
    "config/PARAMETERS.md": os.path.join(PKG_ROOT, "config", "PARAMETERS.md"),
    "tokenizer/tokenv5.json": os.path.join(PKG_ROOT, "tokenizer", "tokenv5.json"),
    "README.md": os.path.join(HERE, "model_card.md"),
}


def strip_checkpoint(src: str, dst: str) -> dict:
    """Write an inference-only copy of a Lightning checkpoint and verify it."""
    ckpt = torch.load(src, map_location="cpu", weights_only=False)
    out = {k: ckpt[k] for k in KEEP_KEYS if k in ckpt}
    os.makedirs(os.path.dirname(dst), exist_ok=True)
    torch.save(out, dst)
    check = torch.load(dst, map_location="cpu", weights_only=False)
    assert check["state_dict"].keys() == ckpt["state_dict"].keys()
    for k, v in ckpt["state_dict"].items():
        assert torch.equal(check["state_dict"][k], v), k
    assert check.get("hyper_parameters") == ckpt.get("hyper_parameters")
    n_params = sum(v.numel() for v in out["state_dict"].values())
    return {"n_tensors": len(out["state_dict"]), "n_params": n_params,
            "global_step": out.get("global_step"), "hparams": list((out.get("hyper_parameters") or {}).keys()),
            "size_mb": os.path.getsize(dst) / 1e6, "src_mb": os.path.getsize(src) / 1e6}


def stage(ckpt_dir: str, staging_dir: str, allow_missing: bool) -> None:
    os.makedirs(staging_dir, exist_ok=True)
    missing = []
    for name, hub_path in RELEASED_CHECKPOINTS.items():
        src = os.path.join(ckpt_dir, os.path.basename(hub_path))
        dst = os.path.join(staging_dir, hub_path)
        if not os.path.exists(src):
            missing.append(src)
            continue
        if os.path.exists(dst):
            print(f"[skip]  {hub_path} already staged")
            continue
        info = strip_checkpoint(src, dst)
        print(f"[ckpt]  {hub_path:40s} {info['src_mb']:7.0f} MB -> {info['size_mb']:6.0f} MB  "
              f"{info['n_params']/1e6:6.1f}M params  step {info['global_step']}  hparams {info['hparams']}")
    for hub_path, src in EXTRA_FILES.items():
        dst = os.path.join(staging_dir, hub_path)
        os.makedirs(os.path.dirname(dst), exist_ok=True)
        shutil.copyfile(src, dst)
        print(f"[file]  {hub_path}")
    if missing:
        msg = "Missing source checkpoints:\n  " + "\n  ".join(missing)
        if not allow_missing:
            raise SystemExit(msg)
        print("WARNING: " + msg)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--ckpt-dir", required=True, help="folder with the downloaded checkpoints")
    ap.add_argument("--staging-dir", required=True, help="folder that mirrors the Hub repository")
    ap.add_argument("--repo-id", default=HF_REPO_ID)
    ap.add_argument("--allow-missing", action="store_true", help="upload even if some checkpoints are missing")
    ap.add_argument("--dry-run", action="store_true", help="build the staging folder but do not upload")
    ap.add_argument("--commit-message", default="Release SpatialFormer checkpoints")
    args = ap.parse_args()

    stage(args.ckpt_dir, args.staging_dir, args.allow_missing)
    if args.dry_run:
        print(f"Dry run: staged in {args.staging_dir}; nothing uploaded.")
        return

    from huggingface_hub import HfApi

    api = HfApi()
    user = api.whoami()["name"]
    print(f"Logged in as {user}; uploading to https://huggingface.co/{args.repo_id}")
    api.create_repo(args.repo_id, repo_type="model", exist_ok=True)
    api.upload_folder(folder_path=args.staging_dir, repo_id=args.repo_id, repo_type="model",
                      commit_message=args.commit_message)
    print("Done.")


if __name__ == "__main__":
    main()
