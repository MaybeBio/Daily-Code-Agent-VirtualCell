"""Download Geneformer V2-104M weights from HuggingFace (mirror-aware)."""
import os, sys, argparse
ap = argparse.ArgumentParser()
ap.add_argument("--repo", default="ctheodoris/Geneformer")
ap.add_argument("--subfolder", default="Geneformer-V2-104M")
ap.add_argument("--dest", default="/root/autodl-tmp/models")
args = ap.parse_args()
local_dir = os.path.join(args.dest, "Geneformer-V2-104M")
if os.path.exists(os.path.join(local_dir, "model.safetensors")):
    print("model already present:", local_dir)
    sys.exit(0)
os.environ.setdefault("HF_ENDPOINT", "https://hf-mirror.com")
from huggingface_hub import snapshot_download
os.makedirs(args.dest, exist_ok=True)
p = snapshot_download(repo_id=args.repo, allow_patterns=[args.subfolder + "/*"], local_dir=args.dest,
                      local_dir_use_symlinks=False, resume_download=True)
print("downloaded to", p)
print("model dir:", local_dir)
