"""Download official Geneformer/scGPT assets from a public Hugging Face mirror."""
import hashlib
import json
from pathlib import Path

import requests

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled/models")
MIRROR = "https://hf-mirror.com"


def download(repo, path, output, skip_lfs=False):
    output.parent.mkdir(parents=True, exist_ok=True)
    if output.exists() and output.stat().st_size > 0:
        return output
    url = f"{MIRROR}/{repo}/resolve/main/{path}"
    with requests.get(url, stream=True, timeout=120) as r:
        r.raise_for_status()
        with output.open("wb") as f:
            for chunk in r.iter_content(1024 * 1024):
                f.write(chunk)
    return output


def sha(path):
    h = hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


def main():
    manifest = {}
    for repo, filename in [("perturblab/scgpt-continual-pretrained", "best_model.pt"),
                           ("perturblab/scgpt-continual-pretrained", "args.json"),
                           ("perturblab/scgpt-continual-pretrained", "vocab.json")]:
        out = BASE / "scgpt_continual" / filename
        download(repo, filename, out)
        manifest[str(out.relative_to(BASE))] = {"source": f"{MIRROR}/{repo}/{filename}",
                                               "bytes": out.stat().st_size, "sha256": sha(out)}
    repo = "ctheodoris/Geneformer"
    r = requests.get(f"{MIRROR}/api/models/{repo}/tree/main?recursive=1", timeout=60)
    r.raise_for_status()
    for entry in r.json():
        path = entry["path"]
        if entry["type"] != "file" or entry.get("size", 0) > 2_000_000:
            continue
        if path in ["config.json", "generation_config.json", "model.safetensors", "training_args.bin"]:
            continue
        if path.endswith((".py", ".json", ".md", ".txt", ".yaml", ".yml")) or path in ["setup.py", "MANIFEST.in"]:
            out = BASE / "geneformer_repo" / path
            download(repo, path, out)
    for filename in ["config.json", "generation_config.json", "model.safetensors", "training_args.bin"]:
        out = BASE / "geneformer_v2_104m" / filename
        download(repo, f"Geneformer-V2-104M/{filename}", out)
        manifest[str(out.relative_to(BASE))] = {"source": f"{MIRROR}/{repo}/Geneformer-V2-104M/{filename}",
                                               "bytes": out.stat().st_size, "sha256": sha(out)}
    (BASE / "foundation_manifest.json").write_text(json.dumps(manifest, indent=2))
    print(json.dumps({k: v["bytes"] for k, v in manifest.items()}, indent=2))


if __name__ == "__main__":
    main()
