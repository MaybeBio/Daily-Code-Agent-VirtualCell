"""Download the Geneformer package + the selected checkpoint from Hugging Face and install it."""
import os
import subprocess
import sys

from huggingface_hub import snapshot_download

from cgbench.config import cache_dir, load_settings

load_settings("geneformer")
REVISION = os.environ.get("GENEFORMER_REVISION", "1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5")
MODEL = os.environ.get("GENEFORMER_MODEL", "Geneformer-V2-104M")
dest = cache_dir() / "geneformer" / "Geneformer"
snapshot_download(
    "ctheodoris/Geneformer", revision=REVISION, local_dir=str(dest),
    allow_patterns=["geneformer/**", "setup.py", "MANIFEST.in", "requirements.txt", "README.md",
                    f"{MODEL}/**"],
)
subprocess.run([sys.executable, "-m", "pip", "install", "--no-deps", "-e", str(dest)], check=True)
print("Geneformer installed from", dest, "| checkpoint:", dest / MODEL)
