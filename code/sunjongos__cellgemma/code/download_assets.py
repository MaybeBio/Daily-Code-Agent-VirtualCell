"""
CellGemma One-Command Local Asset Bootstrapper
==============================================
Downloads everything required to run CellGemma 100% locally inside this folder
(zero global `~/.cache/huggingface` pollution, zero 2.5 GB PyTorch dependency):
  1. Official `llama.cpp` Vulkan GPU inference engine (Windows x64 Vulkan auto-setup)
  2. All 13 Official Google DeepMind Stage-2 `ExpressionDecoders` + Control Cells + Gene KG
  3. Verified Stage-1 `CellGemma E4B` GGUF (`Q6_K` 6.80 GB default, or `--quant Q8_0` / `BF16`)
     with all 20,256 human gene symbols marked `USER_DEFINED` and 15 overflow-sensitive layers in `BF16`.

Usage:
  python download_assets.py
  python download_assets.py --quant Q8_0
"""
import argparse
import concurrent.futures
import json
import os
import shutil
import subprocess
import sys
import time
import urllib.request
import zipfile

if sys.platform == "win32":
    try:
        sys.stdout.reconfigure(encoding="utf-8")
    except Exception:
        pass

BASE_DIR = os.path.dirname(os.path.abspath(__file__))
ENGINE_DIR = os.path.join(BASE_DIR, "engine")
MODELS_DIR = os.path.join(BASE_DIR, "models")
DATA_DIR = os.path.join(BASE_DIR, "data")

QUANT_SPECS = {
    "Q6_K": ("cellgemma-e4b-Q6_K.gguf", 6_700_000_000),
    "Q8_0": ("cellgemma-e4b-Q8_0.gguf", 8_400_000_000),
    "BF16": ("cellgemma-e4b-BF16.gguf", 15_300_000_000),
}

GGUF_REPO = "https://huggingface.co/galinilin/cellgemma-e4b-GGUF/resolve/main"
HF_REPO = "google/cellgemma-e4b"

DECODER_NAMES = [
    "dong", "emeraldbay", "hepg2", "jurkat", "k562", "l1000",
    "norman", "parse", "rpe1", "sciplex", "tahoe", "tisch", "vcc"
]

STAGE2_FILES = [
    "README.md",
    "config.json",
    "generation_config.json",
    "controls_sample.json",
    "kg_sentences.json",
]
for d in DECODER_NAMES:
    STAGE2_FILES.extend([
        f"decoders/{d}/config.json",
        f"decoders/{d}/mean_delta_global.json",
        f"decoders/{d}/model.safetensors",
    ])


def ensure_llama_engine() -> None:
    exe_name = "llama-server.exe" if sys.platform == "win32" else "llama-server"
    exe_path = os.path.join(ENGINE_DIR, exe_name)
    if os.path.exists(exe_path):
        print(f"=== [1/3] Vulkan Engine already installed: {exe_path} ===")
        return

    if sys.platform != "win32":
        print(
            "=== [1/3] Non-Windows OS detected ===\n"
            "Please install `llama.cpp` (`brew install llama.cpp` on macOS or download Linux binary from "
            "https://github.com/ggml-org/llama.cpp/releases) and place/symlink `llama-server` inside `engine/`."
        )
        return

    print("=== [1/3] Downloading Official llama.cpp Windows Vulkan GPU Engine ===")
    os.makedirs(ENGINE_DIR, exist_ok=True)
    req = urllib.request.Request(
        "https://api.github.com/repos/ggml-org/llama.cpp/releases?per_page=5",
        headers={"User-Agent": "CellGemma-Local-Installer/1.0"},
    )
    rels = json.loads(urllib.request.urlopen(req, timeout=20).read().decode("utf-8"))
    dl_url, fname = None, None
    for rel in rels:
        for asset in rel.get("assets", []):
            if asset["name"].endswith("bin-win-vulkan-x64.zip"):
                dl_url = asset["browser_download_url"]
                fname = asset["name"]
                break
        if dl_url:
            break

    if not dl_url:
        raise RuntimeError("Could not find `bin-win-vulkan-x64.zip` in latest llama.cpp releases.")

    zip_path = os.path.join(ENGINE_DIR, fname)
    print(f"  Fetching {fname}...")
    urllib.request.urlretrieve(dl_url, zip_path)
    with zipfile.ZipFile(zip_path, "r") as zf:
        zf.extractall(ENGINE_DIR)
    os.remove(zip_path)
    print(f"  Extracted {len(os.listdir(ENGINE_DIR))} engine files into {ENGINE_DIR}\n")


def download_small_file(rel_path: str) -> str:
    dest = os.path.join(DATA_DIR, rel_path.replace("/", os.sep))
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    if os.path.exists(dest) and os.path.getsize(dest) > 0:
        return f"SKIP {rel_path}"
    url = f"https://huggingface.co/{HF_REPO}/resolve/main/{rel_path}"
    req = urllib.request.Request(url, headers={"User-Agent": "CellGemma-Local-Installer/1.0"})
    with urllib.request.urlopen(req, timeout=120) as resp, open(dest, "wb") as out:
        while True:
            chunk = resp.read(1024 * 1024)
            if not chunk:
                break
            out.write(chunk)
        out.flush()
        os.fsync(out.fileno())
    return f"OK   {rel_path} ({os.path.getsize(dest)/1e6:.2f} MB)"


def download_gguf(quant: str) -> None:
    fname, min_bytes = QUANT_SPECS[quant]
    dest_path = os.path.join(MODELS_DIR, fname)
    url = f"{GGUF_REPO}/{fname}"

    print(f"=== [3/3] Downloading Stage 1 CellGemma E4B ({fname}) ===")
    if os.path.exists(dest_path) and os.path.getsize(dest_path) >= min_bytes:
        print(f"  Already downloaded: {dest_path} ({os.path.getsize(dest_path)/1e9:.3f} GB)")
        return

    curl_bin = "curl.exe" if sys.platform == "win32" else "curl"
    if shutil.which(curl_bin):
        cmd = [curl_bin, "-L", "-C", "-", "--retry", "5", "--retry-delay", "3", "--progress-bar", "-o", dest_path, url]
        print("  Running:", " ".join(cmd), flush=True)
        t1 = time.time()
        res = subprocess.run(cmd)
        if res.returncode != 0:
            sys.exit(res.returncode)
    else:
        print(f"  Streaming {url} -> {dest_path} ...")
        t1 = time.time()
        req = urllib.request.Request(url, headers={"User-Agent": "CellGemma-Local-Installer/1.0"})
        with urllib.request.urlopen(req, timeout=600) as resp, open(dest_path, "wb") as out:
            while True:
                chunk = resp.read(8 * 1024 * 1024)
                if not chunk:
                    break
                out.write(chunk)
            out.flush()
            os.fsync(out.fileno())

    sz = os.path.getsize(dest_path)
    if sz < min_bytes:
        print(f"ERROR: Downloaded file too small ({sz} bytes)", file=sys.stderr)
        sys.exit(1)
    print(f"  GGUF download complete: {sz/1e9:.3f} GB in {time.time() - t1:.1f}s!", flush=True)


def main():
    parser = argparse.ArgumentParser(description="Bootstrap local CellGemma Vulkan engine, decoders, and GGUF weights")
    parser.add_argument("--quant", default="Q6_K", choices=list(QUANT_SPECS.keys()), help="GGUF precision tier (default: Q6_K)")
    args = parser.parse_args()

    os.makedirs(MODELS_DIR, exist_ok=True)
    os.makedirs(DATA_DIR, exist_ok=True)

    ensure_llama_engine()

    print("=== [2/3] Downloading Official Stage 2 ExpressionDecoders & Reference Data ===")
    t0 = time.time()
    with concurrent.futures.ThreadPoolExecutor(max_workers=8) as pool:
        futures = [pool.submit(download_small_file, f) for f in STAGE2_FILES]
        for fut in concurrent.futures.as_completed(futures):
            print(" ", fut.result(), flush=True)
    print(f"  Stage 2 assets ready in {time.time() - t0:.1f}s.\n", flush=True)

    download_gguf(args.quant)
    print("\n✅ All CellGemma assets are ready! Run `python studio_server.py` or `python cellgemma_cli.py test`.")


if __name__ == "__main__":
    main()
