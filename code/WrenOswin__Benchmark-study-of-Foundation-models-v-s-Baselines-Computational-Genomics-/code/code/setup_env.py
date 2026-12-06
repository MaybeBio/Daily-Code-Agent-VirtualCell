"""Create the Python environment + Jupyter kernel for one or more model folders.

Usage (in the code/ folder, any Python >= 3.9 with `pip install uv`):

    python setup_env.py scgpt            # one model
    python setup_env.py all              # every model folder that supports this OS
    python setup_env.py scgpt --recreate # wipe and rebuild
    python setup_env.py tasks            # the shared evaluation env (recipe in Tasks/)

Each ``code/models/<model>/`` folder holds the recipe:

    python-version             e.g. "3.11"
    requirements-torch.txt     (optional) installed first, e.g. a CUDA build of torch
    requirements.txt           regular dependencies
    requirements-nodeps.txt    (optional) installed with --no-deps (packages with stale pins)
    platforms                  (optional) "windows", "linux" or "windows,linux"

Environments live in CGBENCH_ENVS_DIR (default ``~/.cgbench/envs/<model>``), outside
OneDrive, and each gets a Jupyter kernel named ``cgbench-<model>`` that the model's
notebook is already set to use.
"""
from __future__ import annotations

import argparse
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

CODE = Path(__file__).resolve().parent   # the code/ folder
MODELS = CODE / "models"
TASKS = CODE / "Tasks"   # recipe for the shared "tasks" (evaluation) env
COMMON = CODE / "common"
IS_WIN = os.name == "nt"
PLATFORM = "windows" if IS_WIN else "linux"


def envs_dir() -> Path:
    return Path(os.environ.get("CGBENCH_ENVS_DIR", Path.home() / ".cgbench" / "envs"))


def env_python(env: Path) -> Path:
    return env / ("Scripts/python.exe" if IS_WIN else "bin/python")


def _uv_cmd() -> list[str]:
    """`python -m uv` if uv is pip-installed here, else a `uv` binary on PATH (e.g. in WSL)."""
    import importlib.util

    if importlib.util.find_spec("uv") is not None:
        return [sys.executable, "-m", "uv"]
    exe = shutil.which("uv") or str(Path.home() / ".local" / "bin" / "uv")
    if not Path(exe).exists():
        raise SystemExit("uv not found. Install it: `pip install uv` (Windows) or "
                         "`curl -LsSf https://astral.sh/uv/install.sh | sh` (Linux/WSL).")
    return [exe]


def uv(*args: str) -> None:
    print("  $ uv " + " ".join(args), flush=True)
    subprocess.run([*_uv_cmd(), *args], check=True)


def supported(model_dir: Path) -> bool:
    f = model_dir / "platforms"
    if not f.exists():
        return True
    return PLATFORM in {p.strip() for p in f.read_text().replace("\n", ",").split(",")}


def setup(model: str, recreate: bool = False) -> None:
    mdir = TASKS if model == "tasks" else MODELS / model
    if not mdir.is_dir():
        raise SystemExit(f"No such model folder: {mdir}")
    if not supported(mdir):
        print(f"[{model}] skipped: not supported on {PLATFORM} (see {mdir / 'platforms'})")
        return
    env = envs_dir() / model
    pyver = (mdir / "python-version").read_text().strip() if (mdir / "python-version").exists() else "3.11"
    print(f"\n[{model}] env: {env}  (python {pyver})")
    if recreate and env.exists():
        shutil.rmtree(env)
    if not env_python(env).exists():
        uv("venv", "--python", pyver, "--seed", str(env))
    py = str(env_python(env))
    torch_req = mdir / "requirements-torch.txt"
    if torch_req.exists():
        if sys.platform == "darwin":
            # the CUDA package index has no macOS builds: install the same pins from PyPI instead
            pins = [ln.split("#")[0].strip() for ln in torch_req.read_text().splitlines()]
            uv("pip", "install", "--python", py, *[p for p in pins if p and not p.startswith("-")])
        else:
            uv("pip", "install", "--python", py, "-r", str(torch_req))
    if (mdir / "requirements.txt").exists():
        uv("pip", "install", "--python", py, "-r", str(mdir / "requirements.txt"))
    if (mdir / "requirements-nodeps.txt").exists():
        uv("pip", "install", "--python", py, "--no-deps", "-r", str(mdir / "requirements-nodeps.txt"))
    uv("pip", "install", "--python", py, "-e", str(COMMON), "ipykernel")
    kernel = f"cgbench-{model}"
    subprocess.run([py, "-m", "ipykernel", "install", "--user", "--name", kernel,
                    "--display-name", f"cgbench: {model}"], check=True)
    post = mdir / "post_install.py"
    if post.exists():
        subprocess.run([py, str(post)], check=True, cwd=str(mdir))
    print(f"[{model}] ready -> kernel '{kernel}'")


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("models", nargs="+", help="model folder name(s) or 'all'")
    ap.add_argument("--recreate", action="store_true")
    a = ap.parse_args()
    names = sorted(p.name for p in MODELS.iterdir() if p.is_dir()) if a.models == ["all"] else a.models
    failed = []
    for m in names:
        try:
            setup(m, a.recreate)
        except subprocess.CalledProcessError as e:
            print(f"[{m}] FAILED: {e}")
            failed.append(m)
    if failed:
        raise SystemExit(f"Failed: {', '.join(failed)}")
    print("\nKernels:", json.dumps(names))


if __name__ == "__main__":
    main()
