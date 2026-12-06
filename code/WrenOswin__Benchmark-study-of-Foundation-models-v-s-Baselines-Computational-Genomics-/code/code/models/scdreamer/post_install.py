"""Clone scDREAMER (not on PyPI) into the cache dir; the notebook adds it to sys.path."""
import subprocess
from cgbench.config import cache_dir, load_settings

load_settings("scdreamer")
COMMIT = "66cbd18e147debf3cf55e8d9825f2bbb8076cfb2"
dest = cache_dir() / "scdreamer" / "scDREAMER"
if not (dest / "scDREAMER").exists():
    dest.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "clone", "https://github.com/Zafar-Lab/scDREAMER.git", str(dest)], check=True)
subprocess.run(["git", "-C", str(dest), "checkout", "-q", COMMIT], check=True)
print("scDREAMER code at", dest)
