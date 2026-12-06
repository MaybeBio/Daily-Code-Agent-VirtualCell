"""Clone the UCE repository (model code + figshare download helpers) into the cache dir."""
import subprocess
from cgbench.config import cache_dir, load_settings

load_settings("uce")
COMMIT = "9c416007be15ad6753dc84af4468c1dc10421ab9"
dest = cache_dir() / "uce" / "UCE"
if not (dest / "model.py").exists():
    dest.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(["git", "clone", "https://github.com/snap-stanford/UCE.git", str(dest)], check=True)
subprocess.run(["git", "-C", str(dest), "checkout", "-q", COMMIT], check=True)
print("UCE code at", dest)
