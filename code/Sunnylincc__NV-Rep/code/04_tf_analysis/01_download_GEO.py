"""Step 1. List and download the processed supplementary files for the
Tran et al. 2019 RGC optic nerve crush (ONC) dataset from GEO.

GSE137400 is a SuperSeries. The sub-series we need:
    GSE137398  10x RGCs, control ("Ct") and after crush ("Cr"), several time points
    GSE133382  adult RGC atlas (control only), optional

Usage (PowerShell, inside the nvrep conda environment):
    python 01_download_GEO.py            # only LIST the files and their sizes
    python 01_download_GEO.py --download # download everything that was listed

Files are saved to OUT_DIR below. Nothing in the Fig. 6 folder is touched.
"""
import _paths as _P  # shared folders, see _paths.py
import re
import sys
import urllib.request
from pathlib import Path

OUT_DIR = (_P.ROOT / "data")
SERIES = ["GSE137398", "GSE133382"]


def suppl_url(gse: str) -> str:
    stub = gse[:-3] + "nnn"  # GSE137398 -> GSE137nnn
    return f"https://ftp.ncbi.nlm.nih.gov/geo/series/{stub}/{gse}/suppl/"


def list_files(gse: str):
    url = suppl_url(gse)
    html = urllib.request.urlopen(url, timeout=60).read().decode("utf-8", "ignore")
    names = sorted(set(re.findall(r'href="([^"?/][^"]*)"', html)))
    names = [n for n in names if not n.startswith("http") and n != "../"]
    out = []
    for n in names:
        req = urllib.request.Request(url + n, method="HEAD")
        try:
            size = int(urllib.request.urlopen(req, timeout=60).headers.get("Content-Length", 0))
        except Exception:
            size = -1
        out.append((n, size, url + n))
    return out


def download(url: str, dest: Path) -> None:
    if dest.exists() and dest.stat().st_size > 0:
        print(f"  already present, skipped: {dest.name}")
        return
    tmp = dest.with_suffix(dest.suffix + ".part")
    with urllib.request.urlopen(url, timeout=600) as r, open(tmp, "wb") as f:
        total = int(r.headers.get("Content-Length", 0))
        done = 0
        while True:
            chunk = r.read(1 << 20)
            if not chunk:
                break
            f.write(chunk)
            done += len(chunk)
            if total:
                print(f"\r  {dest.name}: {done/1e6:,.0f} / {total/1e6:,.0f} MB", end="")
    print()
    tmp.rename(dest)


if __name__ == "__main__":
    do_download = "--download" in sys.argv
    for gse in SERIES:
        print(f"\n=== {gse}  ({suppl_url(gse)})")
        try:
            files = list_files(gse)
        except Exception as e:
            print(f"  could not list files: {e}")
            continue
        if not files:
            print("  no supplementary files found")
        for name, size, url in files:
            print(f"  {name:70s} {size/1e6:10,.1f} MB")
        if do_download:
            dest_dir = OUT_DIR / gse
            dest_dir.mkdir(parents=True, exist_ok=True)
            for name, _, url in files:
                download(url, dest_dir / name)
    if not do_download:
        print("\nListing only. Re-run with --download to fetch the files.")
