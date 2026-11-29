"""
download_cohorts.py
Fast multi-threaded HTTP Range downloader for public human scRNA-seq cohorts (GEO/GitHub).
"""
import concurrent.futures
import os
import sys
import time
import urllib.request

HEADERS = {"User-Agent": "Mozilla/5.0"}


def fetch_chunk(url: str, start: int, end: int, retries: int = 8) -> bytes:
    for attempt in range(retries):
        try:
            req = urllib.request.Request(url, headers={**HEADERS, "Range": f"bytes={start}-{end}"})
            with urllib.request.urlopen(req, timeout=60) as r:
                data = r.read()
                if len(data) == (end - start + 1):
                    return data
        except Exception:
            if attempt == retries - 1:
                raise
            time.sleep(3.0 * (attempt + 1))
    raise RuntimeError(f"Failed range {start}-{end}")


def download_parallel(url: str, dest: str, n_chunks: int = 8):
    os.makedirs(os.path.dirname(dest), exist_ok=True)
    req = urllib.request.Request(url, method="HEAD", headers=HEADERS)
    with urllib.request.urlopen(req, timeout=20) as r:
        total = int(r.headers["Content-Length"])
    if os.path.exists(dest) and os.path.getsize(dest) == total:
        print(f"  [SKIP] {os.path.basename(dest)} already complete ({total/1e6:.2f} MB)", flush=True)
        return
    t0 = time.time()
    chunk_sz = max(256 * 1024, (total + n_chunks - 1) // n_chunks)
    ranges = []
    pos = 0
    while pos < total:
        end = min(total - 1, pos + chunk_sz - 1)
        ranges.append((pos, end))
        pos = end + 1

    parts = [None] * len(ranges)
    with concurrent.futures.ThreadPoolExecutor(max_workers=n_chunks) as ex:
        futs = {ex.submit(fetch_chunk, url, s, e): i for i, (s, e) in enumerate(ranges)}
        for fut in concurrent.futures.as_completed(futs):
            parts[futs[fut]] = fut.result()

    tmp = dest + ".part"
    with open(tmp, "wb") as f:
        for p in parts:
            f.write(p)
    os.replace(tmp, dest)
    dt = time.time() - t0
    print(f"  [OK]   {os.path.basename(dest)} ({total/1e6:.2f} MB in {dt:.1f}s, {total/1e6/max(dt,0.1):.2f} MB/s)", flush=True)


if __name__ == "__main__":
    out_dir = r"D:\探索\data\Pancreas_Baron_GSE84133"
    baron_files = [
        ("GSM2230757_human1_umifm_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230757/suppl/GSM2230757_human1_umifm_counts.csv.gz"),
        ("GSM2230758_human2_umifm_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230758/suppl/GSM2230758_human2_umifm_counts.csv.gz"),
        ("GSM2230759_human3_umifm_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230759/suppl/GSM2230759_human3_umifm_counts.csv.gz"),
        ("GSM2230760_human4_umifm_counts.csv.gz", "https://ftp.ncbi.nlm.nih.gov/geo/samples/GSM2230nnn/GSM2230760/suppl/GSM2230760_human4_umifm_counts.csv.gz"),
    ]
    print("=== Downloading Baron et al. (2016) Human Pancreas GSE84133 (4 donors) ===", flush=True)
    for fn, url in baron_files:
        download_parallel(url, os.path.join(out_dir, fn), n_chunks=3)
        time.sleep(2.0)
    print("ALL 4 BARON HUMAN PANCREAS DONORS DOWNLOADED.", flush=True)
