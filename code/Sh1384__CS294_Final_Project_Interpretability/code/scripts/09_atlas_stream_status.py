"""Atlas arm, full release: progress / final accounting of the streaming extraction (reads shard_*/progress.jsonl)."""
import argparse
import glob
import json

import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--run", default="atlasFull_scgpt")
p.add_argument("--manifest", default="data/raw/scbasecount/manifest_full.csv")
p.add_argument("--root", default="results")
a = p.parse_args()
man = pd.read_csv(a.manifest)
rows = []
for f in sorted(glob.glob(f"{a.root}/acts/{a.run}/shard_*/progress.jsonl")):
    sh = int(f.split("shard_")[1][:2])
    for line in open(f):
        if line.strip():
            r = json.loads(line)
            r["shard"] = sh
            rows.append(r)
d = pd.DataFrame(rows).drop_duplicates("srx", keep="last")
ok = d["status"] == "ok"
st = d["status"].str.replace(r"(download failed|error: \w+|unreadable: \w+).*", r"\1", regex=True)
print(f"experiments recorded {len(d)} / {len(man)} ({d['obs_count'].sum() / man['obs_count'].sum():.1%} of manifest cells); "
      f"ok {ok.sum()}; cells read {d['n_raw'].sum():,}; pass QC {d['n_qc'].sum():,} ({d['n_qc'].sum() / max(d['n_raw'].sum(), 1):.1%}); "
      f"tokens {d['tokens'].sum():,}; downloaded {d['bytes'].sum() / 1e9:.1f} GB")
print(st.value_counts().to_string())
g = d.groupby("shard").agg(n=("srx", "size"), raw=("n_raw", "sum"), qc=("n_qc", "sum"), tok=("tokens", "sum"),
                           gb=("bytes", lambda x: x.sum() / 1e9), hours=("t_end", lambda x: x.max() / 3600))
n_sh = len(glob.glob(f"{a.root}/acts/{a.run}/shard_*"))
todo = man.groupby(man.index % n_sh)["obs_count"].sum()  # shard i = manifest rows i::n_shards
g["cells_per_s"] = (g["raw"] / (g["hours"] * 3600)).round(0)
g["frac_cells_done"] = (d.groupby("shard")["obs_count"].sum() / todo).round(3)
g["eta_h"] = (g["hours"] * (1 / g["frac_cells_done"] - 1)).round(2)
print(g.round(2).to_string())
