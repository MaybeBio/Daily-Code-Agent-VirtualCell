"""Atlas arm, full release (CPU): merge the shards written by 09_atlas_stream_extract.py into the layout that
09_atlas_fit.py expects.

results/acts/<run>/
  tok_L<l>.npy   fp16 [n_tok, 512]   all sampled gene tokens (uniformly thinned to --max_tokens if there are more)
  tok_cell.npy   int32 [n_tok]       row of meta.parquet each token comes from (here: the EXPERIMENT, not the cell --
                                     cells are never stored; 09_atlas_fit only uses it as meta['split'].values[tok_cell])
  tok_gene.npy, tok_val.npy          scGPT gene id / binned input value of each token
  meta.parquet   one row per manifest experiment (manifest order): status, cells read / passing QC, tokens, tissue ...,
                 split in {train, val}: a random --val_frac of the experiments that contributed tokens is held out
                 (held-out tokens for FVU are therefore from experiments never seen in dictionary fitting)
  stream_summary.json
With --delete_shards the shard token files of a layer are removed once that layer's merged file is complete
(progress.jsonl is kept).
"""
import argparse
import glob
import json
import os

import numpy as np
import pandas as pd

p = argparse.ArgumentParser()
p.add_argument("--run", default="atlasFull_scgpt")
p.add_argument("--manifest", default="data/raw/scbasecount/manifest_full.csv")
p.add_argument("--layers", type=int, nargs="+", default=[7, 9])
p.add_argument("--max_tokens", type=int, default=24_000_000)
p.add_argument("--val_frac", type=float, default=0.05)
p.add_argument("--delete_shards", action="store_true")
p.add_argument("--root", default="results")
a = p.parse_args()
out = f"{a.root}/acts/{a.run}"
man = pd.read_csv(a.manifest)

rows = []
for f in sorted(glob.glob(f"{out}/shard_*/progress.jsonl")):
    for line in open(f):
        if line.strip():
            r = json.loads(line)
            r["shard"] = int(f.split("shard_")[1][:2])
            rows.append(r)
prog = pd.DataFrame(rows).drop_duplicates("srx", keep="last")
chunks = sorted({(int(s), int(c)) for s, c in zip(prog["shard"], prog["chunk"]) if c >= 0})
exp = [np.load(f"{out}/shard_{s:02d}/tok_exp_{c:05d}.npy") for s, c in chunks]
n_c = np.array([len(x) for x in exp])
N = int(n_c.sum())
assert N == int(prog["tokens"].sum()), (N, int(prog["tokens"].sum()))
rng = np.random.default_rng(0)
keep = np.ones(N, bool)
if N > a.max_tokens:
    keep[:] = False
    keep[rng.choice(N, a.max_tokens, replace=False)] = True
off = np.concatenate([[0], np.cumsum(n_c)])
n_keep = int(keep.sum())
print(f"{len(prog)} experiments recorded, {len(chunks)} chunks, {N} sampled tokens -> {n_keep} kept", flush=True)

tok_cell = np.concatenate(exp)[keep].astype(np.int32)
meta = man[["srx_accession", "tissue", "disease", "tech_10x", "cell_prep", "obs_count"]].rename(columns={"srx_accession": "srx"})
pg = prog.set_index("row")
for c, fill in (("status", "not processed"), ("n_raw", 0), ("n_qc", 0), ("tokens", 0), ("bytes", 0), ("median_umi", np.nan),
                ("median_genes", np.nan), ("mean_gene_tokens", np.nan), ("shard", -1)):
    v = pg[c].reindex(range(len(man))) if c in pg else pd.Series(index=range(len(man)), dtype=float)
    meta[c] = v.fillna(fill).values if not (isinstance(fill, float) and np.isnan(fill)) else v.values
for c in ("n_raw", "n_qc", "tokens", "bytes", "shard"):
    meta[c] = meta[c].astype(np.int64)
meta["tokens_kept"] = np.bincount(tok_cell, minlength=len(man))
has = np.where(meta["tokens_kept"].values > 0)[0]
val = rng.choice(has, int(round(a.val_frac * len(has))), replace=False)
meta["split"] = "train"
meta.loc[val, "split"] = "val"
meta["tissue"] = meta["tissue"].astype(str)
meta.to_parquet(f"{out}/meta.parquet")
np.save(f"{out}/tok_cell.npy", tok_cell)
for nm in ("gene", "val"):
    np.save(f"{out}/tok_{nm}.npy", np.concatenate([np.load(f"{out}/shard_{s:02d}/tok_{nm}_{c:05d}.npy") for s, c in chunks])[keep])
is_val = (meta["split"] == "val").values[tok_cell]
print(f"experiments with tokens {len(has)} (val {len(val)}); tokens train {int((~is_val).sum())} val {int(is_val.sum())}", flush=True)

for l in a.layers:
    mm = np.lib.format.open_memmap(f"{out}/tok_L{l}.npy", mode="w+", dtype=np.float16, shape=(n_keep, 512))
    w = 0
    for i, (s, c) in enumerate(chunks):
        x = np.load(f"{out}/shard_{s:02d}/tok_L{l}_{c:05d}.npy")
        assert len(x) == n_c[i], (s, c, len(x), n_c[i])
        x = x[keep[off[i]:off[i + 1]]]
        mm[w:w + len(x)] = x
        w += len(x)
    assert w == n_keep
    mm.flush()
    del mm
    chk = np.load(f"{out}/tok_L{l}.npy", mmap_mode="r")
    assert chk.shape == (n_keep, 512) and np.isfinite(chk[:: max(1, n_keep // 2000)].astype(np.float32)).all()
    print(f"layer {l}: wrote {chk.shape}", flush=True)
    if a.delete_shards:
        for s, c in chunks:
            os.remove(f"{out}/shard_{s:02d}/tok_L{l}_{c:05d}.npy")

ok = meta["status"] == "ok"
st = meta["status"].str.replace(r"(download failed|error: \w+|unreadable: \w+).*", r"\1", regex=True)
bt = meta.groupby("tissue").agg(experiments=("srx", "size"), cells_qc=("n_qc", "sum"), tokens_kept=("tokens_kept", "sum"))
summary = dict(
    release="scBaseCount 2025-02-25, GeneFull_Ex50pAS, Homo_sapiens (streamed, never stored)",
    experiments_in_manifest=int(len(man)), cells_in_manifest=int(man["obs_count"].sum()),
    experiments_attempted=int((meta["status"] != "not processed").sum()), experiments_ok=int(ok.sum()),
    experiments_with_tokens=int(len(has)), status_counts=st.value_counts().to_dict(),
    cells_read=int(meta["n_raw"].sum()), cells_pass_qc=int(meta["n_qc"].sum()),
    gb_downloaded=float(meta["bytes"].sum() / 1e9),
    tokens_sampled=N, tokens_kept=n_keep, tokens_train=int((~is_val).sum()), tokens_val=int(is_val.sum()),
    experiments_val=int(len(val)), n_tissue_labels_with_tokens=int((bt["tokens_kept"] > 0).sum()),
    cells_qc_by_cell_prep=meta.groupby("cell_prep")["n_qc"].sum().to_dict(),
    cells_qc_by_tech=meta.groupby("tech_10x")["n_qc"].sum().to_dict(),
    by_tissue=bt.sort_values("cells_qc", ascending=False).to_dict("index"),
    median_of_experiment_median_umi=float(meta.loc[ok, "median_umi"].median()),
    median_of_experiment_median_genes=float(meta.loc[ok, "median_genes"].median()),
    mean_gene_tokens_per_cell=float((meta.loc[ok, "mean_gene_tokens"] * meta.loc[ok, "n_qc"]).sum() / meta.loc[ok, "n_qc"].sum()),
)
json.dump(summary, open(f"{out}/stream_summary.json", "w"), indent=1)
print(json.dumps({k: v for k, v in summary.items() if k != "by_tissue"}, indent=1))
print("DONE", flush=True)
