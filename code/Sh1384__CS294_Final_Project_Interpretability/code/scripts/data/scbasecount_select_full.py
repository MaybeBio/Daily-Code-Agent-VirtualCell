"""scBaseCount -- manifest of the FULL human release 2025-02-25 for the streaming atlas arm (09_atlas_stream_extract.py).

Every human experiment that is gene expression (tech_10x in 3_prime_gex / 5_prime_gex / multiome / not_applicable;
vdj, feature_barcoding, cellplex, flex, atac and 'other' are excluded), cell_prep single_cell or single_nucleus, any
tissue (including 'other' / multi-tissue / unsure), any size; minus experiments whose `perturbation` text mentions
T-cell stimulation (same regex as scbasecount_select.py), so the atlas stays blind to the activation contrast.
Rows are shuffled once (seed 0) so that shard i = rows i::N is a random subset of experiments.
Writes data/raw/scbasecount/manifest_full.csv.
"""
import pandas as pd

BASE = "https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25"
RAW = "data/raw/scbasecount"
md = pd.read_parquet(f"{RAW}/metadata/sample_metadata_2025-02-25.parquet")
stim = md["perturbation"].astype(str).str.contains(
    r"CD3|CD28|activat|stimulat|PMA|ionomycin|PHA\b|IL-?2\b|concanavalin", case=False, regex=True)
gex = md["tech_10x"].isin(["3_prime_gex", "5_prime_gex", "multiome", "not_applicable"])
prep = md["cell_prep"].isin(["single_cell", "single_nucleus"])
print(f"{len(md)} experiments / {md['obs_count'].sum()} cells in release")
print(f"not GEX: {(~gex).sum()} exp / {md.loc[~gex, 'obs_count'].sum()} cells; "
      f"GEX but cell_prep not sc/sn: {(gex & ~prep).sum()} / {md.loc[gex & ~prep, 'obs_count'].sum()}; "
      f"GEX+prep but stimulation text: {(gex & prep & stim).sum()} / {md.loc[gex & prep & stim, 'obs_count'].sum()}")
s = md[gex & prep & ~stim].copy()
s["tissue"] = s["tissue"].astype(str).str.strip()
s = s.sample(frac=1.0, random_state=0).reset_index(drop=True)
s["url"] = [f"{BASE}/h5ad/GeneFull_Ex50pAS/Homo_sapiens/{x}.h5ad" for x in s["srx_accession"]]
cols = ["srx_accession", "tissue", "disease", "perturbation", "cell_line", "obs_count", "tech_10x", "cell_prep",
        "czi_collection_id", "url"]
s[cols].to_csv(f"{RAW}/manifest_full.csv", index=False)
print(f"manifest_full.csv: {len(s)} experiments, {s['obs_count'].sum()} cells, {s['tissue'].nunique()} tissue labels")
print(s.groupby("tech_10x")["obs_count"].agg(["size", "sum"]).to_string())
print(s.groupby("cell_prep")["obs_count"].agg(["size", "sum"]).to_string())
print(s.groupby("tissue")["obs_count"].agg(["size", "sum"]).sort_values("sum", ascending=False).head(15).to_string())
