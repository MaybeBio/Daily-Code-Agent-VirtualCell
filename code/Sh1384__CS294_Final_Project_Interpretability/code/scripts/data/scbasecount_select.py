"""scBaseCount (Arc Virtual Cell Atlas) -- step 1: choose a tissue-stratified set of human SRX experiments.

Source (public, anonymous HTTPS; no credentials):
  https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25/
    metadata/GeneFull_Ex50pAS/Homo_sapiens/sample_metadata.parquet     (16,077 human SRX/ERX experiments)
    h5ad/GeneFull_Ex50pAS/Homo_sapiens/<SRX>.h5ad                      (one STARsolo count matrix per experiment)
(the `file_path` column of the metadata still points at gs://arc-scbasecount/, which is not anonymously readable;
 the same objects are served from the bucket above.)

Selection: 10x 3' GEX, single-cell (not nucleus), 1,500-12,000 called cells, a single named tissue (not 'other',
no multi-tissue labels), and no perturbation text that mentions T-cell stimulation (so the atlas is not knowingly
exposed to the activation contrast). Up to --per_tissue experiments per tissue, drawn at random (seed 0).
Writes data/raw/scbasecount/manifest<suffix>.csv and urls<suffix>.txt
(244k build: defaults; 1M build: --per_tissue 15 --suffix _1M).
"""
import argparse
import os

import pandas as pd

BASE = "https://storage.googleapis.com/arc-institute-virtual-cell-atlas/scbasecount/2025-02-25"
p = argparse.ArgumentParser()
p.add_argument("--raw", default="data/raw/scbasecount")
p.add_argument("--per_tissue", type=int, default=3)
p.add_argument("--min_cells", type=int, default=1500)
p.add_argument("--max_cells", type=int, default=12000)
p.add_argument("--seed", type=int, default=0)
p.add_argument("--suffix", default="", help="output suffix, e.g. _1M -> manifest_1M.csv / urls_1M.txt")
a = p.parse_args()

md = pd.read_parquet(f"{a.raw}/metadata/sample_metadata_2025-02-25.parquet")
n0 = len(md)
tis = md["tissue"].astype(str).str.strip()
stim = md["perturbation"].astype(str).str.contains(
    r"CD3|CD28|activat|stimulat|PMA|ionomycin|PHA\b|IL-?2\b|concanavalin", case=False, regex=True)
ok = ((md["tech_10x"] == "3_prime_gex") & (md["cell_prep"] == "single_cell")
      & md["obs_count"].between(a.min_cells, a.max_cells)
      & ~tis.str.contains(";") & ~tis.str.lower().str.contains("other") & ~tis.isin(["unsure", "not specified"])
      & ~stim)
s = md[ok].copy()
s["tissue"] = s["tissue"].str.strip()
print(f"{n0} human experiments in release; {ok.sum()} pass filters; {stim.sum()} excluded for stimulation text")
pick = (s.groupby("tissue", group_keys=False)
        .apply(lambda g: g.sample(min(a.per_tissue, len(g)), random_state=a.seed)))
pick = pick.sort_values(["tissue", "srx_accession"]).reset_index(drop=True)
pick["url"] = [f"{BASE}/h5ad/GeneFull_Ex50pAS/Homo_sapiens/{x}.h5ad" for x in pick["srx_accession"]]
cols = ["srx_accession", "tissue", "disease", "perturbation", "cell_line", "obs_count", "tech_10x", "cell_prep",
        "czi_collection_id", "url"]
pick[cols].to_csv(f"{a.raw}/manifest{a.suffix}.csv", index=False)
with open(f"{a.raw}/urls{a.suffix}.txt", "w") as f:
    f.write("\n".join(pick["url"]) + "\n")
print(f"selected {len(pick)} experiments from {pick['tissue'].nunique()} tissues; "
      f"sum obs_count {pick['obs_count'].sum()}")
print(pick["tissue"].value_counts().to_string())
os.makedirs(f"{a.raw}/h5ad", exist_ok=True)
