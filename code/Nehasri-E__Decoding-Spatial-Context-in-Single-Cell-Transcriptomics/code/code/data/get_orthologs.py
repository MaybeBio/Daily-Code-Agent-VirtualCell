"""Mouse -> human ortholog table for the MERFISH panel genes (needed by Nicheformer).

Tries Ensembl BioMart on three mirrors (one bulk download); if all fail, falls
back to the Ensembl REST API, one request per panel gene (about 1,122 requests,
a few minutes). Writes data/orthologs_mouse_human.csv with columns
mouse_id, human_id, type.

Usage:  python data/get_orthologs.py
"""
import io, time
from pathlib import Path

import anndata as ad
import pandas as pd
import requests

ROOT = Path(__file__).resolve().parents[1]
OUT = ROOT / "data" / "orthologs_mouse_human.csv"
Q = ('<?xml version="1.0" encoding="UTF-8"?><!DOCTYPE Query><Query virtualSchemaName="default" '
     'formatter="TSV" header="1" uniqueRows="1" datasetConfigVersion="0.6">'
     '<Dataset name="mmusculus_gene_ensembl" interface="default">'
     '<Attribute name="ensembl_gene_id"/><Attribute name="hsapiens_homolog_ensembl_gene"/>'
     '<Attribute name="hsapiens_homolog_orthology_type"/></Dataset></Query>')

panel = ad.read_h5ad(ROOT / "data" / "merfish_Zhuang-ABCA-4.h5ad", backed="r").var["gene_identifier"].astype(str).tolist()

df = None
for host in ["https://www.ensembl.org", "https://useast.ensembl.org", "https://asia.ensembl.org"]:
    try:
        r = requests.post(f"{host}/biomart/martservice", data={"query": Q}, timeout=600)
        print(host, r.status_code, repr(r.text[:60]))
        if r.ok and r.text.startswith("Gene stable ID"):
            df = pd.read_csv(io.StringIO(r.text), sep="\t")
            df.columns = ["mouse_id", "human_id", "type"]
            break
    except Exception as e:
        print(host, "failed:", type(e).__name__, e)

if df is None:
    print("BioMart unavailable; using the Ensembl REST API gene by gene")
    rows = []
    s = requests.Session()
    for i, g in enumerate(panel):
        for attempt in range(3):
            try:
                r = s.get(f"https://rest.ensembl.org/homology/id/mus_musculus/{g}",
                          params={"target_species": "homo_sapiens", "type": "orthologues",
                                  "format": "condensed"},
                          headers={"Content-Type": "application/json"}, timeout=60)
                if r.status_code == 429:
                    time.sleep(float(r.headers.get("Retry-After", 2))); continue
                if r.ok:
                    for d in r.json().get("data", []):
                        for h in d.get("homologies", []):
                            rows.append((g, h.get("id"), h.get("type")))
                break
            except Exception:
                time.sleep(2)
        time.sleep(0.07)  # stay under Ensembl's 15 requests/second limit
        if i % 100 == 0:
            print(f"{i}/{len(panel)} genes", flush=True)
    df = pd.DataFrame(rows, columns=["mouse_id", "human_id", "type"])

df = df.dropna(subset=["human_id"])
df.to_csv(OUT, index=False)
one2one = df[df.type == "ortholog_one2one"]
print(f"wrote {OUT}: {len(df):,} rows; panel genes with a one-to-one human ortholog: "
      f"{one2one.mouse_id.isin(panel).sum()} of {len(panel)}")
