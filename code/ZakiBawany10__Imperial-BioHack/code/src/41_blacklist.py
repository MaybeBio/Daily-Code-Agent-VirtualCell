"""Packet B6 — hard blacklist + soft down-weight list.

Uses the FULL HGNC set (all locus types — the atlas has non-coding genes too).
Histone patterns only count if HGNC puts the gene in a histone gene group, so
H3*/H4* can't catch real genes (e.g. H3P*, H4C* pseudo vs real is handled by group).

Writes: scores/blacklist.txt, scores/blacklist_counts.csv, ref/soft_downweight.txt
"""
import re
from pathlib import Path

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
DATA, REF, SCORES = ROOT / "data", ROOT / "ref", ROOT / "scores"

# data/ copy if present, else the committed gzip in ref/cache/ (so it rebuilds on any clone)
_hg = DATA / "hgnc_complete_set.txt"
hg = pd.read_csv(_hg if _hg.exists() else REF / "cache" / "hgnc_complete_set.txt.gz",
                 sep="\t", dtype=str, low_memory=False)
hg = hg[(hg.status == "Approved") & hg.ensembl_gene_id.fillna("").str.match(r"^ENSG\d{11}$")]
hg["gene_group"] = hg.gene_group.fillna("")
is_histone = hg.gene_group.str.contains("histone", case=False)
# RPS6KA*/RPS6KB* are kinases (RSK/S6K) — real targets, not ribosomal. RPS19BP1 is nucleolar.
not_ribo_kinase = ~hg.symbol.str.match(r"^(RPS6K|RPS19BP1$)")

RULES = [  # class, pattern, regex on symbol, extra mask
    ("ribosomal", "RPL*", r"^RPL", None),
    ("ribosomal", "RPS*", r"^RPS", not_ribo_kinase),
    ("mitochondrial", "MT-*", r"^MT-", None),
    ("haemoglobin", "HBA*", r"^HBA", None),
    ("haemoglobin", "HBB*", r"^HBB", None),
    ("haemoglobin", "HBD", r"^HBD$", None),
    ("histone", "H1-*", r"^H1-", is_histone),
    ("histone", "H2A*", r"^H2A", is_histone),
    ("histone", "H2B*", r"^H2B", is_histone),
    ("histone", "H3*", r"^H3", is_histone),
    ("histone", "H4*", r"^H4", is_histone),
    ("immunoglobulin", "IGH*", r"^IGH", None),
    ("immunoglobulin", "IGK*", r"^IGK", None),
    ("immunoglobulin", "IGL*", r"^IGL", None),
    ("HLA", "HLA-*", r"^HLA-", None),
    ("lncRNA", "LINC*", r"^LINC", None),
    ("antisense", "*-AS1", r"-AS1$", None),
]

removed, counts = set(), []
for cls, pat, rx, extra in RULES:
    m = hg.symbol.str.contains(rx, regex=True)
    if extra is not None:
        m &= extra
    ids = set(hg.loc[m, "ensembl_gene_id"]) - removed  # count each gene once
    removed |= ids
    counts.append({"class": cls, "pattern": pat, "n_removed": len(ids)})
    print(f"{pat:8s} {len(ids):5d}  e.g. {hg.loc[m, 'symbol'].head(4).tolist()}")

# What histone-looking symbols did we SPARE? (eye check)
spared = hg[hg.symbol.str.match(r"^(H1-|H2A|H2B|H3|H4)") & ~is_histone].symbol.tolist()
print("spared non-histone H* symbols:", spared)

# Protect known targets — must never be blacklisted
known = {"TNF", "TNFSF15", "ITGA4", "ITGB7", "IL23A", "IL12B", "JAK1", "JAK2", "JAK3",
         "S1PR1", "IL6ST", "OSMR", "IL11", "IL7R"}
assert not (set(hg[hg.ensembl_gene_id.isin(removed)].symbol) & known)

SCORES.mkdir(exist_ok=True)
(SCORES / "blacklist.txt").write_text("\n".join(sorted(removed)) + "\n")
pd.DataFrame(counts).to_csv(SCORES / "blacklist_counts.csv", index=False)
print(f"blacklist: {len(removed)} Ensembl IDs")

# ---------------------------------------------------------------- soft down-weight
cache = DATA / "msigdb_hallmark_2020.csv"
if not cache.exists() and (REF / "cache" / "msigdb_hallmark_2020.csv").exists():
    cache = REF / "cache" / "msigdb_hallmark_2020.csv"
if cache.exists():
    lib = pd.read_csv(cache).groupby("term").symbol.apply(list).to_dict()
else:
    import gseapy
    lib = gseapy.get_library("MSigDB_Hallmark_2020")
    pd.DataFrame([(k, g) for k, v in lib.items() for g in v], columns=["term", "symbol"]).to_csv(cache, index=False)

SETS = ["Interferon Alpha Response", "Interferon Gamma Response",
        "Inflammatory Response", "TNF-alpha Signaling via NF-kB"]
missing = [s for s in SETS if s not in lib]
assert not missing, f"hallmark sets not found: {missing}; available e.g. {list(lib)[:10]}"
syms = {g.upper() for s in SETS for g in lib[s]}

# symbol -> Ensembl, via approved symbol, then previous/alias symbols
sym2ens = dict(zip(hg.symbol.str.upper(), hg.ensembl_gene_id))
for col in ("prev_symbol", "alias_symbol"):
    for ens, v in zip(hg.ensembl_gene_id, hg[col].fillna("")):
        for s in v.replace('"', "").split("|"):
            if s:
                sym2ens.setdefault(s.upper(), ens)
mapped = sorted({sym2ens[s] for s in syms if s in sym2ens})
unmapped = sorted(s for s in syms if s not in sym2ens)
print(f"soft down-weight: {len(syms)} symbols -> {len(mapped)} Ensembl IDs; unmapped {unmapped}")
assert len(mapped) / len(syms) >= 0.95
(REF / "soft_downweight.txt").write_text("\n".join(mapped) + "\n")
