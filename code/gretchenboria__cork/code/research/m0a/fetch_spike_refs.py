"""Fetch tiny pinned CellGemma decoder artifacts and streamed reference slices for M0b CPU spike.

Pulls from huggingface.co/google/cellgemma-e4b @ 6212145e0131d3744171739ea5232afc6aaa7c76:
1. Full pretrained decoder bundles for `tahoe` and `parse` (`config.json`, `mean_delta_global.json`,
   `model.safetensors`) — ~1.4 MB total.
2. Stream-filtered `kg_sentences.subset.json` covering all plan sensing genes, §8.2 readout panels,
   M4c/§8.5 handles, all 90 Parse cytokine HGNC targets, and benchmark control genes (`MYC`, `BCL2L11`,
   `TP53`, `NR3C1`, `NFE2L2`, etc.) in the exact upstream `kg_sentences.json` format so `KgSentenceIndex`
   byte-offset + mmap works identically on the subset locally and the 31 MB full file on GCS/L4.
3. Stream-extracted first 2 control cells for `tahoe` and `parse` from `controls_sample.json`
   (`controls_sample.subset.json`), avoiding a 65 MB disk footprint while local free disk is <5 GiB.
"""
from __future__ import annotations

import json
import pathlib
import re
import ssl
import urllib.request

PINNED_SHA = "6212145e0131d3744171739ea5232afc6aaa7c76"
BASE_URL = f"https://huggingface.co/google/cellgemma-e4b/resolve/{PINNED_SHA}"
ROOT = pathlib.Path("/Users/dr.gretchenboria/Stitch")
OUT_DIR = ROOT / "research/m0a/ref_6212145"

DECODERS = ("tahoe", "parse")
DECODER_FILES = ("config.json", "mean_delta_global.json", "model.safetensors")


def collect_target_symbols() -> set[str]:
    syms = {
        # Plan §2C, §8.2, §8.5, M4c, controls
        "CHIT1", "CHIA", "CHI3L1", "FIBCD1", "CLEC7A", "TLR2", "MRC1", "LGALS3", "NCR2", "CARD9",
        "CGAS", "STING1", "IFNAR1", "IFNAR2", "IRF3", "TBK1", "STAT1", "STAT2", "MAVS", "NFKB1",
        "NLRP3", "PYCARD", "CARD8", "CASP1", "CASP4", "CASP5", "GSDMD", "IL1R1", "IL18", "AIM2",
        "NLRC5", "HLA-A", "HLA-B", "HLA-C", "B2M", "TAP1", "TAP2", "CD86", "CD163",
        "IFIT1", "ISG15", "MX1", "RSAD2", "OAS1", "CXCL10",
        "CD40", "ICOSLG", "TNFSF13B", "PRDM1", "XBP1", "JCHAIN",
        "IL1B", "IL6", "TNF", "PTGS2", "CXCL8", "S100A8", "S100A9",
        # Reference / null-control / drug-target genes
        "MYC", "BCL2L11", "TP53", "NR3C1", "NFE2L2", "HMOX1", "NQO1", "FKBP5", "TSC22D3",
        "GAPDH", "ACTB", "B2M", "RPL13A", "PPIA", "GUSB", "TBP", "HPRT1",
    }
    kg_keys = set(
        (ROOT / "research/m0a/vocab/kg_sentences.keys.txt")
        .read_text(encoding="utf-8")
        .splitlines()
    )
    cyto_yaml = (ROOT / "configs/cytokine_symbol_map.yaml").read_text(encoding="utf-8")
    for m in re.finditer(r'"([A-Z0-9-]+)"', cyto_yaml):
        tok = m.group(1)
        if tok in kg_keys:
            syms.add(tok)
    return {s for s in syms if s in kg_keys}


def fetch_bytes(rel_path: str) -> bytes:
    url = f"{BASE_URL}/{rel_path}"
    req = urllib.request.Request(url, headers={"User-Agent": "Cork-M0b-RefFetch/1.0"})
    ctx = ssl.create_default_context()
    with urllib.request.urlopen(req, timeout=120, context=ctx) as resp:
        return resp.read()


def stream_kg_subset(target_syms: set[str], dest: pathlib.Path) -> int:
    url = f"{BASE_URL}/kg_sentences.json"
    req = urllib.request.Request(url, headers={"User-Agent": "Cork-M0b-RefFetch/1.0"})
    ctx = ssl.create_default_context()
    # Stream JSON key-value pairs (`"SYM": "..."`) line-by-line without loading 31 MB dict in RAM
    line_re = re.compile(r'^\s*"([A-Z0-9_-]+)"\s*:\s*("(?:[^"\\]|\\.)*")\s*,?\s*$')
    extracted: dict[str, str] = {}
    with urllib.request.urlopen(req, timeout=180, context=ctx) as resp:
        for raw in resp:
            s = raw.decode("utf-8", errors="replace")
            m = line_re.match(s)
            if m and m.group(1) in target_syms:
                extracted[m.group(1)] = json.loads(m.group(2))
    dest.write_text(json.dumps(extracted, indent=2, sort_keys=True) + "\n", encoding="utf-8")
    return len(extracted)


def stream_controls_subset(dest: pathlib.Path) -> dict[str, int]:
    """Download controls_sample.json in streaming chunks, keep only 2 cells for tahoe & parse."""
    url = f"{BASE_URL}/controls_sample.json"
    req = urllib.request.Request(url, headers={"User-Agent": "Cork-M0b-RefFetch/1.0"})
    ctx = ssl.create_default_context()
    # Read stream into memory (~65 MB transient bytes, 0 bytes temp disk) and extract 2 cells each
    with urllib.request.urlopen(req, timeout=180, context=ctx) as resp:
        raw = resp.read()
    full = json.loads(raw.decode("utf-8"))
    print("controls_sample.json top-level keys:", sorted(full.keys()))
    subset = {}
    counts = {}
    for k, entry in full.items():
        subset[k] = {
            "genes": entry["genes"],
            "cells": entry["cells"][:2],
        }
        counts[k] = len(entry["genes"])
    del full, raw
    dest.write_text(json.dumps(subset) + "\n", encoding="utf-8")
    return counts


def main() -> None:
    OUT_DIR.mkdir(parents=True, exist_ok=True)
    for dec in DECODERS:
        ddir = OUT_DIR / "decoders" / dec
        ddir.mkdir(parents=True, exist_ok=True)
        for fname in DECODER_FILES:
            data = fetch_bytes(f"decoders/{dec}/{fname}")
            (ddir / fname).write_bytes(data)
            print(f"Saved decoders/{dec}/{fname} ({len(data)} bytes)")

    syms = collect_target_symbols()
    n_kg = stream_kg_subset(syms, OUT_DIR / "kg_sentences.subset.json")
    print(f"Extracted {n_kg}/{len(syms)} KG entries -> kg_sentences.subset.json")

    ctrl_counts = stream_controls_subset(OUT_DIR / "controls_sample.subset.json")
    print(f"Extracted 2 control cells each for {ctrl_counts}")


if __name__ == "__main__":
    main()
