#!/usr/bin/env python
"""Write the counts of the June 2026 mouse splicing catalog to one table.

The catalog is the set of junctions, ATSEs, genes and cells in the model-ready files that LeafletFA and SpliceVI
were trained on (MODEL_INPUT/20260526, files dated 2026-06-17). Every count is read from the log of the job that
produced it, or counted from a file of that build. Nothing is recomputed from raw data, so this runs in about a
minute on a login node.

    python catalog_numbers.py config/mouse_smartseq2.yaml --out catalog_numbers_mouse_smartseq2.tsv

Columns of the table: name (the macro name used in the SpliceVI and LeafletFA number ledgers), value, description,
source (file the value was read from), source_md5.

The script stops with an error if a log line it expects is missing, or if two sources that should agree do not.
"""
import argparse
import gzip
import hashlib
import os
import re
import sys

import h5py
import yaml

# Logs and files of the build of record, relative to the working directory in the config (key: wd).
PROC = "ATSE_mapper/junction_processing_20260511"
BUILD = "MODEL_INPUT/20260526"
MERGE_LOG = f"{PROC}/logs/junc_merge_15915229.out"          # pipelines/01_junctions/03_merge.sh
ATSE_LOG = f"{PROC}/logs/atsemap_15915608.out"              # pipelines/02_atsemapper/04_run_atsemapper.py
ALIGN_LOG = f"{BUILD}/align_16554847.out"                   # pipelines/04_align/align_splice_ge.py
FILTER_LOG = f"{BUILD}/filter_aligned_rerun_17388363.out"   # pipelines/04_align/09b_filter_aligned.py
SPLICE_H5AD = f"{BUILD}/splice_adata_aligned_filtered_minCells75_minJuncs500_2026-06-17.h5ad"
GE_H5AD = f"{BUILD}/ge_adata_aligned_filtered_minCells75_minJuncs500_2026-06-17.h5ad"
JUNCTION_BED = f"{BUILD}/junctions_filtered_minCells75_minJuncs500_2026-06-17.bed"
# In this repository (relative to GenomeBiology_Submission2026/).
INPUT_LIST = "pipelines/01_junctions/frozen_inputs/mouse_smartseq2_junction_files_2026-05-11.txt.gz"
OMITTED = "figures/supplemental/data_quality/allen_omitted_cells/omitted_cells_list.tsv"


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for block in iter(lambda: f.read(1 << 20), b""):
            h.update(block)
    return h.hexdigest()


def to_int(text):
    return int(text.replace(",", ""))


def find(text, pattern, path, which=0):
    """Return the capture groups of the match number `which` of `pattern` in `text`; stop if it is missing."""
    matches = re.findall(pattern, text, flags=re.M)
    if len(matches) <= which:
        sys.exit(f"ERROR: expected line not found in {path}\n  pattern: {pattern}")
    m = matches[which]
    return m if isinstance(m, tuple) else (m,)


def categorical_counts(h5, column):
    """Counts per category of an AnnData obs column, read from the h5ad without loading the matrix."""
    g = h5["obs"][column]
    cats = [c.decode() if isinstance(c, bytes) else c for c in g["categories"][:]]
    codes = g["codes"][:]
    return {cat: int((codes == i).sum()) for i, cat in enumerate(cats)}


def n_rows(h5, axis):
    """Number of rows of obs or var in an h5ad (the index column is named in the group attributes)."""
    g = h5[axis]
    return len(g[g.attrs["_index"]])


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("config", help="dataset config, config/mouse_smartseq2.yaml")
    ap.add_argument("--out", default="catalog_numbers_mouse_smartseq2.tsv")
    args = ap.parse_args()

    cfg = yaml.safe_load(open(args.config))
    wd = cfg["wd"]
    repo = os.path.dirname(os.path.dirname(os.path.abspath(args.config)))   # GenomeBiology_Submission2026/
    rows = []

    def add(name, value, description, source):
        rows.append((name, value, description, source))

    # 1. Input list: one junction file per cell.
    path = os.path.join(repo, INPUT_LIST)
    with gzip.open(path, "rt") as f:
        files = [line.strip() for line in f if line.strip()]
    n_allen = sum("/allen-brain/" in x for x in files)
    n_tms = sum("/TabulaSenis/" in x for x in files)
    assert n_allen + n_tms == len(files), "a listed file is from neither atlas"
    add("FlowCellsListed", len(files), "cell files in the frozen 2026-05-11 input list", path)
    add("FlowCellsListedTMS", n_tms, "TMS cell files listed", path)
    add("FlowCellsListedAllen", n_allen, "Allen cell files listed", path)

    # 2. Pooling of junctions over all cells, and the pooled read and cell thresholds.
    path = os.path.join(wd, MERGE_LOG)
    text = open(path).read()
    parsed, pooled = find(text, r"After QC \(min_cells=10, min_reads=100\): ([\d,]+) → ([\d,]+) junctions", path)
    add("FlowJunctionsParsed", to_int(parsed), "unique junctions after the intron-length and chromosome filters", path)
    add("FlowJunctionsPooledQC", to_int(pooled), "junctions in >= 10 cells with >= 100 reads, both atlases pooled", path)

    # 3. ATSEmapper: canonical motifs, one gene per junction, splice-site usage, connected components.
    path = os.path.join(wd, ATSE_LOG)
    text = open(path).read()
    canonical = to_int(find(text, r"Canonical junctions kept: (\d+)", path)[0])
    single_gene = to_int(find(text, r"^Junctions kept: (\d+)", path)[0])
    with_gene = to_int(find(text, r"Total junctions in dataset: (\d+)", path)[0])
    low_usage = to_int(find(text, r"Junctions filtered due to low splice site usage \(<1\.0%\): (\d+)", path)[0])
    in_atses = to_int(find(text, r"Junctions included in ATSEs: (\d+)", path)[0])
    n_atses = to_int(find(text, r"Total ATSEs found: (\d+)", path)[0])
    genes_annotated = to_int(find(text, r"- Total genes: (\d+)", path)[0])
    add("FlowJunctionsCanonical", canonical, "junctions with canonical motifs (GT-AG, GC-AG, AT-AC)", path)
    add("FlowJunctionsSingleGene", single_gene, "junctions after removing those annotated to more than one gene", path)
    add("FlowJunctionsWithGene", with_gene, "junctions assigned a gene (enter the splice graph)", path)
    add("FlowGenesWithJunctions", genes_annotated, "genes with at least one assigned junction", path)
    add("FlowJunctionsUsage", with_gene - low_usage,
        "junctions with >= 1% of the reads at both of their splice sites", path)
    add("FlowJunctionsATSEmapper", in_atses, "junctions in ATSEs after singleton removal (joint ATSEmapper run)", path)
    add("FlowATSEsATSEmapper", n_atses, "ATSEs from the joint ATSEmapper run", path)

    # 4. Matching cells and genes between splicing and expression, then cell QC.
    path = os.path.join(wd, ALIGN_LOG)
    text = open(path).read()
    readable, junctions_in = find(text, r"^\s+([\d,]+) cells × ([\d,]+) features", path, which=0)
    assert to_int(junctions_in) == in_atses, "junction count differs between the ATSEmapper log and the merged AnnData"
    add("FlowCellsReadable", to_int(readable), "cells read into the joint junction matrix", path)
    add("FlowCellsMatched", to_int(find(text, r"^Common cells: ([\d,]+)", path)[0]),
        "cells in both splicing and expression, with metadata", path)
    tms, allen = find(text, r"splice: \{'tabula_muris_senis': (\d+), 'allen_brain': (\d+)\}", path)
    add("FlowCellsMatchedTMS", to_int(tms), "TMS cells matched to expression and metadata", path)
    add("FlowCellsMatchedAllen", to_int(allen), "Allen cells matched to expression and metadata", path)
    add("FlowGenesMatched", to_int(find(text, r"Common genes:\s+([\d,]+)", path)[0]),
        "genes common to splicing and expression", path)
    add("FlowJunctionsMatched", to_int(find(text, r"Splice after filter: [\d,]+ cells × ([\d,]+) junctions", path)[0]),
        "junctions after matching genes to expression", path)
    add("FlowATSEsMatched", to_int(find(text, r"^ATSEs:\s+([\d,]+)", path)[0]),
        "ATSEs after matching genes to expression", path)
    add("FlowCellsQC", to_int(find(text, r"^Cells:\s+([\d,]+)", path)[0]), "cells after QC", path)
    add("FlowCellsQCTMS", to_int(find(text, r"tabula_muris_senis\s+([\d,]+)\s+\(", path)[0]), "TMS cells after QC", path)
    add("FlowCellsQCAllen", to_int(find(text, r"allen_brain\s+([\d,]+)\s+\(", path)[0]), "Allen cells after QC", path)

    # 5. Junction filter (>= 75 cells), ATSEs re-derived on the surviving junctions, cell filter (>= 500 junctions).
    path = os.path.join(wd, FILTER_LOG)
    text = open(path).read()
    kept75 = to_int(find(text, r"[\d,]+ → ([\d,]+) junctions", path)[0])
    final_junctions = to_int(find(text, r"Junctions included in ATSEs: (\d+)", path)[0])
    singletons = to_int(find(text, r"Singleton junctions: (\d+)", path)[0])
    final_atses = to_int(find(text, r"Total ATSEs found: (\d+)", path)[0])
    final_cells = to_int(find(text, r"[\d,]+ → ([\d,]+) cells", path)[0])
    final_genes = to_int(find(text, r"GE genes: [\d,]+ → ([\d,]+)", path)[0])
    assert kept75 - singletons == final_junctions
    add("FlowJunctionsSeventyFive", kept75, "junctions observed in >= 75 of the QC cells", path)
    add("FlowSingletonsRegroup", singletons, "singleton junctions dropped when ATSEs were re-derived", path)
    add("FlowCellsFinal", final_cells, "cells with >= 500 detected junctions (final catalog)", path)

    # 6. The model-ready files themselves. These must agree with the filter log.
    path = os.path.join(wd, SPLICE_H5AD)
    with h5py.File(path, "r") as h5:
        per_atlas = categorical_counts(h5, "dataset")
        n_cells = n_rows(h5, "obs")
        n_junctions = n_rows(h5, "var")
    assert n_cells == final_cells and n_junctions == final_junctions, "splice h5ad does not match the filter log"
    assert sum(per_atlas.values()) == n_cells
    add("CatalogCellsTMS", per_atlas["tabula_muris_senis"], "TMS cells in the model-ready files", path)
    add("CatalogCellsAllen", per_atlas["allen_brain"], "Allen cells in the model-ready files", path)
    add("CatalogJunctionsMouse", n_junctions, "junctions in the model-ready files", path)

    path = os.path.join(wd, JUNCTION_BED)
    with open(path) as f:
        header = f.readline().rstrip("\n").split("\t")
        records = [line.rstrip("\n").split("\t") for line in f]
    atses = {r[header.index("event_id")] for r in records}
    assert len(records) == final_junctions and len(atses) == final_atses, "junction BED does not match the filter log"
    add("CatalogATSEsMouse", len(atses), "ATSEs in the model-ready files", path)

    path = os.path.join(wd, GE_H5AD)
    with h5py.File(path, "r") as h5:
        n_genes = n_rows(h5, "var")
    assert n_genes == final_genes, "expression h5ad does not match the filter log"
    add("CatalogGenesMouse", n_genes, "genes with >= 1 ATSE, present in both modalities of the model-ready files", path)

    # 7. Allen cells that were never listed (per-cell folders missed by the input glob).
    path = os.path.join(repo, OMITTED)
    with open(path) as f:
        n_omitted = sum(1 for _ in f) - 1
    add("FlowAllenOmitted", n_omitted, "Allen cells never listed (see pipelines/01_junctions/README.md)", path)

    sums = {}
    with open(args.out, "w") as out:
        out.write("name\tvalue\tdescription\tsource\tsource_md5\n")
        for name, value, description, source in rows:
            if source not in sums:
                big = os.path.getsize(source) > 1 << 30     # the h5ad files are tens of GB; do not hash them
                sums[source] = "not hashed (file over 1 GB)" if big else md5(source)
            out.write(f"{name}\t{value}\t{description}\t{source}\t{sums[source]}\n")
    print(f"wrote {len(rows)} rows to {args.out}")


if __name__ == "__main__":
    main()
