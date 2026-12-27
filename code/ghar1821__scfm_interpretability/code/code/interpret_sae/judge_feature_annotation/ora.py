"""GO/KEGG over-representation analysis via gseapy.enrichr."""

import json
from pathlib import Path

import gseapy
import pandas as pd

# Maps annotation method name → gseapy gene set name.
# Each entry produces one independent ORA annotation in run_pathway_analysis.py.
GENE_SETS: dict[str, str] = {
    "ora_go": "GO_Biological_Process_2023",
    "ora_kegg": "KEGG_2021_Human",
}

NO_ENRICHMENT = "No significant enrichment"
# For a feature active on fewer genes than the top-k asked for, so ORA isn't run.
NOT_ENOUGH_GENES = "Not enough genes"
# For a feature whose top genes share no gene with any term in the library,
# so ORA has nothing to test.
NO_TERM_OVERLAP = "No overlapping terms"

def run_ora(
    gene_symbols: list[str],
    gene_set: str,
    pval_threshold: float = 0.05,
    background_genes: list[str] | None = None,
    engine: str = "online",
    local_library: dict[str, list[str]] | None = None,
) -> tuple[str, float | None]:
    """Return (top_term, adj_pval) for the best-enriched term in *gene_set*.

    If the top term's adjusted p-value >= pval_threshold, top_term is
    NO_ENRICHMENT and adj_pval is the observed value. If no term shares a gene
    with gene_symbols, gseapy returns no results; top_term is then
    NO_TERM_OVERLAP and adj_pval is None.

    background_genes, if given, restricts gseapy's Fisher's exact test to this
    gene universe instead of Enrichr's own default reference background for
    gene_set (see load_background_genes below, populated from
    extract_background_genes/geneformer.py or extract_background_genes/scgpt.py).

    engine="online" (default) makes a live network call to Enrichr, so it
    needs internet access. engine="local" runs
    gseapy's offline hypergeometric test against a pre-fetched local_library
    (see load_local_library, populated by prefetch_gene_set_libraries.py).
    background_genes is optional here too -- gseapy.enrich's own default
    (background=None) falls back to every gene in local_library as the
    background universe, same as Enrichr's own default does for the online path.
    """
    if engine == "online":
        enr = gseapy.enrichr(
            gene_list=gene_symbols,
            gene_sets=[gene_set],
            background=background_genes,
            outdir=None,
            verbose=False,
        )
    elif engine == "local":
        if local_library is None:
            raise ValueError("engine='local' requires a pre-loaded local_library")
        enr = gseapy.enrich(
            gene_list=gene_symbols,
            gene_sets=local_library,
            background=background_genes,
            outdir=None,
            verbose=False,
        )
    else:
        raise ValueError(f"Unknown engine: {engine!r}")
    df = enr.results
    # When no term in gene_set shares a gene with gene_symbols, gseapy leaves
    # results as an empty list instead of an empty table.
    if len(df) == 0:
        return NO_TERM_OVERLAP, None
    adj_pval = float(df["Adjusted P-value"].min())
    if adj_pval >= pval_threshold:
        return NO_ENRICHMENT, adj_pval
    top_term = str(df.loc[df["Adjusted P-value"].idxmin(), "Term"])
    return top_term, adj_pval


def load_local_library(gene_set: str, library_dir: Path) -> dict[str, list[str]]:
    """Load a pre-fetched GO/KEGG library JSON (see prefetch_gene_set_libraries.py)."""
    return json.loads((library_dir / f"{gene_set}.json").read_text())


def load_background_genes(background_csv_path: Path, ensembl_to_symbol: dict[str, str]) -> list[str]:
    """Return the background gene list as symbols, from extract_background_genes.py output."""
    ensembl_ids = pd.read_csv(background_csv_path)["gene_ensembl_id"].tolist()
    return [ensembl_to_symbol.get(e, e) for e in ensembl_ids]
