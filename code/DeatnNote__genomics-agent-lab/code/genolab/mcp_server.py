"""MCP server (stdio) exposing the read-only genomics tools.   python -m genolab.mcp_server"""
from __future__ import annotations

try:  # mcp >= 2
    from mcp.server.mcpserver import MCPServer as _Server
except ImportError:  # mcp 1.x
    from mcp.server.fastmcp import FastMCP as _Server

from . import tools as T

server = _Server("genomics-tools")


@server.tool()
def gene_info(symbol: str) -> dict:
    """Chromosome, position, strand, Ensembl biotype and description of a human gene (GRCh38)."""
    return T.gene_info(symbol)


@server.tool()
def search_genes(query: str, limit: int = 10) -> list:
    """Find genes whose symbol starts with, or whose description contains, the query."""
    return T.search_genes(query, limit)


@server.tool()
def airway_design() -> dict:
    """Describe the airway RNA-seq experiment: samples, donors, treatment and the DE contrast."""
    return T.airway_design()


@server.tool()
def airway_de_gene(symbol: str) -> dict:
    """Dexamethasone-vs-control differential expression (DESeq2, paired by donor) for one gene:
    base mean, log2 fold change, p-value and adjusted p-value. Says if the gene was not tested."""
    return T.airway_de_gene(symbol)


@server.tool()
def airway_de_table(direction: str = "up", padj_max: float = 0.05, min_abs_log2fc: float = 0.0,
                    min_base_mean: float = 0.0, sort_by: str = "padj", top_n: int = 20) -> dict:
    """Filter airway DE results (one row per gene symbol). direction: up|down|both; sort_by: padj|log2fc|base_mean.
    Returns total_matching (all rows passing the filters), total_matching_with_gene_symbol (annotated genes only)
    and the first top_n rows."""
    return T.airway_de_table(direction, padj_max, min_abs_log2fc, min_base_mean, sort_by, top_n)


@server.tool()
def pbmc_cell_types() -> dict:
    """Cell types annotated in the PBMC3k single-cell dataset, with cell counts."""
    return T.pbmc_cell_types()


@server.tool()
def pbmc_expression(symbol: str) -> dict:
    """Mean log-normalised expression and fraction of expressing cells of a gene in each PBMC3k cell type."""
    return T.pbmc_expression(symbol)


@server.tool()
def pbmc_markers(cell_type: str, top_n: int = 10) -> dict:
    """Top marker genes of a PBMC3k cell type versus all other cells (Wilcoxon rank-sum)."""
    return T.pbmc_markers(cell_type, top_n)


if __name__ == "__main__":
    T._de(); T._pbmc_means(); T._markers()  # warm caches before serving
    server.run("stdio")
