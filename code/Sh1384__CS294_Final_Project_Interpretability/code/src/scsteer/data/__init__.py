"""Data loaders for the scsteer project. All paths are repo-relative (data/ is gitignored).

See README.md for data sources and preparation commands.
"""
from __future__ import annotations

import json
from pathlib import Path

REPO_ROOT = Path(__file__).resolve().parents[3]
DATA_DIR = REPO_ROOT / "data"
PROCESSED = DATA_DIR / "processed"
GENESETS = DATA_DIR / "genesets"
INDEPENDENT = PROCESSED / "independent"

__all__ = ["load_tcell", "load_tcell_indep", "load_tcell_soskic", "load_tcell_schmidt_ntc", "load_schmidt_screen",
           "load_schmidt_perturbseq", "load_scbasecount", "load_pbmc", "load_multiome", "load_multiome_tcell", "load_programs",
           "load_hallmark", "load_collectri", "load_chipseq_targets", "load_independent_signature", "list_independent_signatures"]


def _read_h5ad(path, backed=None):
    import anndata as ad
    if not Path(path).exists():
        raise FileNotFoundError(f"{path} not found - run the scripts in scripts/data/ (see data/README.md)")
    return ad.read_h5ad(path, backed=backed)


def load_tcell(split: str | None = None, backed=None):
    """PRIMARY dataset (Cano-Gamez 2020): raw-count AnnData; obs: condition, condition_detail, cell_type, donor, split."""
    a = _read_h5ad(PROCESSED / "tcell_activation.h5ad", backed)
    return a[a.obs["split"] == split].copy() if split and backed is None else a


def load_tcell_indep(backed=None):
    """Independent scRNA dataset (Szabo 2019; resting vs anti-CD3/CD28 16h; blood + tissues), same schema, split='test'."""
    return _read_h5ad(PROCESSED / "tcell_activation_indep.h5ad", backed)


def load_scbasecount(backed=None, size: str = ""):
    """scBaseCount (Arc Virtual Cell Atlas, release 2025-02-25) tissue-stratified human subsample: raw counts,
    gene symbols; obs: srx, tissue, disease, perturbation, cell_line, condition='atlas', split='train'.
    size='' -> 243,573-cell subsample; size='1M' -> scbasecount_human_1M.h5ad.
    Unlabeled (no state label / cell type) - not usable through common.load_dataset. See data/README.md section 6."""
    return _read_h5ad(PROCESSED / f"scbasecount_human{'_' + size if size else ''}.h5ad", backed)


def load_tcell_soskic(backed=None):
    """Soskic 2022 (Trynka lab) 80k-cell stratified subsample: resting vs anti-CD3/CD28 16h/40h/5d, sorted naive/memory
    CD4, ~100 donors, same schema, split='test'. Full-data pseudobulk signatures: independent/soskic2022_*.csv."""
    return _read_h5ad(PROCESSED / "tcell_activation_soskic.h5ad", backed)


def load_tcell_schmidt_ntc(backed=None):
    """Schmidt 2022 CRISPRa Perturb-seq (GSE190604) NO-TARGET control cells, no-restim vs restimulated; `donor` = 10x lane."""
    return _read_h5ad(PROCESSED / "tcell_activation_schmidt_ntc.h5ad", backed)


def load_schmidt_screen(cytokine: str = "il2", modality: str = "crispra", cd4supp: bool = False):
    """Schmidt 2022 gene-level MAGeCK screen statistics (gene, lfc, fdr, ...). cytokine: il2 | ifng | tnfa (tnfa: crispra
    only); modality: crispra | crispri. lfc = cytokine-high vs -low bin; CRISPRa lfc>0 / CRISPRi lfc<0 = positive regulator."""
    import pandas as pd
    return pd.read_csv(INDEPENDENT / f"schmidt2022_screen_{cytokine}_{modality}{'_cd4supp' if cd4supp else ''}.csv")


def load_schmidt_perturbseq(condition: str = "restim"):
    """Schmidt 2022 CRISPRa Perturb-seq pseudobulk logFC vs NO-TARGET: DataFrame (target gene x measured gene).
    condition: 'restim' | 'nostim'."""
    import pandas as pd
    return pd.read_parquet(INDEPENDENT / f"schmidt2022_perturbseq_{condition}_lfc.parquet")


def load_pbmc(split: str | None = None, backed=None):
    """Kang 2018 PBMC, control vs IFN-beta stimulated, 8 donors, 8 cell types."""
    a = _read_h5ad(PROCESSED / "pbmc_diverse.h5ad", backed)
    return a[a.obs["split"] == split].copy() if split and backed is None else a


def load_multiome(as_mudata: bool = False):
    """10x PBMC 10k multiome. Returns (rna, atac) AnnData with identical cell order, or MuData if as_mudata.

    atac.obsm['gene_activity'] (cells x atac.uns['gene_activity_genes']) holds the peak->gene activity counts;
    the same matrix is the 'gene_activity' modality of the MuData / multiome_gene_activity.h5ad.
    """
    if as_mudata:
        import mudata as md
        return md.read_h5mu(PROCESSED / "multiome_pbmc.h5mu")
    return _read_h5ad(PROCESSED / "multiome_rna.h5ad"), _read_h5ad(PROCESSED / "multiome_atac.h5ad")


def load_multiome_tcell():
    """Katko 2026 (GSE282266) CD4 T-cell activation multiome time course. Returns (rna, atac), identical cell order."""
    return _read_h5ad(PROCESSED / "multiome_tcell_rna.h5ad"), _read_h5ad(PROCESSED / "multiome_tcell_atac.h5ad")


def gene_activity_adata(atac):
    """Build a cells x genes AnnData from atac.obsm['gene_activity']."""
    import anndata as ad
    import pandas as pd
    return ad.AnnData(X=atac.obsm["gene_activity"], obs=atac.obs.copy(),
                      var=pd.DataFrame(index=list(atac.uns["gene_activity_genes"])))


def load_programs(with_meta: bool = False):
    """dict program name -> list of gene symbols (data/genesets/programs.json)."""
    p = json.load(open(GENESETS / "programs.json"))
    if with_meta:
        return p, json.load(open(GENESETS / "programs_meta.json"))
    return p


def load_hallmark() -> dict:
    """dict HALLMARK_* -> gene symbols (MSigDB v2024.1.Hs h.all)."""
    d = {}
    for line in open(GENESETS / "h.all.symbols.gmt"):
        f = line.rstrip("\n").split("\t")
        d[f[0]] = [g for g in f[2:] if g]
    return d


def load_collectri(tfs=None):
    """CollecTRI TF->target regulons (source, target, weight=+1/-1, ...) as DataFrame; optionally subset TFs."""
    import pandas as pd
    net = pd.read_parquet(GENESETS / "collectri_human.parquet")
    return net[net["source"].isin(list(tfs))].reset_index(drop=True) if tfs is not None else net


def load_chipseq_targets(with_meta: bool = False, groups=None, variant: str = ""):
    """ChIP-seq target-gene sets (data/genesets/chipseq_targets.json, built by scripts/13_chipseq_build.py from
    ChIP-Atlas hg38 "Target Genes" tables, TSS +/- 1 kb): dict TF -> top-300 genes by mean MACS2 binding score over
    blood-class experiments. Meta (chipseq_targets_meta.json): per TF group (activation / resting / control),
    n experiments, cell types, thresholds. groups: optional subset of {'activation', 'resting', 'control'}.
    variant='tcell': secondary sets from primary-T-cell experiments only (fewer TFs; see data/README.md)."""
    sfx = f"_{variant}" if variant else ""
    sets = json.load(open(GENESETS / f"chipseq_targets{sfx}.json"))
    meta = json.load(open(GENESETS / f"chipseq_targets{sfx}_meta.json"))
    if groups is not None:
        sets = {k: v for k, v in sets.items() if meta["tfs"][k]["group"] in set(groups)}
    return (sets, meta) if with_meta else sets


def list_independent_signatures() -> list[str]:
    return sorted(p.name for p in INDEPENDENT.glob("*.csv*") if "cellcounts" not in p.name)


def load_independent_signature(name: str = "szabo2019_blood_CD4_act_vs_rest.csv"):
    """Tidy DataFrame (gene, logFC, padj, source, ...) of an independent resting->activated signature.

    See list_independent_signatures() for available files.
    """
    import pandas as pd
    return pd.read_csv(INDEPENDENT / name)
