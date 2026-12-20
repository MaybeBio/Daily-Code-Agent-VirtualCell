# Course Data Provenance

Every dataset bundled under `data/` comes from an open public biological repository, keeps a compact reproducible preparation script under `tools/`, and is checksum-verified by `python tools/verify.py`.

## Mice Protein Expression (`mice.csv.gz`)
Clara Higuera, Katheleen Gardiner and Krzysztof Cios (2015). *Mice Protein Expression*. UCI Machine Learning Repository. [Dataset record](https://archive.ics.uci.edu/dataset/342/mice+protein+expression) · [DOI](https://doi.org/10.24432/C50S3Z) · [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/).

77 nuclear protein measurements across 72 independent mice (15 technical replicates each, 1,080 rows). Used in Units 01–03, 08 and the frozen study capstone (Unit 16). Reproducible via `python tools/convert_uci.py <zip>`.

## 1000 Genomes Project Phase 3 (`genotypes_chr22.npz`)
The 1000 Genomes Project Consortium (2015). GRCh38 biallelic chr22 (`22:20000000-21000000`) genotypes for 1,163 labelled individuals (660 AFR, 503 EUR) thinned to 256 complete common SNPs (MAF ≥ 0.05). Public domain / open access ([IGSR data policy](https://www.internationalgenome.org/data)). Shared directly with *Learn Genomics* Labs 07–08. Used in Unit 04. Reproducible via `python tools/prepare_genotypes.py <genomics_labs_data_dir>`.

## *S. cerevisiae* *snf2Δ* RNA-seq (`yeast_counts.npz`)
Schurch et al. (2016), ENA `PRJEB5348` (*RNA* 22:839–851). Gene-level read counts across 6,571 yeast genes for 3 wild-type and 3 *snf2Δ* biological replicates. Open public ENA dataset, shared directly with *Learn Genomics* Lab 06. Used in Unit 05. Reproducible via `python tools/prepare_yeast.py <genomics_labs_data_dir>`.

## *E. coli* B str. REL606 Genome & Proteins (`dna_regulatory.npz`, `ecoli_proteins.npz`)
NCBI RefSeq `NC_012967.1` (*Escherichia coli* B str. REL606, public domain; [NCBI data policies](https://www.ncbi.nlm.nih.gov/home/about/policies/)). Shared directly with *Learn Genomics* Labs 01–04.
- `dna_regulatory.npz`: 1,800 real 96-bp windows (900 translation-initiation/promoter regions `[-60, +36)` around CDS starts + 900 matched intragenic background windows) across 47 disjoint 100 kb genomic blocks. Used in Unit 07.
- `ecoli_proteins.npz`: 1,400 real translated N-terminal 64-residue protein sequences with distal transmembrane-core labels (`residues[64:]`) clustered by shared 8-mers into 1,335 homology clusters (zero shared 8-mers across train/dev). Used in Units 06 and 14.
Reproducible via `python tools/prepare_dna.py <genomics_labs_data_dir>`.

## 10x Genomics PBMC3k (`pbmc_panel.npz`)
10x Genomics, *3k PBMCs from a Healthy Donor* (Cell Ranger 1.1.0, CC BY 4.0). 2,700 cells × 128 most abundant training genes from one healthy donor. Shared directly with *Learn Genomics* Lab 09. Used in Units 10 and 12. Reproducible via `python tools/prepare_cells.py <tar.gz>`.

## RCSB PDB Backbone Windows (`fold_windows.npz`)
Eleven CC0 Protein Data Bank entries (1,628 centered 5-residue Cα windows; 8 training chains, 3 held-out chains). See [structures.md](https://github.com/shnksi/learn-bio-ml/blob/HEAD/data/structures.md). Used in Units 09 and 13. Reproducible via `python tools/prepare_structures.py <pdb_dir>`.

## Plant Chloroplast Genomes (`NC_000932.1.fa.gz`, `NC_001879.2.fa.gz`)
NCBI RefSeq *Arabidopsis thaliana* (`NC_000932.1`) and *Nicotiana tabacum* (`NC_001879.2`) chloroplast references (public domain). Available via `python fieldwork.py chloroplast`.
