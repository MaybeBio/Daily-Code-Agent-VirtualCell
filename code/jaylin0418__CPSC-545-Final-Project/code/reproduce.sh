#!/usr/bin/env bash
# Every result of the report, from the public downloads to report/report.pdf.
#
#   bash reproduce.sh                 all stages in order
#   bash reproduce.sh paper           only the named stages (download data baselines embeddings probes analyses paper)
#
# Run from this directory with the environment of requirements.txt in .venv (or set PY). Stages after "data" need one
# CUDA GPU. The report was produced on one NVIDIA GB10 (121 GB unified memory); embeddings take about 130 GB of disk.
# "paper" needs only the result tables in results/ and results_bmmc/, which are part of the repository.
set -euo pipefail
cd "$(dirname "$0")"
PY=${PY:-.venv/bin/python}
BM=data/bmmc/bmmc40k.h5ad

download() {
  mkdir -p data/bmmc ckpt/scgpt_human ckpt/uce
  # scGPT whole-human checkpoint (scGPT release, Google Drive)
  .venv/bin/gdown 1hh2zGKyWAx3DyovD30GStZ3QlzmSqdk1 -O ckpt/scgpt_human/args.json
  .venv/bin/gdown 14AebJfGOUF047Eg40hk57HCtrb0fyDTm -O ckpt/scgpt_human/best_model.pt
  .venv/bin/gdown 1H3E_MJ-Dl36AQV6jLbna2EdvgPaqvqcC -O ckpt/scgpt_human/vocab.json
  # Geneformer V2-104M and its gene dictionaries, at the revision used for the report
  .venv/bin/hf download ctheodoris/Geneformer --revision 1f7fbae4e469a5f4f1af8c111a529cfe1b3829f5 \
      --include "Geneformer-V2-104M/*" --include "geneformer/*" --local-dir ckpt/geneformer
  # UCE: the 33-layer model, the 4-layer model (fidelity check only) and the ESM-2 gene embeddings (figshare)
  for pair in "43423236 33l_8ep_1024t_1280.torch" "42706576 4layer_model.torch" "42715213 protein_embeddings.tar.gz" \
              "42706558 species_chrom.csv"; do
    set -- $pair; curl -L --retry 5 -o ckpt/uce/$2 "https://ndownloader.figshare.com/files/$1"
  done
  mkdir -p ckpt/uce/pe && tar -xzf ckpt/uce/protein_embeddings.tar.gz -C ckpt/uce/pe --wildcards '*Homo_sapiens*'
  # released code, used only by the fidelity checks (Table S1)
  git clone https://github.com/snap-stanford/UCE ckpt/uce_repo
  git -C ckpt/uce_repo checkout 9c416007be15ad6753dc84af4468c1dc10421ab9
  $PY -m pip download scgpt==0.2.4 --no-deps -d ckpt/scgpt_release
  $PY -m zipfile -e ckpt/scgpt_release/scgpt-0.2.4-py3-none-any.whl ckpt/scgpt_release
  # Hao et al. 2021 PBMC CITE-seq (scvi-tools copy of the Seurat v4 object) and NeurIPS 2021 bone marrow (GEO GSE194122)
  $PY -c "import scvi; scvi.data.pbmc_seurat_v4_cite_seq(save_path='data')"
  curl -L -o data/bmmc/GSE194122_cite.h5ad.gz \
    https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194122/suppl/GSE194122_openproblems_neurips2021_cite_BMMC_processed.h5ad.gz
  gunzip -k data/bmmc/GSE194122_cite.h5ad.gz
}

data() {
  $PY src/prepare_pbmc.py                 # data/pbmc50k.h5ad: 6,250 cells per donor, donors P7 and P8 held out
  $PY src/prepare_bmmc.py                 # data/bmmc/bmmc40k.h5ad: 30,000 cells of sites 1-3, 10,000 of site 4 held out
  $PY src/make_thinned_data.py            # data/thin/: 3,000 held-out cells at 100 / 50 / 25 / 10 % of their counts
  $PY src/make_thinned_data.py --split train --outdir data/thin_train --prefix pbmc_thintrain --fracs 1,0.25,0.1
}

baselines() {
  mkdir -p emb emb_bmmc
  $PY src/make_baselines.py               # emb/base_{hvg2000,pca50,scvi30}.npy
  $PY src/make_scvi_donor_batch.py        # emb/base_scvi30_donor.npy
  $PY src/make_baselines.py --data $BM --outdir emb_bmmc
  $PY src/make_scvi_donor_batch.py --data $BM --outdir emb_bmmc
}

embeddings() {
  mkdir -p emb emb_bmmc emb_thin emb_thin_train emb_seeds emb_ablate emb_input_length
  for m in scgpt geneformer uce; do  # intact and untrained models (three initialisations), both datasets
    B="--data $BM --outdir emb_bmmc $([ $m = uce ] && echo "--gene_ref $BM")"  # UCE: genes detected in this dataset
    $PY src/extract_$m.py
    $PY src/extract_$m.py $B
    for s in 0 1 2; do
      n=${m/uce/uce33}_random$([ $s = 0 ] || echo _s$s)
      $PY src/extract_$m.py --random_init --seed $s --name $n
      $PY src/extract_$m.py --random_init --seed $s --name $n $B
    done
    for f in 100 050 025 010; do  # thinned held-out cells
      $PY src/extract_$m.py --data data/thin/pbmc_thin_$f.h5ad --outdir emb_thin --name ${m/uce/uce33}_thin$f
    done
    for f in 100 025 010; do  # thinned training cells (directions of the label-free projection)
      $PY src/extract_$m.py --data data/thin_train/pbmc_thintrain_$f.h5ad --outdir emb_thin_train --name ${m/uce/uce33}_thin$f
    done
  done
  for s in 1 2; do $PY src/extract_scgpt.py --seed $s --name scgpt_s$s --outdir emb_seeds; done  # scGPT's input genes resampled
  for m in scgpt geneformer; do  # interventions: untrained blocks, attention kept in the first K blocks only
    $PY src/extract_$m.py --variant emb_only --outdir emb_ablate --name ${m}_embonly
    $PY src/extract_$m.py --variant nocontext --outdir emb_ablate --name ${m}_nocontext
    for k in 2 4 8; do $PY src/extract_$m.py --variant nocontext --context_until $k --outdir emb_ablate --name ${m}_ctx$k; done
  done
  $PY src/extract_uce.py --variant emb_only --outdir emb_ablate --batch_size 64 --name uce33_embonly
  $PY src/extract_uce.py --variant nocontext --outdir emb_ablate --batch_size 64 --name uce33_nocontext
  for k in 4 11 22; do
    $PY src/extract_uce.py --variant nocontext --context_until $k --outdir emb_ablate --batch_size 64 --name uce33_ctx$k
  done
  for k in 256 512 1024 2048; do  # Geneformer with shorter inputs
    $PY src/extract_geneformer.py --max_len $k --outdir emb_input_length --name geneformer_k$k
  done
}

probes() {
  $PY src/probe.py                        # emb/: every layer, mean and <cls> pooling -> results/probe_results.csv, results/boot/
  P="--data $BM --emb_dir emb_bmmc --boot_dir results_bmmc/boot --out results_bmmc/probe_results.csv --pooling mean --skip_tasks celltype_l3"
  $PY src/probe.py $P --exclude random
  for sel in "scgpt_random 0,4,8,12" "geneformer_random 0,4,8,12" "uce33_random 0,11,22,33"; do
    set -- $sel; $PY src/probe.py $P --only $1 --layers $2
  done
  A="--emb_dir emb_ablate --boot_dir results/boot_ablate --out results/ablation_probes.csv --pooling mean"
  $PY src/probe.py $A --layers 0,2,4,6,8,10,12 --exclude uce33
  $PY src/probe.py $A --layers 0,4,8,11,16,22,28,33 --only uce33 --skip_tasks celltype_l3,donor,celltype_l2_shuffled,log_ngenes
  $PY src/probe.py --emb_dir emb_seeds --boot_dir results/boot_seeds --out results/scgpt_seeds_probes.csv --pooling mean \
      --layers 0,4,8,12 --skip_tasks celltype_l3,donor,celltype_l2_shuffled,log_ngenes
  $PY src/probe.py --emb_dir emb_input_length --boot_dir results/boot_input_length --out results/input_length_probes.csv \
      --pooling mean --layers 0,2,4,8,12
}

analyses() {
  $PY src/analyze_lodo_layers.py          # Table 2 (cell type), cross-validated depth R^2
  $PY src/analyze_lodo_protein.py         # Table 2 (protein), Figure 3a,b
  $PY src/analyze_strong_baselines.py     # Tables 1 (PCA-768) and 3
  $PY src/analyze_strong_baselines.py --data $BM --emb emb_bmmc --out results_bmmc/strong_baselines
  $PY src/analyze_embedding_table.py      # Figure 2a
  $PY src/analyze_label_efficiency.py     # Figures 3c, S2
  $PY src/analyze_label_efficiency.py --data $BM --emb emb_bmmc --out results_bmmc/label_efficiency.csv
  $PY src/analyze_cross_model.py          # Figure 4
  $PY src/analyze_per_protein.py          # Table S5, per-protein comparison
  $PY src/analyze_hierarchy.py            # Table S3
  $PY src/analyze_thinning.py             # Figure S3a,b
  $PY src/analyze_erasure.py              # Figure S3c
  $PY src/analyze_thin_projection.py      # Supplementary E
  $PY src/analyze_token_alignment.py      # Supplementary E
  $PY src/analyze_early_exit.py           # Figure S4, Table S6
  $PY src/benchmark_speed.py              # Table S7 (on an otherwise idle GPU)
  $PY src/check_fidelity_uce_geneformer.py # Table S1
  $PY -I src/check_fidelity_scgpt.py ckpt/scgpt_release/scgpt  # Table S1
  $PY src/analyze_paired_bootstrap.py     # paired bootstrap differences quoted in the text (reads results*/boot only)
  $PY src/describe_data.py                # split sizes, cell types, majority-class rates, knockout check
}

paper() {
  $PY src/make_tables.py                  # report/tables/*.tex
  $PY src/make_figures.py                 # report/figs/*.pdf
  (cd report && tectonic -X compile report.tex)  # or: latexmk -pdf report.tex
}

for stage in ${@:-download data baselines embeddings probes analyses paper}; do
  echo "== $stage"; $stage
done
