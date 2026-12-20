#!/usr/bin/env bash
# Runs every CPU experiment of the report, in stages.
#
#   bash run_experiments.sh <stage> [<stage> ...]
#
# Stages (in the order of a full run):
#   baselines    scVI, BANKSY and PCA-HVG embeddings + raw-count copies of Xenium/CosMx
#   merfish      Q1-Q2 core benchmark on MERFISH (class + subclass), BANKSY check, blur control
#   xenium       core benchmark + blur control on Xenium
#   cosmx        core benchmark + blur control on CosMx
#   covet        Q2 COVET metric (score.py) on all three datasets
#   tests        Q3 within-type, neighbour-average and tissue-distance / niche tests
#   readers      Q4 trained MLP reader (3 seeds + checks) on all three datasets
#   finetune     Q6 linear / MLP reader used to judge the Nicheformer fine-tune
#   two_section  Q7 Tangram / gimVI / scVI two-section mapping (MERFISH)
#   two_mouse    Q8 replication on a second mouse (Zhuang-ABCA-3)
#   late_models  Geneformer, STAGATE, GraphST, Novae, CellPLM, CosMx scGPT through the same tests
#   summaries    summary tables, k-sweep figure, report figures and tables
#   all          everything above, in this order
#
# Inputs: data/*.h5ad (see data/download_data.sh) and emb/<Model>_<Dataset>.npy + emb/<Model>_<Dataset>_obs.npy.
# The deep-model embeddings (Nicheformer, scGPT, UCE, ...) need a GPU and are made by the notebooks and
# scripts in embeddings/ (see README.md, section 4). Missing embeddings are skipped with a warning.
# Every command writes its log to logs/<name>.log; results go to results/.

set -uo pipefail
cd "$(dirname "$0")"                       # always run from code/
export OMP_NUM_THREADS=${OMP_NUM_THREADS:-4} MKL_NUM_THREADS=${MKL_NUM_THREADS:-4}
mkdir -p emb results logs

# ---- datasets: h5ad file, dataset tag used in embedding file names, and the alternative tag
# ---- (file stem) that the teammates' notebooks use for Xenium/CosMx output names
MER=data/merfish_Zhuang-ABCA-4.h5ad;            MER_TAG=Zhuang-ABCA-4;        MER_ALT=merfish_Zhuang-ABCA-4
XEN=data/Xenium_BreastCancer_Rep1_processed.h5ad; XEN_TAG=Xenium-BreastCancer;  XEN_ALT=Xenium_BreastCancer_Rep1
COS=data/CosMx_Lung9Rep1_rawfix.h5ad;           COS_TAG=CosMx-Lung9Rep1;      COS_ALT=CosMx_Lung9Rep1
A3=data/merfish_Zhuang-ABCA-3_matched.h5ad      # second mouse (Q8)
XEN_COUNTS=data/Xenium_BreastCancer_Rep1_counts.h5ad   # X = raw counts (made in stage baselines)
COS_COUNTS=data/CosMx_Lung9Rep1_counts.h5ad

# run <logname> <command...> : print the command, run it, keep its output in logs/
run() { local log=$1; shift; echo ">> $*"; "$@" > "logs/$log.log" 2>&1 || echo "   FAILED, see logs/$log.log"; }

# have <h5ad> : true if the dataset was downloaded (stages skip datasets that are missing)
have() { [ -f "$1" ] || { echo "   ($1 not found, skipped; see data/download_data.sh)" >&2; return 1; }; }

# file of one embedding; BANKSY-0.2/0.8 are saved as BANKSY_l0.2/0.8
embfile() {   # <model> <tag> <alt-tag>
  local f=$1; case $1 in BANKSY-0.2) f=BANKSY_l0.2;; BANKSY-0.8) f=BANKSY_l0.8;; esac
  for t in "$2" "$3"; do [ -f "emb/${f}_$t.npy" ] && { echo "emb/${f}_$t.npy"; return 0; }; done
  return 1
}
# embs <tag> <alt-tag> <model...> : "name=path" list for the scripts' --emb option (missing ones skipped)
embs() {
  local tag=$1 alt=$2 out="" f; shift 2
  for m in "$@"; do
    if f=$(embfile "$m" "$tag" "$alt"); then out="$out $m=$f"; else echo "   (no embedding for $m on $tag, skipped)" >&2; fi
  done
  echo "$out"
}

# model sets used in the report, per dataset
MER_MODELS="scVI Nicheformer scGPT scGPT-spatial CellPLM Novae UCE"
XEN_MODELS="scVI scGPT scGPT-spatial Nicheformer UCE"
COS_MODELS="scVI Nicheformer UCE"            # CosMx scGPT / scGPT-spatial are run in stage late_models
LATE_MODELS="Geneformer STAGATE GraphST Novae CellPLM"

stage_baselines() {
  # scVI (non-spatial deep baseline) and BANKSY (position-aware baseline, lambda 0.2 and 0.8)
  if have $MER; then [ -f emb/scVI_$MER_TAG.npy ] || run scvi_merfish python embeddings/scvi_baseline.py --h5ad $MER --out emb --name $MER_TAG; fi
  if have $XEN; then [ -f emb/scVI_$XEN_TAG.npy ] || run scvi_xenium  python embeddings/scvi_baseline.py --h5ad $XEN --out emb --name $XEN_TAG --epochs 50; fi
  if have $COS; then [ -f emb/scVI_$COS_TAG.npy ] || run scvi_cosmx   python embeddings/scvi_baseline.py --h5ad $COS --out emb --name $COS_TAG --epochs 50; fi
  if have $MER; then [ -f emb/BANKSY_l0.8_$MER_TAG.npy ] || run banksy_merfish python embeddings/banksy_baseline.py --h5ad $MER --out emb --tag _$MER_TAG; fi
  if have $XEN; then [ -f emb/BANKSY_l0.8_$XEN_TAG.npy ] || run banksy_xenium  python embeddings/banksy_baseline.py --h5ad $XEN --out emb --tag _$XEN_TAG; fi
  if have $COS; then [ -f emb/BANKSY_l0.8_$COS_TAG.npy ] || run banksy_cosmx   python embeddings/banksy_baseline.py --h5ad $COS --out emb --tag _$COS_TAG; fi
  # PCA-HVG embeddings for score.py, and copies of Xenium/CosMx with raw counts in X
  # (score.py and the late-model notebooks read these *_counts.h5ad files)
  if have $MER; then [ -f emb/PCA-HVG_$MER_TAG.npy ] || run pca_merfish python experiments/prep_covet_inputs.py --h5ad $MER --pca_out emb/PCA-HVG_$MER_TAG.npy; fi
  if have $XEN; then [ -f $XEN_COUNTS ] || run counts_xenium python experiments/prep_covet_inputs.py --h5ad $XEN --out_h5ad $XEN_COUNTS --pca_out emb/PCA-HVG_$XEN_TAG.npy; fi
  if have $COS; then [ -f $COS_COUNTS ] || run counts_cosmx  python experiments/prep_covet_inputs.py --h5ad $COS --out_h5ad $COS_COUNTS --pca_out emb/PCA-HVG_$COS_TAG.npy; fi
}

stage_merfish() {
  # Q1-Q2: look-alikes vs real neighbours, every model vs controls (PCA-HVG, oracle, random, positive control
  # are computed inside core_benchmark.py). Novae is flagged as positional because it was given positions.
  local E; E=$(embs $MER_TAG $MER_ALT $MER_MODELS)
  for LAB in class subclass; do
    run core_$LAB python experiments/core_benchmark.py --h5ad $MER --label $LAB --out results/core_$LAB --emb $E
  done
  # BANKSY next to scVI (a4)
  E=$(embs $MER_TAG $MER_ALT scVI BANKSY-0.2 BANKSY-0.8)
  for LAB in class subclass; do
    run a4_banksy_$LAB python experiments/core_benchmark.py --h5ad $MER --label $LAB --out results/a4_banksy_$LAB \
        --positional BANKSY-0.2 BANKSY-0.8 --emb $E
  done
  # blur control (a6): blur the type-only oracle step by step and compare with the models
  run blur_merfish python experiments/blur_control.py --h5ad $MER --core results/core_class --out results/a6_blur
}

stage_xenium() {
  have $XEN || return 0
  local E; E=$(embs $XEN_TAG $XEN_ALT $XEN_MODELS BANKSY-0.2 BANKSY-0.8)
  run xenium_core python experiments/core_benchmark.py --h5ad $XEN --label class --out results/xenium_core_class \
      --positional BANKSY-0.2 BANKSY-0.8 --emb $E
  run xenium_blur python experiments/blur_control.py --h5ad $XEN --core results/xenium_core_class --out results/xenium_blur
}

stage_cosmx() {
  have $COS || return 0
  local E; E=$(embs $COS_TAG $COS_ALT $COS_MODELS BANKSY-0.2 BANKSY-0.8)
  run cosmx_core python experiments/core_benchmark.py --h5ad $COS --label class --out results/cosmx_core_class \
      --positional BANKSY-0.2 BANKSY-0.8 --emb $E
  run cosmx_blur python experiments/blur_control.py --h5ad $COS --core results/cosmx_core_class --out results/cosmx_blur
}

# covet_one <dataset-name> <h5ad with raw counts> <tag> <alt> <results dir> <query option> <k values> <models...>
covet_one() {
  local NAME=$1 H=$2 TAG=$3 ALT=$4 R=$5 Q=$6 K=$7 f runs=""; shift 7
  have $H || return 0
  for m in "$@"; do
    f=$(embfile "$m" "$TAG" "$ALT") || { echo "   (no embedding for $m on $TAG, skipped)"; continue; }
    runs="$runs $R/$m"
    [ -f $R/$m/per_cell_scores.csv.gz ] || run covet_${NAME}_$m python scoring/score.py --h5ad $H --emb $f --obs ${f%.npy}_obs.npy \
        $Q --model $m --dataset $TAG --k_values $K --out_dir $R/$m
  done
  [ -n "$runs" ] && run covet_${NAME}_compare python scoring/compare_models.py --runs $runs --out $R/_comparison
}

stage_covet() {
  # Q2 second metric: COVET (gene-gene covariance of the neighbourhood), all cells on MERFISH,
  # a fixed query set (results/covet_query_<ds>.json) on Xenium and CosMx
  covet_one merfish $MER $MER_TAG $MER_ALT results/a5_score_fixed "--all_cells" 10,30,100 \
      PCA-HVG scVI Nicheformer scGPT scGPT-spatial CellPLM Novae BANKSY-0.2 UCE
  covet_one xenium $XEN_COUNTS $XEN_TAG $XEN_ALT results/xenium_covet "--query results/covet_query_xenium.json" 30 \
      PCA-HVG scVI scGPT scGPT-spatial Nicheformer UCE BANKSY-0.2 BANKSY-0.8
  covet_one cosmx $COS_COUNTS $COS_TAG $COS_ALT results/cosmx_covet "--query results/covet_query_cosmx.json" 30 \
      PCA-HVG scVI Nicheformer UCE BANKSY-0.2 BANKSY-0.8
}

stage_tests() {
  # Q3: within-type JS + equivalence vs scVI (within_type_tests), neighbour-average / two-section checks
  # (neighbour_tests), tissue distance of look-alikes and niche prediction (distance_niche_tests)
  local ds H TAG ALT MODELS E
  for ds in merfish xenium cosmx; do
    case $ds in
      merfish) H=$MER; TAG=$MER_TAG; ALT=$MER_ALT; MODELS="$MER_MODELS BANKSY-0.8";;
      xenium)  H=$XEN; TAG=$XEN_TAG; ALT=$XEN_ALT; MODELS="$XEN_MODELS BANKSY-0.8";;
      cosmx)   H=$COS; TAG=$COS_TAG; ALT=$COS_ALT; MODELS="$COS_MODELS BANKSY-0.8";;
    esac
    have $H || continue
    E=$(embs $TAG $ALT $MODELS)
    run within_$ds    python experiments/within_type_tests.py    --h5ad $H --out results/extra_tests/$ds  --emb $E
    run neighbour_$ds python experiments/neighbour_tests.py      --h5ad $H --out results/extra_tests2/$ds --emb $E
    run distance_$ds  python experiments/distance_niche_tests.py --h5ad $H --out results/extra_tests3/$ds --emb $E
    # same niche test after projecting every embedding to 30 PCs (removes the size advantage)
    run distance30_$ds python experiments/distance_niche_tests.py --h5ad $H --out results/extra_tests3/$ds --emb $E --dim 30 --skip_d
  done
  run within_summary python experiments/within_type_summary.py
}

stage_readers() {
  # Q4: a small trained MLP reader predicts the neighbourhood from each embedding
  local E R=results/a3_reader
  E=$(embs $MER_TAG $MER_ALT scVI Nicheformer scGPT scGPT-spatial CellPLM Novae)
  local P="python experiments/reader_probe.py --h5ad $MER --hidden 512 --emb $E"
  for s in 0 1 2; do run reader_seed$s $P --seed $s --out $R/seed$s; done
  run reader_train_slice1 $P --seed 0 --train-section Zhuang-ABCA-4.001 --out $R/train_slice1   # other training slice
  run reader_shuffled     $P --seed 0 --shuffle-positions --out $R/shuffled                     # positions shuffled: should fail
  for n in 1000 3000 10000; do run reader_ntrain$n $P --seed 0 --n-train $n --out $R/ntrain$n; done
  E=$(embs $MER_TAG $MER_ALT UCE)
  for s in 0 1 2; do run reader_uce_seed$s python experiments/reader_probe.py --h5ad $MER --hidden 512 --emb $E --seed $s --out results/a3_reader_uce/seed$s; done
  # Xenium (train on band 2) and CosMx (train on band 1)
  have $XEN || { run reader_summary python experiments/summarize_readers.py; return 0; }
  E=$(embs $XEN_TAG $XEN_ALT $XEN_MODELS BANKSY-0.8)
  for s in 0 1 2; do run reader_xenium_seed$s python experiments/reader_probe.py --h5ad $XEN --train-section Xenium_sec2 --hidden 512 \
      --emb $E --seed $s --out results/reader_xen_cosmx/xenium_seed$s; done
  have $COS || { run reader_summary python experiments/summarize_readers.py; return 0; }
  E=$(embs $COS_TAG $COS_ALT $COS_MODELS BANKSY-0.8)
  for s in 0 1 2; do run reader_cosmx_seed$s python experiments/reader_probe.py --h5ad $COS --train-section CosMx_sec1 --n-train 25000 --hidden 512 \
      --emb $E --seed $s --out results/reader_xen_cosmx/cosmx_seed$s; done
  E=$(embs $COS_TAG $COS_ALT scVI scGPT scGPT-spatial)
  for s in 0 1 2; do run reader_cosmx_scgpt_seed$s python experiments/reader_probe.py --h5ad $COS --train-section CosMx_sec1 --n-train 25000 --hidden 512 \
      --emb $E --seed $s --out results/new_models/scgpt_cosmx_v2/reader/cosmx_seed$s; done
  run reader_summary python experiments/summarize_readers.py
}

stage_finetune() {
  # Q6: the Nicheformer fine-tune itself runs on a GPU (experiments/nicheformer_finetune_colab.ipynb).
  # Here: the same linear and MLP readers on the frozen embeddings, which the fine-tune is compared with.
  # linear_reader/split.json is the train/test split that nicheformer_finetune.py reuses.
  local E; E=$(embs $MER_TAG $MER_ALT scVI Nicheformer)
  run finetune_linear python experiments/reader_probe.py --h5ad $MER --emb $E --seed 0 --out results/finetune/linear_reader
  run finetune_mlp    python experiments/reader_probe.py --h5ad $MER --emb $E --seed 0 --hidden 512 --out results/finetune/mlp_reader
  # k-NN score of the fine-tuned embedding, if it was copied to emb/
  [ -f emb/Nicheformer-finetuned_$MER_TAG.npy ] && run finetune_knn python experiments/finetune_knn_score.py --h5ad $MER \
      --emb scVI=emb/scVI_$MER_TAG.npy Nicheformer=emb/Nicheformer_$MER_TAG.npy Nicheformer-finetuned=emb/Nicheformer-finetuned_$MER_TAG.npy \
      --out results/finetune/knn
}

stage_two_section() {
  # Q7: map slice 1 onto slice 2 with scVI, gimVI, Tangram and every emb/*_Zhuang-ABCA-4.npy
  run two_section python experiments/two_section_mapping.py --scvi --gimvi --tangram --emb-dir emb
}

stage_two_mouse() {
  have $A3 || return 0
  # Q8: second mouse. scVI is trained on both mice together so the two are in one latent space.
  local R=results/two_mouse S=emb/scVI_TwoMouse.npy
  N4=emb/Nicheformer_$MER_TAG.npy; N3=emb/Nicheformer_Zhuang-ABCA-3_matched.npy
  if [ ! -f $S ]; then
    [ -f data/two_mouse_both.h5ad ] || python -c "
import anndata as ad
a = ad.read_h5ad('$MER'); b = ad.read_h5ad('$A3')
c = ad.concat([a, b], join='inner'); c.obs_names_make_unique(); c.write_h5ad('data/two_mouse_both.h5ad'); print(c.shape)"
    run scvi_two_mouse python embeddings/scvi_baseline.py --h5ad data/two_mouse_both.h5ad --out emb --name TwoMouse --epochs 60
  fi
  run two_mouse_core    python experiments/core_benchmark.py       --h5ad $A3 --out $R/core_mouse3   --emb scVI=$S
  run two_mouse_niche   python experiments/distance_niche_tests.py --h5ad $A3 --out $R/extra3_mouse3 --emb scVI=$S
  run two_mouse_mapping python experiments/two_mouse_mapping.py --q $MER --r $A3 --out $R/mapping --emb scVI=$S:$S
  if [ -f $N3 ] && [ -f $N4 ]; then      # Nicheformer on both mice (made with embeddings/nicheformer_embed.py)
    run two_mouse_mapping_nf python experiments/two_mouse_mapping.py --q $MER --r $A3 --out $R/mapping_nf --emb scVI=$S:$S Nicheformer=$N4:$N3
    run two_mouse_core_nf    python experiments/core_benchmark.py --h5ad $A3 --out $R/core_mouse3_nf --emb scVI=$S Nicheformer=$N3
    run two_mouse_niche_nf   python experiments/distance_niche_tests.py --h5ad $A3 --out $R/extra3_mouse3_nf --emb scVI=$S Nicheformer=$N3
    run two_mouse_niche30_nf python experiments/distance_niche_tests.py --h5ad $A3 --out $R/extra3_mouse3_nf --emb scVI=$S Nicheformer=$N3 --dim 30 --skip_d
  fi
}

# late_one <results tag> <models...> : the full test battery for models that arrived late
# (datasets in $DSETS, default all three)
late_one() {
  local T=$1 ds H CH TAG ALT Q E R m f; shift
  for ds in ${DSETS:-merfish xenium cosmx}; do
    case $ds in
      merfish) H=$MER; CH=$MER;        TAG=$MER_TAG; ALT=$MER_ALT; Q="--all_cells";;
      xenium)  H=$XEN; CH=$XEN_COUNTS; TAG=$XEN_TAG; ALT=$XEN_ALT; Q="--query results/covet_query_xenium.json";;
      cosmx)   H=$COS; CH=$COS_COUNTS; TAG=$COS_TAG; ALT=$COS_ALT; Q="--query results/covet_query_cosmx.json";;
    esac
    have $H || continue
    E=$(embs $TAG $ALT scVI "$@"); R=results/new_models/$T/$ds
    [ "$E" = "$(embs $TAG $ALT scVI 2>/dev/null)" ] && continue      # none of these models exists for this dataset
    run ${T}_${ds}_core   python experiments/core_benchmark.py --h5ad $H --label class --out $R/core --positional Novae STAGATE GraphST --emb $E
    run ${T}_${ds}_extra1 python experiments/within_type_tests.py    --h5ad $H --out $R/extra1 --emb $E
    run ${T}_${ds}_extra2 python experiments/neighbour_tests.py      --h5ad $H --out $R/extra2 --emb $E
    run ${T}_${ds}_extra3 python experiments/distance_niche_tests.py --h5ad $H --out $R/extra3 --emb $E
    run ${T}_${ds}_extra3_dim30 python experiments/distance_niche_tests.py --h5ad $H --out $R/extra3 --emb $E --dim 30 --skip_d
    for m in "$@"; do
      f=$(embfile $m $TAG $ALT) || continue
      run ${T}_${ds}_covet_$m python scoring/score.py --h5ad $CH --emb $f --obs ${f%.npy}_obs.npy $Q \
          --model $m --dataset $TAG --k_values 30 --out_dir $R/covet_$m
    done
  done
}

stage_late_models() {
  late_one gf_stagate Geneformer STAGATE
  late_one graphst_novae_cellplm GraphST Novae CellPLM
  # CosMx scGPT / scGPT-spatial were re-made from raw counts (the first version used log-normalised values)
  DSETS=cosmx late_one scgpt_cosmx_v2 scGPT scGPT-spatial
  run late_summary python experiments/summarize_late_models.py
  [ -f $COS ] && run equivalence_cosmx_scgpt python experiments/equivalence_cosmx_scgpt_rerun.py
}

stage_summaries() {
  run k_sweep python experiments/collect_k_sweep.py
  run build_results python figures/build_results.py      # results/ -> figures/output/results_master.csv
  run make_tables   python figures/make_tables.py        # -> figures/output/tables/*.tex (report Tables 1, 2, 3)
  run make_figures  python figures/make_figures.py       # -> figures/output/figs/fig_main, fig_checks (report Figs 2-3)
}

[ $# -eq 0 ] && { sed -n '2,20p' "$0"; exit 1; }
for st in "$@"; do
  if [ "$st" = all ]; then
    for s in baselines merfish xenium cosmx covet tests readers finetune two_section two_mouse late_models summaries; do
      echo "=== $s"; stage_$s; done
  elif declare -f stage_$st > /dev/null; then echo "=== $st"; stage_$st
  else echo "unknown stage: $st"; exit 1; fi
done
