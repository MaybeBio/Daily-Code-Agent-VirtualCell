#!/bin/bash
# Re-run stage 5 for every steering output whose evaluation is older than results/.metric_fix_stamp
cd /home/sgoudarzi/CS294_Final_Project_Interpretability
for npz in results/steer/*/*/steer_tier*.npz; do
  run=$(echo $npz | cut -d/ -f3); cfg=$(echo $npz | cut -d/ -f4); tier=$(basename $npz .npz | sed 's/steer_tier//')
  L=$(echo $cfg | sed -E 's/^L([0-9]+)_.*/\1/'); rest=$(echo $cfg | sed -E 's/^L[0-9]+_//'); level=${rest%%_*}; tag=""; [ "$rest" != "$level" ] && tag="_${rest#*_}"
  out=results/eval/$run/${cfg}_tier${tier}_selected.parquet
  [ -n "$ONLY" ] && [[ ! $run =~ $ONLY ]] && continue
  if [ -f $out ]; then /home/sgoudarzi/miniconda/bin/python -c "import pyarrow.parquet as pq,sys; sys.exit(0 if any(c.startswith('keepbal_') for c in pq.read_schema('$out').names) else 1)" && continue; fi
  squeue -u $USER -h -o "%j" | grep -q "^re_${run}_${cfg}_t${tier}$" && continue
  case $run in
    tcell_indep_scgpt) ds=tcell_indep; X="--ref_run tcell_scgpt --alpha_from results/eval/tcell_scgpt/L${L}_token_tier${tier}_selected.parquet --indep szabo2019_blood_CD4_act_vs_rest.csv";;
    tcell_geneformer*) continue;;
    tcell_*) ds=tcell; X="--indep szabo2019_blood_CD4_act_vs_rest.csv";;
    pbmc_*) ds=pbmc; X="";;
    *) continue;;
  esac
  [ -n "$tag" ] && X="$X --tag $tag"
  echo "rerun $run $cfg tier$tier: $(sbatch --parsable --job-name=re_${run}_${cfg}_t${tier} scripts/slurm/cpu.sbatch scripts/05_evaluate.py --run $run --dataset $ds --layer $L --level $level --tier $tier $X)"
done
