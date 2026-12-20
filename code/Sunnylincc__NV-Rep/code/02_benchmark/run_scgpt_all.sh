cd "$(dirname "$0")"
for ds in RGC MN; do for s in 42 123 456 789 1024; do
  [ -f scgpt_${ds}_seed${s}.npy ] || ${PYTHON_SCGPT:-python} scgpt_embed.py $ds scgpt_${ds}_seed${s}.npy $s > log_gpt_${ds}_${s}.txt 2>&1
done; done
echo ALLDONE > scgpt_done.txt
