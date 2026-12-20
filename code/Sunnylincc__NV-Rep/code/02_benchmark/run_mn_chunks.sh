# usage: sh run_mn_chunks.sh  -> runs the next missing chunk (one per call), merges seeds when complete
cd "$(dirname "$0")"; mkdir -p chunks
for s in 42 123 456 789 1024; do
  [ -f scgpt_MN_seed${s}.npy ] && continue
  for c in 0 1 2 3 4 5 6 7 8; do
    f=chunks/MN_s${s}_c${c}.npy
    [ -f $f ] && continue
    ${PYTHON_SCGPT:-python} scgpt_embed_chunk.py MN $f $s $c > chunks/log_${s}_${c}.txt 2>&1
    echo "done seed $s chunk $c"; exit 0
  done
  ${PYTHON:-python} -c "import numpy as np; np.save('scgpt_MN_seed${s}.npy', np.concatenate([np.load(f'chunks/MN_s${s}_c{c}.npy') for c in range(9)]))"
  echo "merged seed $s"
done
echo ALL_DONE
