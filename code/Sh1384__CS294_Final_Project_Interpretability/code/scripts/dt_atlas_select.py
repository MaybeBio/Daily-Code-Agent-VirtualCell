"""TranscriptFormer atlas arm, stage 3 (CPU): link the atlas-trained dictionaries + in-distribution references into
results/dicts/tcell_transcriptformer_atlas/L<l>_token (scripts/09_atlas_link.py) and score them on the Cano-Gamez
TRAIN cells (scripts/03_select_annotate.py --dict_run). Same two steps as scripts/slurm/atlas_select.sbatch,
with the TranscriptFormer run names.   usage: python scripts/dt_atlas_select.py <layer>
"""
import subprocess
import sys

L = sys.argv[1]
PY = sys.executable
subprocess.run([PY, "-u", "scripts/09_atlas_link.py", "--run", "tcell_transcriptformer", "--atlas_run", "atlas_transcriptformer",
                "--combined", "tcell_transcriptformer_atlas", "--layers", L], check=True)
subprocess.run([PY, "-u", "scripts/03_select_annotate.py", "--run", "tcell_transcriptformer", "--dataset", "tcell", "--layer", L,
                "--dict_run", "tcell_transcriptformer_atlas"], check=True)
