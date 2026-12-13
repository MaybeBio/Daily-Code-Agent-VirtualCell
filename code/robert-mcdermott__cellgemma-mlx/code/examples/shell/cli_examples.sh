#!/bin/bash
# The `cellgemma` command line. Run from the repository root after ./setup.sh:
#   bash examples/shell/cli_examples.sh
# Each command uses the web app's model if the app is running, and loads MLX itself otherwise.
set -euo pipefail
cellgemma() { .venv/bin/cellgemma "$@"; }   # or: source .venv/bin/activate

# No model needed: the 13 decoders, a gene's knowledge-graph sentence, and an exact prompt.
cellgemma info
cellgemma kg MYC | head -c 300; echo
cellgemma prompt --decoder k562 --knockdown MYC | head -c 600; echo

# Google's reference example, one quick sample.
cellgemma predict --drug Panobinostat --smiles 'Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1' \
  --concentration 0.5 --replicates 1 --max-new-tokens 512 --seed 42

# A knockdown with replicates, readout genes and a JSON result file.
mkdir -p results
cellgemma predict --decoder k562 --knockdown MYC --replicates 3 --max-new-tokens 512 --seed 7 \
  --readout GYPB HBZ NPM1 --out results/myc_knockdown.json

# A resumable screen from a CSV: run the same command again to continue after an interruption.
# 256 tokens per sample keeps this demo to a few minutes. Use 1,024 or more for real work.
cellgemma screen --perturbations examples/screens/dose_response_example.csv \
  --replicates 3 --max-new-tokens 256 --seed 1 --readout MDM2 --out results/dose_response

# Other useful commands (not run here):
#   cellgemma smiles Panobinostat      look up a verified SMILES in PubChem (sends the name to PubChem)
#   cellgemma preprocess --h5ad my.h5ad --decoder tahoe --control-key treatment \
#       --control-value DMSO --layer counts --out my_control.json
#   cellgemma predict --control-json my_control.json --drug ... --smiles ... --concentration ...
