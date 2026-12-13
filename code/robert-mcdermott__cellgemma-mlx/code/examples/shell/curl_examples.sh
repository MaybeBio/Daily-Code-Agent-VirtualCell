#!/bin/bash
# The CellGemma web app's API from the shell. Start the app first: ./start.sh
# Run from the repository root:  bash examples/shell/curl_examples.sh
set -euo pipefail
S="${CELLGEMMA_APP:-http://127.0.0.1:18792}"
PY="${PYTHON:-.venv/bin/python}"   # only used to pretty-print JSON

# App information and the decoder list.
curl -s "$S/v1/info" | "$PY" -m json.tool
curl -s "$S/v1/decoders" | "$PY" -c 'import json,sys; [print(d["name"], "-", d["description"]) for d in json.load(sys.stdin)]'

# Knowledge-graph sentence that CellGemma uses to describe a gene.
curl -s "$S/v1/kg/GPNMB" | "$PY" -c 'import json,sys; print(json.load(sys.stdin)["sentence"][:300])'

# The exact prompt the model receives (no model call).
curl -s "$S/v1/prompt?decoder=k562&bundled_cell=0" -H "Content-Type: application/json" \
  -d '{"type": "knockdown", "genes": ["MYC"]}' | "$PY" -c 'import json,sys; print(json.load(sys.stdin)["prompt"][:400])'

# One prediction (about a minute: one 512-token sample).
curl -s "$S/v1/predict" -H "Content-Type: application/json" -d '{
  "perturbation": {"type": "drug", "name": "Panobinostat",
                   "smiles": "Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1", "concentration": 0.5, "unit": "uM"},
  "control": {"decoder": "tahoe", "bundled_cell": 0},
  "sampling": {"replicates": 1, "max_new_tokens": 512, "seed": 42},
  "top": 10}' | "$PY" -c 'import json,sys; d=json.load(sys.stdin); [print(r["direction"], r["gene"], r["mean_lfc"]) for r in d["top_genes"]]'

# A screen from a CSV, queued as a background job (6 rows x 3 replicates: several minutes).
# 256 tokens per sample keeps this demo short. Use 1,024 or more for real work.
JOB=$(curl -s "$S/v1/jobs/csv" -F file=@examples/screens/dose_response_example.csv \
  -F name=dose-response -F decoder=tahoe -F bundled_cell=0 -F replicates=3 -F max_new_tokens=256 -F readout_genes=MDM2 \
  | "$PY" -c 'import json,sys; print(json.load(sys.stdin)["id"])')
echo "job: $JOB"
curl -s "$S/v1/jobs/$JOB" | "$PY" -c 'import json,sys; j=json.load(sys.stdin); print(j["status"], j["n_done"], "/", j["n_total"])'
echo "Check progress on the Screens tab of the app, or with:"
echo "  curl -s $S/v1/jobs/$JOB"
echo "When it has completed:"
echo "  curl -s -o summary.csv $S/v1/jobs/$JOB/files/summary.csv"
echo "To cancel it now:"
echo "  curl -s -X POST $S/v1/jobs/$JOB/cancel"
