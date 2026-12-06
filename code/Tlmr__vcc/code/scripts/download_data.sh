#!/usr/bin/env bash
# Pulls Virtual Cell Challenge 2026 reference data via the official `vcc` CLI.
#
# Requires: `pip install vcc-cli` (already in requirements.txt) and an authenticated
# session — run once, in your own terminal (never paste the token into a chat):
#
#   printf '%s' "PASTE_YOUR_TOKEN" | vcc login --token-stdin
#
# Get a token at https://virtualcellchallenge.org/app/credentials (requires your
# registered challenge account — this step can't be automated for you).
set -euo pipefail

DEST="$(cd "$(dirname "${BASH_SOURCE[0]}")/.." && pwd)/data/raw"
mkdir -p "${DEST}"

echo "Checking auth..."
vcc whoami || {
  echo "Not logged in. Run: printf '%s' \"TOKEN\" | vcc login --token-stdin" >&2
  echo "(get a token at https://virtualcellchallenge.org/app/credentials)" >&2
  exit 1
}

echo "Available datasets:"
vcc datasets list

echo "Downloading controls bundle -> ${DEST}"
vcc datasets download controls -o "${DEST}/vcc_2026_controls.zip"
unzip -o -j "${DEST}/vcc_2026_controls.zip" "*gene_names.csv" "*pert_counts.csv" -d "${DEST}"

echo "Done. Data in ${DEST}"
