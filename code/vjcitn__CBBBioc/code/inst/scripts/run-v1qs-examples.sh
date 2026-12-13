#!/usr/bin/env bash
# Update CBBBioc from GitHub, reinstall it, and run a small sample of v1qs
# questions through it against the model already being served on this host
# (e.g. gpt-oss-20b via t4-coder.sh on the bare-metal A100). Assumes Pi and a
# running llama-server are already set up on this host (t4-coder.sh install
# && t4-coder.sh start).
#
# Usage: ./run-v1qs-examples.sh [out_dir]
#
# Env vars (all optional, see run-v1qs-examples.R for the full list):
#   CBB_DIR            path to the CBBBioc git checkout, default $HOME/CBBBioc
#   CBB_MODEL          Pi model string, default "llama-cpp/gpt-oss-20b"
#   CBB_QUESTION_IDS   space-separated question_ids to run
#   CBB_SKIP_UPDATE    set to 1 to skip the git pull + reinstall step
set -euo pipefail

log()  { printf '\033[1;34m[v1qs-examples]\033[0m %s\n' "$*"; }
die()  { printf '\033[1;31m[v1qs-examples] ERROR:\033[0m %s\n' "$*" >&2; exit 1; }

CBB_DIR="${CBB_DIR:-$HOME/CBBBioc}"
OUT_DIR="${1:-$HOME/v1qs-run-$(date +%Y%m%d-%H%M%S)}"

[[ -d "$CBB_DIR" ]] || die "CBB_DIR=$CBB_DIR not found; clone https://github.com/vjcitn/CBBBioc there first."

if [[ "${CBB_SKIP_UPDATE:-0}" != "1" ]]; then
  log "Checking $CBB_DIR is up to date with origin/main..."
  git -C "$CBB_DIR" fetch origin main
  cbb_local_head=$(git -C "$CBB_DIR" rev-parse HEAD)
  remote_head=$(git -C "$CBB_DIR" rev-parse origin/main)
  if [[ "$cbb_local_head" != "$remote_head" ]]; then
    log "Local HEAD ($cbb_local_head) differs from origin/main ($remote_head); pulling..."
    git -C "$CBB_DIR" pull --ff-only origin main
  else
    log "Already at origin/main ($cbb_local_head)."
  fi

  log "Installing CBBBioc from $CBB_DIR..."
  R CMD INSTALL --no-build-vignettes --no-manual "$CBB_DIR" \
    || die "R CMD INSTALL failed -- check Imports (BiocFileCache, jsonlite) are installed."
else
  log "CBB_SKIP_UPDATE=1; using whatever CBBBioc is already installed."
fi

command -v pi >/dev/null 2>&1 || die "pi not found on PATH -- is t4-coder.sh's Pi install set up?"

log "Running examples into $OUT_DIR"
mkdir -p "$OUT_DIR"
Rscript "$CBB_DIR/inst/scripts/run-v1qs-examples.R" "$OUT_DIR"
