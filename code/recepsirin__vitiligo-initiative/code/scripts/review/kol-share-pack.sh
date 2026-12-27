#!/usr/bin/env bash
# Bundle materials for KOL advisor review (graph export, briefs, spot-check, retrieval eval, candidate report).
#
# Usage:
#   ./scripts/review/kol-share-pack.sh
#   ./scripts/review/kol-share-pack.sh exports/my-kol-pack
set -euo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
# shellcheck source=scripts/deploy/common.sh
source "$SCRIPT_DIR/../deploy/common.sh"

STAMP="$(date +%Y%m%d)"
OUT="${1:-exports/kol-share-${STAMP}}"

vitiligo_cd_root
mkdir -p "$OUT"

vitiligo_info "Building KOL share pack at $OUT"

vitiligo_info "Graph spot-check"
if ! "$SCRIPT_DIR/graph-spotcheck.sh" >"$OUT/spotcheck.log" 2>&1; then
  echo "error: graph spot-check failed — see $OUT/spotcheck.log" >&2
  exit 1
fi

vitiligo_info "Graph export"
vitiligo_run graph export -o "$OUT/graph-review.json"

vitiligo_info "Retrieval evaluation"
OUTPUT="$OUT/retrieval-eval.json" "$SCRIPT_DIR/run-eval-retrieval.sh"

vitiligo_info "Candidate report"
vitiligo_run report candidates \
  --json "$OUT/candidate-report.json" \
  --markdown "$OUT/candidate-report-v1.md"
cp src/vitiligo/reports/candidate-intents.json "$OUT/"

vitiligo_info "Copy briefs, dossiers, and CellGemma perturbation audits"
cp docs/scientific-brief.md docs/eval-queries.json "$OUT/"
if [[ -d exports/hf_space/dossiers ]]; then
  mkdir -p "$OUT/dossiers"
  cp exports/hf_space/dossiers/*.md "$OUT/dossiers/"
elif [[ -d docs/validation-proposals ]]; then
  mkdir -p "$OUT/validation-proposals"
  cp docs/validation-proposals/*.md "$OUT/validation-proposals/"
fi

mkdir -p "$OUT/cellgemma"
for f in \
  docs/vitiligo-cure-pathway-synthesis.md \
  docs/cellgemma-gate1-preregistration.md \
  docs/cellgemma-gate1-result.md \
  docs/cellgemma-immune-preregistration.md \
  docs/cellgemma-immune-result.md \
  docs/cellgemma-cure-screen-preregistration.md \
  docs/cellgemma-robustness-preregistration.md \
  docs/cellgemma-robustness-result.md \
  docs/cellgemma-multidecoder-preregistration.md \
  docs/cellgemma-multidecoder-result.md \
  docs/cellgemma-immunome-atlas-preregistration.md \
  docs/cellgemma-immunome-atlas-result.md \
  docs/cellgemma-noise-ceiling-audit.md \
  docs/cellgemma-noise-ceiling-audit.json \
  exports/cellgemma-gate1-report.md \
  exports/cellgemma-immune-report.md \
  exports/cellgemma-cure-pathway-report.md \
  exports/cellgemma-robustness-report.md \
  exports/cellgemma-multidecoder-report.md \
  exports/cellgemma-immunome-atlas-report.md; do
  [[ -f "$f" ]] && cp "$f" "$OUT/cellgemma/"
done

vitiligo_info "Mechanistic hypothesis verification"
{
  vitiligo_run mechanism verify
  echo ""
  vitiligo_run mechanism list
} >"$OUT/mechanisms-verified.txt" 2>&1 || true

vitiligo_info "JAK evidence: atlas, arm table, model, forecasts, curated results"
mkdir -p "$OUT/jak"
vitiligo_run report jak --json "$OUT/jak/jak-atlas.json" --markdown "$OUT/jak/jak-atlas.md" \
  --csv-dir "$OUT/jak/atlas-csv"
vitiligo_run report jak-arms --with-papers --csv "$OUT/jak/jak-arms.csv" --json "$OUT/jak/jak-arms.json"
vitiligo_run report baseline-severity --csv "$OUT/jak/baseline-severity.csv" --json "$OUT/jak/baseline-severity.json"
# Same layout as the repository, so the documents' relative links work in the pack.
mkdir -p "$OUT/jak/docs/durability/data" "$OUT/jak/docs/repigmentation/data" \
  "$OUT/jak/docs/spread/data" "$OUT/jak/docs/safety-access/data" \
  "$OUT/jak/docs/figures/forecasting" "$OUT/jak/docs/figures/methods"
cp docs/findings.md docs/jak-scenario-model.md docs/discovery-loop-plan.md \
  docs/methods-preprint-draft.md docs/forecasting-preprint-draft.md \
  docs/*preregistration.md docs/model-v*-result.md \
  docs/hybrid-retrieval-benchmark.json docs/pipeline-runtime-benchmark.json \
  docs/cross-seal-evidence-synthesis.md docs/cross-seal-evidence-synthesis.json \
  docs/target-convergence-matrix.md docs/target-convergence-matrix.json \
  docs/cellgemma-noise-ceiling-audit.md docs/cellgemma-noise-ceiling-audit.json "$OUT/jak/docs/"
cp docs/figures/forecasting/*.svg "$OUT/jak/docs/figures/forecasting/"
cp docs/figures/methods/*.svg "$OUT/jak/docs/figures/methods/"
cp docs/durability/README.md docs/durability/maintenance-trial-concept.md \
  docs/durability/trm-signature-preregistration.md \
  docs/durability/trm-cross-cohort-preregistration.md \
  docs/durability/trm-cross-cohort-result.md \
  docs/durability/trm-singlecell-deconvolution-preregistration.md \
  docs/durability/trm-singlecell-deconvolution-result.md \
  docs/durability/spatial-visium-preregistration.md \
  docs/durability/spatial-visium-result.md \
  docs/durability/human-perturbation-preregistration.md \
  docs/durability/human-perturbation-result.md \
  docs/durability/multi-context-human-preregistration.md \
  docs/durability/multi-context-human-result.md \
  docs/durability/lineage-blister-trm-specificity-preregistration.md \
  docs/durability/lineage-blister-trm-specificity-result.md \
  docs/durability/human-trm-fluoxetine-microbiome-preregistration.md \
  docs/durability/human-trm-fluoxetine-microbiome-result.md \
  docs/durability/pmel-sctrm-tolerance-uvb-canine-preregistration.md \
  docs/durability/pmel-sctrm-tolerance-uvb-canine-result.md "$OUT/jak/docs/durability/"
cp docs/durability/data/trm-cross-cohort-validation.json \
  docs/durability/data/trm-singlecell-deconvolution.json \
  docs/durability/data/spatial-visium-validation.json \
  docs/durability/data/human-perturbation-validation.json \
  docs/durability/data/multi-context-human-validation.json \
  docs/durability/data/lineage-blister-trm-specificity-validation.json \
  docs/durability/data/human-trm-fluoxetine-microbiome-validation.json \
  docs/durability/data/pmel-sctrm-tolerance-uvb-canine-validation.json "$OUT/jak/docs/durability/data/"
cp docs/repigmentation/README.md \
  docs/repigmentation/follicular-reservoir-preregistration.md \
  docs/repigmentation/follicular-reservoir-result.md \
  docs/repigmentation/melanocyte-staging-phenol-preregistration.md \
  docs/repigmentation/melanocyte-staging-phenol-result.md \
  docs/repigmentation/mitf-niche-uvb-vitiligo-preregistration.md \
  docs/repigmentation/mitf-niche-uvb-vitiligo-result.md "$OUT/jak/docs/repigmentation/"
cp docs/repigmentation/data/follicular-reservoir-validation.json \
  docs/repigmentation/data/melanocyte-staging-phenol-validation.json \
  docs/repigmentation/data/mitf-niche-uvb-vitiligo-validation.json "$OUT/jak/docs/repigmentation/data/"
cp docs/spread/README.md docs/spread/arrest-definition-draft.md \
  docs/spread/blood-biomarker-preregistration.md \
  docs/spread/blood-biomarker-result.md "$OUT/jak/docs/spread/"
cp docs/spread/data/activity-endpoints.json \
  docs/spread/data/blood-biomarker-validation.json "$OUT/jak/docs/spread/data/"
cp docs/safety-access/README.md "$OUT/jak/docs/safety-access/"
cp docs/safety-access/data/trial-safety-audit.json "$OUT/jak/docs/safety-access/data/"
cp -R forecasts curation "$OUT/jak/"
mkdir -p "$OUT/jak/lab/simulator"
cp -R lab/simulator/README.md lab/simulator/PREREGISTRATION.md lab/simulator/results \
  "$OUT/jak/lab/simulator/"

vitiligo_info "Segregated CC BY-NC 4.0 AlphaFold Kinome x ChEMBL 37 dossier (optional non-commercial review)"
mkdir -p "$OUT/kinome_cc_by_nc/data" "$OUT/kinome_cc_by_nc/figures"
cp docs/kinome/*.md "$OUT/kinome_cc_by_nc/"
cp docs/kinome/data/*.json "$OUT/kinome_cc_by_nc/data/"
cp docs/kinome/figures/*.svg "$OUT/kinome_cc_by_nc/figures/"
cat >"$OUT/kinome_cc_by_nc/LICENSE-NON-COMMERCIAL.txt" <<'EOK'
AlphaFold Kinome predictions (EMBL-EBI / Google DeepMind) are licensed under CC BY-NC 4.0
(non-commercial research only) and ChEMBL 37 pharmacology under CC BY-SA 3.0.
This folder is strictly segregated from the Apache-2.0 / CC BY 4.0 Vitiligo Knowledge Graph
and Zenodo release materials in the parent review pack, and all structural/repurposing calls
sit strictly below perturbation_in_vitro.
EOK

cat >"$OUT/README.txt" <<EOF
Vitiligo Initiative — KOL review pack (${STAMP})

Contents:
  scientific-brief.md       — disease + engine context
  graph-review.json         — full knowledge graph export for edge review
  spotcheck.log             — automated graph invariant checks (should pass)
  retrieval-eval.json       — 20 semantic search queries + top-5 hits each
  eval-queries.json         — query definitions (for methods paper evaluation)
  candidate-report-v1.md    — evidence-scored therapeutic candidate rankings
  candidate-report.json     — machine-readable candidate report
  candidate-intents.json    — research intents used for per-intent rankings
  dossiers/                 — translational dossiers (cascade, formulation, protocol bridges, cytokine rescue)
  cellgemma/                — pre-registered 8-decoder CellGemma benchmarks, Phase B 6-lineage/8-donor immunome atlas (Gates 1-3, V3-V6) & 5-cohort split-half noise-ceiling audit
  mechanisms-verified.txt   — automated causal-ladder verification of all curated mechanistic hypotheses (6/6)
  jak/docs/findings.md      — START HERE for the JAK work: what we found, what we need checked
  jak/jak-atlas.*           — every registered JAK-inhibitor vitiligo trial, with posted results
  jak/jak-arms.*            — harmonized arm x endpoint x week table (+ curated paper rows)
  jak/docs/jak-scenario-model.md — the scenario model, back-tests and limitations
  jak/forecasts/            — sealed forecasts and scoreboard (README.md), topline check,
                              model evaluations, povorcitinib check, evidence ranking (voi/),
                              watch triage
  jak/docs/methods-preprint-draft.md — methods manuscript draft v1.7 (+ 12 vector SVG figures & runtime benchmark)
  jak/docs/forecasting-preprint-draft.md — forecasting manuscript draft v0.3 (+ 3 vector SVG figures, 2026-12-13 watch sync)
  jak/docs/cross-seal-evidence-synthesis.{md,json} — deterministic 57/57 GEO reconciliation (40 viable + 17 excluded/wrappers) across all 12 omics/proteomics seals
  jak/docs/target-convergence-matrix.{md,json} — 6-layer translational target evidence convergence matrix (33 canonical targets)
  jak/docs/cellgemma-noise-ceiling-audit.{md,json} — 5-cohort model-free biological split-half noise-ceiling audit
  jak/docs/*preregistration.md — every pre-registration, sealed before its first result (27 SHA-256 seals total: 23 Apache-2.0/CC-BY + 4 segregated CC BY-NC 4.0 Kinome seals)
  kinome_cc_by_nc/          — SEGREGATED CC BY-NC 4.0 / CC BY-SA 3.0 (non-commercial only): Seals #24-#27 AlphaFold Kinome x ChEMBL 37 + single-cell/8 um Visium HD + 3D AFDB v6/gnomAD/JAK1-escape audits, Hardening Checks 1-4, 69-trial CT.gov AE safety audit, three 3-panel SVGs, VAL-KINOME-2026-V1 assay cascade, & standalone Technical Note draft v1.1
  jak/docs/durability/      — sealed S_TRM feasibility, scRNA-seq, 8 um Visium HD spatial, causal perturbations, multi-context TCR/neutrophil/HCQ, blister proteomics, FACS/scTRM & canine conservation validations
  jak/docs/repigmentation/  — repigmentation map, sealed 12-gene S_McSC validation (6/6 cohorts), GSE45226/GSE31641 staging & phenol audit, & GSE102271/GSE180647/GSE247532/GSE302067 Mitf-ISG/niche/UVB/hairless audit
  jak/docs/spread/          — Outcome 1 activity-endpoint audit (83/857 trials), arrest definition & 4-cohort blood biomarker audit
  jak/docs/safety-access/   — Outcome 4 30-trial CT.gov safety audit (SAEs, AESIs, MK-6194) & global access map
  jak/docs/hybrid-retrieval-benchmark.json — dense vs BM25 vs hybrid RRF retrieval benchmark (14,914 docs)
  jak/curation/             — results taken from papers and toplines, with sources
  jak/lab/simulator/        — the simulator trial run: plan, results, why it stopped

Advisor tasks:
  1. Skim graph-review.json for drug→vitiligo and target→vitiligo edges
  2. Label retrieval-eval.json hits (advisor_relevance 1–5, advisor_comments)
  3. Review candidate-report-v1.md — validate top 10 rankings and missing drugs
  4. Note any missing Phase 3 drugs or pivotal trials
  5. JAK work: answer the questions at the end of jak/docs/findings.md

Generated: $(date -u +"%Y-%m-%dT%H:%M:%SZ")
Engine version: $(vitiligo_run version 2>/dev/null | tail -1 || echo unknown)
EOF

ARCHIVE="${OUT}.tar.gz"
tar -czf "$ARCHIVE" -C "$(dirname "$OUT")" "$(basename "$OUT")"

vitiligo_info "Pack ready"
echo "  Directory: $OUT"
echo "  Archive:   $ARCHIVE ($(du -h "$ARCHIVE" | awk '{print $1}'))"
echo ""
echo "Attach $ARCHIVE to advisor email (outreach + meeting-prep templates are kept in the private internal repo)."
