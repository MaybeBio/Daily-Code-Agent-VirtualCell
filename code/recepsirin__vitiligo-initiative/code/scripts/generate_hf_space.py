#!/usr/bin/env python3
"""Check the Hugging Face Space folder (exports/hf_space) before it is deployed.

    python scripts/generate_hf_space.py          # check
    python scripts/generate_hf_space.py --sync   # copy pipeline outputs in, then check

The Space is a static page: `index.html`, `style.css` and `app.js` draw every table
from the JSON files beside them. A missing file is a broken view, and a stale file
is a wrong number on a public page. Three checks; any one failing exits non-zero:

- **Every file the page loads is there and parses**: the JSON files `app.js` names,
  and every local file `index.html` links to.
- **No data file has drifted from the pipeline output it is a copy of.** `--sync`
  copies the pipeline outputs over the Space's copies first.
- **Each gzipped twin says what its plain file says.** The page reads
  each file's `.json.gz` twin; a twin left behind by a re-export would show stale rows.

`trials.json`, `data_pipeline.json`, `trial_results.json` and `genes.json` are written
into the Space by `scripts/export_space_trials.py`, `scripts/export_space_pipeline.py`,
`scripts/export_space_results.py` (which reads `trials.json`) and
`scripts/export_space_genes.py` (which reads `data_pipeline.json` and the
knowledge-graph release); run them in that order.
`anatomical_model.json` is specified by hand, so it has no pipeline output to
compare against.
"""

from __future__ import annotations

import argparse
import gzip
import json
import re
import shutil
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent.parent
SPACE = ROOT / "exports" / "hf_space"

# Space file -> the pipeline output it is a copy of.
SOURCES = {
    "gnn_pairwise_synergy_matrix.json": "exports/gnn_pairwise_synergy_matrix.json",
    "gnn_reranked_candidates.json": "exports/gnn_reranked_candidates.json",
    "reverse_target_screening.json": "exports/reverse_target_screening.json",
    "gnn_train_results.json": "exports/gnn_train_results.json",
    "cellgemma_gate1_benchmark.json": "exports/cellgemma_gate1_benchmark.json",
    "cellgemma_immune_benchmark.json": "exports/cellgemma_immune_benchmark.json",
    "cellgemma_cure_pathway_screen.json": "exports/cellgemma_cure_pathway_screen.json",
    "cellgemma_robustness_validation.json": "exports/cellgemma_robustness_validation.json",
    "cellgemma_multidecoder_benchmark.json": "exports/cellgemma_multidecoder_benchmark.json",
    "cellgemma_immunome_atlas.json": "exports/cellgemma_immunome_atlas.json",
    "maintenance-cost.json": "docs/durability/data/maintenance-cost.json",
    "trm_signature.json": "docs/durability/data/trm-signature-reference.json",
    "validation_ledger.json": "exports/validation_ledger.json",
    "cross_seal_synthesis.json": "docs/cross-seal-evidence-synthesis.json",
    "target_convergence_matrix.json": "docs/target-convergence-matrix.json",
    "cellgemma_noise_ceiling_audit.json": "docs/cellgemma-noise-ceiling-audit.json",
    "kinome_audit_summary.json": "docs/kinome/data/kinome-space-summary.json",
    "fig_kinome_signaling_and_repurposing.svg": "docs/kinome/figures/fig_kinome_signaling_and_repurposing.svg",
    "fig_kinome_singlecell_spatial.svg": "docs/kinome/figures/fig_kinome_singlecell_spatial.svg",
    "fig_kinome_structure_genetics_escape.svg": "docs/kinome/figures/fig_kinome_structure_genetics_escape.svg",
    "human_genetics_druggability.json": "docs/durability/data/human-genetics-druggability-validation.json",
    "topical_potency_selectivity.json": "docs/durability/data/topical-potency-selectivity-validation.json",
    "val_niche_wetlab_power.json": "docs/durability/data/val-niche-wetlab-power.json",
    "val_niche_sow_and_plates.json": "docs/durability/data/val-niche-sow-and-plates.json",
    "trophic_receptor_rescue.json": "docs/repigmentation/data/trophic-receptor-rescue-validation.json",
    "topical_coformulation_safety.json": "docs/durability/data/topical-coformulation-exposure-safety.json",
    "gnn_temporal_backtest.json": "docs/gnn-temporal-backtest.json",
    "extractor_structural_audit.json": "docs/relations/extractor-structural-audit.json",
    "fig15_human_genetics_druggability_safety.svg": "docs/figures/methods/fig15_human_genetics_druggability_safety.svg",
    "fig16_topical_potency_kit_selectivity.svg": "docs/figures/methods/fig16_topical_potency_kit_selectivity.svg",
    "fig17_val_niche_wetlab_power.svg": "docs/figures/methods/fig17_val_niche_wetlab_power.svg",
    "fig18_gnn_temporal_backtest.svg": "docs/figures/methods/fig18_gnn_temporal_backtest.svg",
    "fig19_extractor_audit.svg": "docs/figures/methods/fig19_extractor_audit.svg",
    "fig20_trophic_receptor_rescue.svg": "docs/figures/methods/fig20_trophic_receptor_rescue.svg",
    "fig21_topical_coformulation_safety.svg": "docs/figures/methods/fig21_topical_coformulation_safety.svg",
}


def _fresh_validation_ledger_bytes() -> bytes:
    """Serialize the live validation ledger deterministically to catch stale exports."""
    from vitiligo.reports.validation_ledger import build_validation_ledger

    payload = {
        "title": "Vitiligo Initiative — Pre-Registration, Mechanism & Safety Validation Ledger",
        "produced_by": "scripts/export_space_validations.py (vitiligo.reports.validation_ledger)",
        **build_validation_ledger(root=ROOT),
    }
    return (json.dumps(payload, ensure_ascii=False, indent=2, allow_nan=False) + "\n").encode(
        "utf-8"
    )


def loaded_files() -> list[str]:
    """Files the page needs: the data `app.js` fetches and what `index.html` links to."""
    script = (SPACE / "app.js").read_text(encoding="utf-8")
    table = re.search(r"\bFILES = \{(.*?)\}", script, re.S)
    if not table:
        raise SystemExit(
            "app.js: the FILES table was not found, so the data files cannot be listed"
        )
    data = re.findall(r"'([^']+\.json)'", table.group(1))
    page = (SPACE / "index.html").read_text(encoding="utf-8")
    linked = [
        ref for ref in re.findall(r'(?:href|src)="([^"#]+)"', page) if not re.match(r"[a-z]+:", ref)
    ]
    return sorted({"index.html", *data, *linked})


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument(
        "--sync", action="store_true", help="copy pipeline outputs into the Space folder first"
    )
    parser.add_argument(
        "--strict",
        action="store_true",
        help="fail when a pipeline output is missing here, so its file could not be compared",
    )
    args = parser.parse_args()

    problems: list[str] = []
    compared = 0
    uncompared: list[str] = []

    # Keep exports/validation_ledger.json guaranteed fresh against live seals & JSON audits.
    ledger_origin = ROOT / "exports" / "validation_ledger.json"
    fresh_ledger = _fresh_validation_ledger_bytes()
    if args.sync:
        ledger_origin.parent.mkdir(parents=True, exist_ok=True)
        ledger_origin.write_bytes(fresh_ledger)
    elif ledger_origin.is_file() and ledger_origin.read_bytes() != fresh_ledger:
        problems.append(
            "exports/validation_ledger.json is stale vs live seals/audits (run with --sync)"
        )

    for name, source in SOURCES.items():
        origin = ROOT / source
        if not origin.is_file():
            uncompared.append(name)  # a fresh clone has no pipeline outputs to compare with
            continue
        if args.sync:
            shutil.copyfile(origin, SPACE / name)
        compared += 1
        if not (SPACE / name).is_file() or (SPACE / name).read_bytes() != origin.read_bytes():
            problems.append(f"{name} differs from {source} (run with --sync to copy it in)")

    files = loaded_files()
    for name in files:
        path = SPACE / name
        if not path.is_file():
            problems.append(f"{name} is missing")
        elif path.suffix == ".json":
            try:
                json.loads(path.read_text(encoding="utf-8"))
            except ValueError as error:
                problems.append(f"{name} is not valid JSON: {error}")
            twin = path.with_name(path.name + ".gz")
            if twin.is_file() and gzip.decompress(twin.read_bytes()) != path.read_bytes():
                problems.append(f"{twin.name} does not match {name} (re-run the export)")

    if args.strict:
        problems += [
            f"{name} was not compared: its pipeline output is missing" for name in uncompared
        ]
    if problems:
        sys.exit("\n".join(f"exports/hf_space: {p}" for p in problems))
    missing = (
        f"; not compared, no pipeline output here: {', '.join(uncompared)}" if uncompared else ""
    )
    print(
        f"exports/hf_space: {len(files)} files present, {compared} match their pipeline output"
        + missing
    )


if __name__ == "__main__":
    main()
