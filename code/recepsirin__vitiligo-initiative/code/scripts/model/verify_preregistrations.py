"""Check that each pre-registration still matches the hash sealed before its first fit.

Amendments are appended after sealing, so the check replaces the Amendments
section with the "None yet." it had when sealed and hashes the result.

    python scripts/model/verify_preregistrations.py
"""

from __future__ import annotations

import hashlib
import re
import sys
from pathlib import Path

SEALS = {
    "lab/simulator/PREREGISTRATION.md": "lab/simulator/results/preregistration.sha256",
    "docs/model-v0.3-preregistration.md": "forecasts/v0.3-preregistration.sha256",
    "docs/model-v0.4-preregistration.md": "forecasts/v0.4-preregistration.sha256",
    "docs/model-v0.5-preregistration.md": "forecasts/v0.5-preregistration.sha256",
    "docs/model-v0.6-preregistration.md": "forecasts/v0.6-preregistration.sha256",
    "docs/model-v0.7-preregistration.md": "forecasts/v0.7-preregistration.sha256",
    "docs/model-v0.8-preregistration.md": "forecasts/v0.8-preregistration.sha256",
    "docs/voi-preregistration.md": "forecasts/voi-preregistration.sha256",
    "docs/voi-ranking-preregistration.md": "forecasts/voi-ranking-preregistration.sha256",
    "docs/durability-forecast-preregistration.md": "forecasts/durability-forecast-preregistration.sha256",
    "docs/durability/trm-cross-cohort-preregistration.md": "forecasts/trm-cross-cohort-preregistration.sha256",
    "docs/durability/trm-singlecell-deconvolution-preregistration.md": "forecasts/trm-singlecell-deconvolution-preregistration.sha256",
    "docs/durability/spatial-visium-preregistration.md": "forecasts/spatial-visium-preregistration.sha256",
    "docs/durability/human-perturbation-preregistration.md": "forecasts/human-perturbation-preregistration.sha256",
    "docs/durability/multi-context-human-preregistration.md": "forecasts/multi-context-human-preregistration.sha256",
    "docs/durability/lineage-blister-trm-specificity-preregistration.md": "forecasts/lineage-blister-trm-specificity-preregistration.sha256",
    "docs/durability/human-trm-fluoxetine-microbiome-preregistration.md": "forecasts/human-trm-fluoxetine-microbiome-preregistration.sha256",
    "docs/durability/pmel-sctrm-tolerance-uvb-canine-preregistration.md": "forecasts/pmel-sctrm-tolerance-uvb-canine-preregistration.sha256",
    "docs/repigmentation/follicular-reservoir-preregistration.md": "forecasts/follicular-reservoir-preregistration.sha256",
    "docs/repigmentation/melanocyte-staging-phenol-preregistration.md": "forecasts/melanocyte-staging-phenol-preregistration.sha256",
    "docs/repigmentation/mitf-niche-uvb-vitiligo-preregistration.md": "forecasts/mitf-niche-uvb-vitiligo-preregistration.sha256",
    "docs/spread/blood-biomarker-preregistration.md": "forecasts/blood-biomarker-preregistration.sha256",
    "docs/baseline-prospective-preregistration.md": "forecasts/baseline-prospective-preregistration.sha256",
    "docs/kinome/alphafold-kinome-vitiligo-preregistration.md": "forecasts/alphafold-kinome-vitiligo-preregistration.sha256",
    "docs/kinome/kinome-chembl-repurposing-preregistration.md": "forecasts/kinome-chembl-repurposing-preregistration.sha256",
    "docs/kinome/kinome-singlecell-spatial-preregistration.md": "forecasts/kinome-singlecell-spatial-preregistration.sha256",
    "docs/kinome/kinome-structure-genetics-escape-preregistration.md": "forecasts/kinome-structure-genetics-escape-preregistration.sha256",
    "docs/embeddinggemma/embeddinggemma-biomed-vitiligo-preregistration.md": "forecasts/embeddinggemma-biomed-vitiligo-preregistration.sha256",
    "docs/durability/biopsy-compartment-deconv-preregistration.md": "forecasts/biopsy-compartment-deconv-preregistration.sha256",
    "docs/durability/spatial-lr-niche-preregistration.md": "forecasts/spatial-lr-niche-preregistration.sha256",
    "docs/durability/human-genetics-druggability-preregistration.md": "forecasts/human-genetics-druggability-preregistration.sha256",
    "docs/durability/topical-potency-selectivity-preregistration.md": "forecasts/topical-potency-selectivity-preregistration.sha256",
    "docs/repigmentation/trophic-receptor-rescue-preregistration.md": "forecasts/trophic-receptor-rescue-preregistration.sha256",
    "docs/durability/topical-coformulation-exposure-safety-preregistration.md": "forecasts/topical-coformulation-exposure-safety-preregistration.sha256",
}


def main() -> int:
    failed = 0
    for doc, seal in SEALS.items():
        text = Path(doc).read_text()
        sealed_hash, *_rest = Path(seal).read_text().split()
        original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
        ok = hashlib.sha256(original.encode()).hexdigest() == sealed_hash
        failed += not ok
        print(f"{'ok  ' if ok else 'FAIL'} {doc} ({Path(seal).read_text().strip().split()[-1]})")
    return 1 if failed else 0


if __name__ == "__main__":
    sys.exit(main())
