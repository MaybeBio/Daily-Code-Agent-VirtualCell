#!/usr/bin/env python3
"""Build a SHA-256-verified Zenodo reproducibility snapshot (Roadmap 0.2).

Packages all curated evidence tables, sealed trial forecasts (including prospective
baselines), pre-registrations, mechanistic hypothesis records, CellGemma 4-stage
benchmark audits, and a SQLite corpus provenance fingerprint into a deterministic
directory and `.tar.gz` archive ready for Zenodo DOI minting.

Usage:
    python scripts/release/build_zenodo_snapshot.py
    python scripts/release/build_zenodo_snapshot.py --version 1.2.1 --tarball
    python scripts/release/build_zenodo_snapshot.py --include-db --tarball
"""

from __future__ import annotations

import argparse
import hashlib
import json
import shutil
import sqlite3
import subprocess
import tarfile
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

ROOT = Path(__file__).resolve().parent.parent.parent
DEFAULT_DB = ROOT / "data" / "vitiligo.db"

# Strictly excluded from Apache-2.0 / CC BY 4.0 Zenodo archives:
# - CC BY-NC 4.0 AlphaFold Kinome seals (published at vitiligo-initiative/vitiligo-alphafold-kinome-audit)
# - HAI-DEF EmbeddingGemma for Biomedicine seal (published at vitiligo-initiative/vitiligo-embeddinggemma-biomed-audit)
NON_COMMERCIAL_EXCLUDED_FORECAST_SEALS: frozenset[str] = frozenset(
    {
        "alphafold-kinome-vitiligo-preregistration.sha256",
        "kinome-chembl-repurposing-preregistration.sha256",
        "kinome-singlecell-spatial-preregistration.sha256",
        "kinome-structure-genetics-escape-preregistration.sha256",
        "embeddinggemma-biomed-vitiligo-preregistration.sha256",
    }
)


def _sha256_file(path: Path) -> str:
    h = hashlib.sha256()
    with path.open("rb") as fh:
        for chunk in iter(lambda: fh.read(1 << 20), b""):
            h.update(chunk)
    return h.hexdigest()


def _git_commit() -> str:
    try:
        return subprocess.run(
            ["git", "rev-parse", "HEAD"],
            cwd=ROOT,
            capture_output=True,
            text=True,
            check=True,
        ).stdout.strip()
    except (OSError, subprocess.CalledProcessError):
        return "unknown"


def _corpus_provenance(db_path: Path) -> dict[str, Any]:
    info: dict[str, Any] = {
        "db_path": str(db_path.relative_to(ROOT)) if db_path.is_relative_to(ROOT) else str(db_path),
        "db_present": db_path.is_file(),
    }
    if not db_path.is_file():
        return info
    info["db_size_bytes"] = db_path.stat().st_size
    con = sqlite3.connect(db_path)
    try:
        doc_by_src = dict(
            con.execute(
                "SELECT source, COUNT(*) FROM documents GROUP BY source ORDER BY source"
            ).fetchall()
        )
        info["documents_by_source"] = doc_by_src
        info["documents_total"] = sum(int(v) for v in doc_by_src.values())
        for table in ("trials", "genetic_associations", "graph_entities", "graph_edges"):
            try:
                cnt = con.execute(f"SELECT COUNT(*) FROM {table}").fetchone()
                info[f"{table}_count"] = int(cnt[0]) if cnt else 0
            except sqlite3.OperationalError:
                info[f"{table}_count"] = None
    finally:
        con.close()
    return info


def _copy_if_exists(src: Path, dst: Path) -> bool:
    if not src.exists():
        return False
    dst.parent.mkdir(parents=True, exist_ok=True)
    if src.is_dir():
        if dst.exists():
            shutil.rmtree(dst)
        shutil.copytree(src, dst)
    else:
        shutil.copy2(src, dst)
    return True


def build_snapshot(
    *,
    version: str = "1.7.0",
    out_dir: Path | None = None,
    db_path: Path = DEFAULT_DB,
    include_db: bool = False,
    make_tarball: bool = False,
) -> tuple[Path, Path | None]:
    target = out_dir or (ROOT / "exports" / f"zenodo-snapshot-v{version}")
    if target.exists():
        shutil.rmtree(target)
    target.mkdir(parents=True, exist_ok=True)

    # 1. Core project metadata & licensing
    for name in ("CITATION.cff", "LICENSE", "NOTICE", "README.md", "CHANGELOG.md"):
        _copy_if_exists(ROOT / name, target / name)

    # 2. Curated evidence & verified mechanistic hypotheses (curation/)
    _copy_if_exists(ROOT / "curation", target / "curation")

    # 3. Sealed forecasts, draws, pre-registration SHA-256 seals, and discovery ledger export
    #    (strictly excluding non-commercial CC BY-NC 4.0 AlphaFold Kinome seal files)
    _copy_if_exists(ROOT / "forecasts", target / "forecasts")
    for excluded_name in NON_COMMERCIAL_EXCLUDED_FORECAST_SEALS:
        excluded_path = target / "forecasts" / excluded_name
        if excluded_path.exists():
            excluded_path.unlink()

    # 4. Pre-registrations, CellGemma audit results, synthesis & preprint draft
    docs_out = target / "docs"
    docs_out.mkdir(parents=True, exist_ok=True)
    for pattern in (
        "*preregistration*.md",
        "model-v*-result.md",
        "cellgemma-*.md",
        "vitiligo-cure-pathway-synthesis.md",
        "methods-preprint-draft.md",
        "forecasting-preprint-draft.md",
        "roadmap.md",
        "findings.md",
        "jak-scenario-model.md",
        "hybrid-retrieval-benchmark.json",
        "pipeline-runtime-benchmark.json",
        "cross-seal-evidence-synthesis.json",
        "cross-seal-evidence-synthesis.md",
        "target-convergence-matrix.json",
        "target-convergence-matrix.md",
        "cellgemma-noise-ceiling-audit.json",
        "cellgemma-noise-ceiling-audit.md",
        "cellgemma-hardened-stats.json",
        "gnn-temporal-backtest.md",
        "gnn-temporal-backtest.json",
        "community-field-report-v1.6.0.md",
    ):
        for p in sorted((ROOT / "docs").glob(pattern)):
            _copy_if_exists(p, docs_out / p.name)
    _copy_if_exists(ROOT / "docs" / "figures" / "forecasting", docs_out / "figures" / "forecasting")
    _copy_if_exists(ROOT / "docs" / "figures" / "methods", docs_out / "figures" / "methods")
    _copy_if_exists(ROOT / "docs" / "figures" / "cellgemma", docs_out / "figures" / "cellgemma")
    _copy_if_exists(ROOT / "docs" / "benchmark", docs_out / "benchmark")
    _copy_if_exists(ROOT / "docs" / "relations", docs_out / "relations")
    for rel in (
        "durability/README.md",
        "durability/maintenance-trial-concept.md",
        "durability/data-request-draft.md",
        "durability/val-niche-sow-and-bom.md",
        "durability/trm-signature-preregistration.md",
        "durability/trm-cross-cohort-preregistration.md",
        "durability/trm-cross-cohort-result.md",
        "durability/trm-singlecell-deconvolution-preregistration.md",
        "durability/trm-singlecell-deconvolution-result.md",
        "durability/spatial-visium-preregistration.md",
        "durability/spatial-visium-result.md",
        "durability/human-perturbation-preregistration.md",
        "durability/human-perturbation-result.md",
        "durability/multi-context-human-preregistration.md",
        "durability/multi-context-human-result.md",
        "durability/lineage-blister-trm-specificity-preregistration.md",
        "durability/lineage-blister-trm-specificity-result.md",
        "durability/human-trm-fluoxetine-microbiome-preregistration.md",
        "durability/human-trm-fluoxetine-microbiome-result.md",
        "durability/pmel-sctrm-tolerance-uvb-canine-preregistration.md",
        "durability/pmel-sctrm-tolerance-uvb-canine-result.md",
        "durability/biopsy-compartment-deconv-preregistration.md",
        "durability/biopsy-compartment-deconv-result.md",
        "durability/spatial-lr-niche-preregistration.md",
        "durability/spatial-lr-niche-result.md",
        "durability/human-genetics-druggability-preregistration.md",
        "durability/human-genetics-druggability-result.md",
        "durability/topical-potency-selectivity-preregistration.md",
        "durability/topical-potency-selectivity-result.md",
        "durability/topical-coformulation-exposure-safety-preregistration.md",
        "durability/topical-coformulation-exposure-safety-result.md",
        "durability/val-niche-wetlab-protocol.md",
        "durability/data/trm-signature-reference.json",
        "durability/data/trm-cross-cohort-validation.json",
        "durability/data/trm-singlecell-deconvolution.json",
        "durability/data/spatial-visium-validation.json",
        "durability/data/human-perturbation-validation.json",
        "durability/data/multi-context-human-validation.json",
        "durability/data/lineage-blister-trm-specificity-validation.json",
        "durability/data/human-trm-fluoxetine-microbiome-validation.json",
        "durability/data/pmel-sctrm-tolerance-uvb-canine-validation.json",
        "durability/data/biopsy-compartment-deconv-validation.json",
        "durability/data/spatial-lr-niche-validation.json",
        "durability/data/human-genetics-druggability-validation.json",
        "durability/data/topical-potency-selectivity-validation.json",
        "durability/data/topical-coformulation-exposure-safety.json",
        "durability/data/val-niche-wetlab-power.json",
        "durability/data/val-niche-sow-and-plates.json",
        "repigmentation/README.md",
        "repigmentation/follicular-reservoir-preregistration.md",
        "repigmentation/follicular-reservoir-result.md",
        "repigmentation/melanocyte-staging-phenol-preregistration.md",
        "repigmentation/melanocyte-staging-phenol-result.md",
        "repigmentation/mitf-niche-uvb-vitiligo-preregistration.md",
        "repigmentation/mitf-niche-uvb-vitiligo-result.md",
        "repigmentation/trophic-receptor-rescue-preregistration.md",
        "repigmentation/trophic-receptor-rescue-result.md",
        "repigmentation/data/follicular-reservoir-validation.json",
        "repigmentation/data/melanocyte-staging-phenol-validation.json",
        "repigmentation/data/mitf-niche-uvb-vitiligo-validation.json",
        "repigmentation/data/trophic-receptor-rescue-validation.json",
        "spread/README.md",
        "spread/arrest-definition-draft.md",
        "spread/blood-biomarker-preregistration.md",
        "spread/blood-biomarker-result.md",
        "spread/data/activity-endpoints.json",
        "spread/data/blood-biomarker-validation.json",
        "safety-access/README.md",
        "safety-access/trial-access-geography-audit.md",
        "safety-access/data/trial-safety-audit.json",
        "safety-access/data/trial-access-geography-audit.json",
        "safety-access/figures/fig_trial_access_geography.svg",
        "mechanisms/README.md",
    ):
        _copy_if_exists(ROOT / "docs" / rel, docs_out / rel)

    # 5. CellGemma benchmark & robustness audit JSON/MD exports
    cg_out = target / "cellgemma_audits"
    for fname in (
        "cellgemma_gate1_benchmark.json",
        "cellgemma-gate1-report.md",
        "cellgemma_immune_benchmark.json",
        "cellgemma-immune-report.md",
        "cellgemma_cure_pathway_screen.json",
        "cellgemma-cure-pathway-report.md",
        "cellgemma_robustness_validation.json",
        "cellgemma-robustness-report.md",
        "cellgemma_multidecoder_benchmark.json",
        "cellgemma-multidecoder-report.md",
        "cellgemma_immunome_atlas.json",
        "cellgemma-immunome-atlas-report.md",
    ):
        _copy_if_exists(ROOT / "exports" / fname, cg_out / fname)

    # 6. Optional full SQLite database (for Zenodo full-data deposit; ~890 MB)
    if include_db and db_path.is_file():
        _copy_if_exists(db_path, target / "data" / db_path.name)

    # 7. Provenance metadata
    provenance = {
        "snapshot_version": version,
        "generated_at": datetime.now(UTC).isoformat(),
        "git_commit": _git_commit(),
        "repository": "https://github.com/recepsirin/vitiligo-initiative",
        "hf_space": "https://huggingface.co/spaces/vitiligo-initiative/vitiligo-discovery-suite",
        "hf_cellgemma_benchmark": "https://huggingface.co/datasets/vitiligo-initiative/vitiligo-cellgemma-benchmark",
        "hf_knowledge_graph": "https://huggingface.co/datasets/vitiligo-initiative/vitiligo-knowledge-graph",
        "includes_sqlite_db": bool(include_db and db_path.is_file()),
        "corpus": _corpus_provenance(db_path),
    }
    (target / "corpus_provenance.json").write_text(
        json.dumps(provenance, indent=2, sort_keys=True) + "\n",
        encoding="utf-8",
    )

    # 8. Snapshot README
    (target / "SNAPSHOT_README.md").write_text(
        f"""# Vitiligo Initiative — Reproducibility Snapshot (v{version})

- **Generated:** `{provenance["generated_at"]}`
- **Git commit:** `{provenance["git_commit"]}`
- **Repository:** {provenance["repository"]}
- **License:** Apache-2.0 (see `LICENSE` and `NOTICE`)
- **License Segregation:** Non-Apache-2.0 companion audits are deliberately excluded from this Apache-2.0 archive and published separately: AlphaFold Kinome x ChEMBL 37 (`docs/kinome/`, Seals #24-#27, `CC BY-NC 4.0 / CC BY-SA 3.0`) at https://huggingface.co/datasets/vitiligo-initiative/vitiligo-alphafold-kinome-audit , and EmbeddingGemma for Biomedicine (`docs/embeddinggemma/`, Seal #28, `HAI-DEF Terms of Use`) at https://huggingface.co/datasets/vitiligo-initiative/vitiligo-embeddinggemma-biomed-audit .

## Verification Commands

```bash
# 1. Verify every file checksum in this snapshot
shasum -a 256 -c MANIFEST.sha256

# 2. Verify all cryptographic pre-registration seals
python scripts/model/verify_preregistrations.py

# 3. Verify all sealed trial forecasts & prospective baselines against ClinicalTrials.gov
vitiligo discover check-forecasts forecasts

# 4. Verify all curated mechanistic hypotheses against the corpus
vitiligo mechanism verify
```
""",
        encoding="utf-8",
    )

    # 9. Fail-closed license hygiene check + deterministic MANIFEST.sha256 across all snapshot files
    manifest_lines: list[str] = []
    for fpath in sorted(p for p in target.rglob("*") if p.is_file()):
        rel = fpath.relative_to(target).as_posix()
        if "kinome" in rel.lower() or "embeddinggemma" in rel.lower():
            raise RuntimeError(
                f"License hygiene violation: non-Apache-2.0 artifact (Kinome CC BY-NC or "
                f"EmbeddingGemma HAI-DEF) leaked into Apache-2.0 Zenodo snapshot: {rel}"
            )
        manifest_lines.append(f"{_sha256_file(fpath)}  {rel}")
    (target / "MANIFEST.sha256").write_text("\n".join(manifest_lines) + "\n", encoding="utf-8")

    tar_path: Path | None = None
    if make_tarball:
        tar_path = target.parent / f"{target.name}.tar.gz"
        with tarfile.open(tar_path, "w:gz") as tf:
            tf.add(target, arcname=target.name)

    print(
        f"Zenodo snapshot v{version} built at {target} "
        f"({len(manifest_lines)} files checksummed)"
        + (f"; tarball: {tar_path}" if tar_path else "")
    )
    return target, tar_path


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--version", default="1.7.0", help="Release / snapshot semantic version.")
    parser.add_argument("--out-dir", default=None, help="Override output directory.")
    parser.add_argument(
        "--include-db",
        action="store_true",
        help="Include data/vitiligo.db in the snapshot (~890 MB; recommended for full Zenodo deposit).",
    )
    parser.add_argument(
        "--tarball",
        action="store_true",
        help="Also compress the snapshot directory to .tar.gz.",
    )
    args = parser.parse_args()
    build_snapshot(
        version=args.version,
        out_dir=Path(args.out_dir) if args.out_dir else None,
        include_db=args.include_db,
        make_tarball=args.tarball,
    )


if __name__ == "__main__":
    main()
