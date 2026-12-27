"""Regression guard proving the Apache-2.0 Zenodo snapshot excludes non-Apache Kinome & EmbeddingGemma files."""

from __future__ import annotations

import hashlib
import importlib.util
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]


def _load_zenodo_builder():
    script = ROOT / "scripts" / "release" / "build_zenodo_snapshot.py"
    spec = importlib.util.spec_from_file_location("build_zenodo_snapshot", script)
    assert spec is not None and spec.loader is not None
    mod = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(mod)
    return mod


def test_zenodo_snapshot_excludes_cc_by_nc_kinome_and_checksums_cleanly(tmp_path: Path) -> None:
    """Apache-2.0 Zenodo archive contains 0 kinome files, includes core artifacts, and verifies SHA-256."""
    mod = _load_zenodo_builder()
    snap_dir, tar_path = mod.build_snapshot(
        version="1.3.0",
        out_dir=tmp_path / "zenodo-v1.3.0",
        include_db=False,
        make_tarball=False,
    )
    assert tar_path is None
    assert (snap_dir / "MANIFEST.sha256").is_file()
    assert (snap_dir / "docs" / "target-convergence-matrix.json").is_file()
    assert (snap_dir / "docs" / "cellgemma-noise-ceiling-audit.json").is_file()
    assert (snap_dir / "curation" / "mechanisms.json").is_file()

    # Zero CC BY-NC 4.0 AlphaFold Kinome or HAI-DEF EmbeddingGemma files in Apache-2.0 archive
    all_rels = [p.relative_to(snap_dir).as_posix() for p in snap_dir.rglob("*") if p.is_file()]
    leaked = [r for r in all_rels if "kinome" in r.lower() or "embeddinggemma" in r.lower()]
    assert leaked == [], f"Non-Apache-2.0 files leaked into Apache-2.0 Zenodo snapshot: {leaked}"

    # Verify every checksum in MANIFEST.sha256 resolves and matches
    manifest_lines = (snap_dir / "MANIFEST.sha256").read_text(encoding="utf-8").splitlines()
    assert len(manifest_lines) >= 100
    for line in manifest_lines:
        digest, rel = line.split("  ", 1)
        fp = snap_dir / rel
        assert fp.is_file(), f"Missing manifest file {rel}"
        actual = hashlib.sha256(fp.read_bytes()).hexdigest()
        assert actual == digest, f"Checksum mismatch on {rel}"
