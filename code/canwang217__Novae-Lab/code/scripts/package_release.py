#!/usr/bin/env python3
"""Package validated source, small inputs and completed results for delivery."""
from __future__ import annotations
from pathlib import Path
import hashlib, json, shutil, zipfile

ROOT=Path(__file__).resolve().parents[1]
DEST=ROOT.parent/"deliverables"


def included(path: Path) -> bool:
    rel=path.relative_to(ROOT)
    if any(part in {".venv",".git","__pycache__",".pytest_cache"} or part.endswith(".egg-info") for part in rel.parts):
        return False
    if rel.parts[:2] == ("data","official"):
        return False
    if str(rel) in {"docs/paper_extracted.txt","ARTIFACT_MANIFEST.json"}:
        return False
    return path.is_file() and path.suffix not in {".pyc",".part"}


def main():
    verification=json.loads((ROOT/"reports/validation_summary.json").read_text())
    assert verification["mini_runs_completed"]==27
    assert verification["official_run_status"]=="completed"
    DEST.mkdir(exist_ok=True)
    files=sorted(p for p in ROOT.rglob("*") if included(p))
    manifest={"name":"Novae-Lab","version":"0.1.0","execution_date":"2026-12-01","files":[{"path":str(p.relative_to(ROOT)),"bytes":p.stat().st_size,"sha256":hashlib.sha256(p.read_bytes()).hexdigest()} for p in files],"excluded":"Large original official checkpoint and complete source slide; deterministic pinned downloader included. Execution environment, caches, and extracted source PDF omitted."}
    manifest_path=ROOT/"ARTIFACT_MANIFEST.json"
    manifest_path.write_text(json.dumps(manifest,indent=2))
    files.append(manifest_path)
    zpath=DEST/"Novae-Lab.zip"
    with zipfile.ZipFile(zpath,"w",compression=zipfile.ZIP_DEFLATED,compresslevel=6) as z:
        for path in files:z.write(path,Path("Novae-Lab")/path.relative_to(ROOT))
    with zipfile.ZipFile(zpath) as z:
        assert z.testzip() is None
        assert "Novae-Lab/README.md" in z.namelist()
        assert not any("/.venv/" in n or "/data/official/" in n for n in z.namelist())
    exports={
        "reports/Novae-Lab_Meeting_Report.pdf":"Novae-Lab_Meeting_Report.pdf",
        "reports/MEETING_NOTES_zh.md":"Novae-Lab_Meeting_Notes.md",
        "results/official/official_panel_sensitivity.png":"Novae-Lab_Panel_Sensitivity.png",
        "results/official/official_hierarchy_maps.png":"Novae-Lab_Official_Domains.png",
        "results/mini/formal/figures/mini_readouts.png":"Novae-Lab_Mini_Results.png",
        "results/figures/controls_continuity_vs_truth.png":"Novae-Lab_Continuity_vs_Truth.png",
    }
    for src,name in exports.items():shutil.copyfile(ROOT/src,DEST/name)
    deliverables=[zpath]+[DEST/name for name in exports.values()]
    checksums="".join(f"{hashlib.sha256(p.read_bytes()).hexdigest()}  {p.name}\n" for p in deliverables)
    (DEST/"SHA256SUMS.txt").write_text(checksums)
    print(json.dumps({"bundle_members":len(files),"deliverables":[{"name":p.name,"bytes":p.stat().st_size} for p in deliverables]},indent=2))


if __name__=="__main__":main()
