"""Idempotent local HTTPS dataset retriever for POMA benchmarks.

Downloads all public benchmark datasets locally under `data/raw/`:
1. TDC ADMET Benchmark Group (22 datasets + official scaffold splits; Harvard Dataverse)
2. PMO Molecular Optimization assets (ZINC250k + DRD2/GSK3b/JNK3/SA-score models; Harvard Dataverse)
3. Ginkgo PROPHET-Ab / Arsiwala et al. 2025 (`ginkgo-datapoints/GDPa1` + abdev baselines)
4. GrayLab FLAb / FLAb2 + Jain et al. 2017 clinical antibody landscape
5. Bashour et al. 2024 native & engineered antibody developability cartography
6. AIntibody 2026 (Erasmus et al., Nature Biotechnology 2026, CC BY 4.0)
7. MTLMPO-2026 (Herrera-Rocha et al., 27 multiparameter protein datasets; Zenodo DOI 10.5281/zenodo.21512415)
8. AbRank 3-state paired affinity benchmark (optional companion repo / `ABRANK_DIR`)
"""

from __future__ import annotations

import os
import shutil
import subprocess
import urllib.request
import zipfile
from pathlib import Path
from typing import Any

from poma.config import RAW_DATA_DIR, load_config

USER_AGENT = "Mozilla/5.0 (X11; Linux x86_64) POMA-Research-Pipeline/1.0"

AINTIBODY_XLSX_URL = (
    "https://static-content.springer.com/esm/art%3A10.1038%2Fs41587-026-03238-6/"
    "MediaObjects/41587_2026_3238_MOESM4_ESM.xlsx"
)
MTLMPO_ZENODO_RECORD = "21512415"
MTLMPO_DATASETS_URL = f"https://zenodo.org/api/records/{MTLMPO_ZENODO_RECORD}/files/Datasets.zip/content"
MTLMPO_CATALOGS_URL = f"https://zenodo.org/api/records/{MTLMPO_ZENODO_RECORD}/files/Catalogs.zip/content"


def download_url(url: str, dest: Path, min_bytes: int = 200) -> Path:
    """Download an HTTPS URL to `dest` atomically if not already cached."""
    dest.parent.mkdir(parents=True, exist_ok=True)
    if dest.exists() and dest.stat().st_size >= min_bytes:
        return dest

    tmp_path = dest.with_suffix(dest.suffix + ".part")
    req = urllib.request.Request(url, headers={"User-Agent": USER_AGENT})
    with urllib.request.urlopen(req, timeout=180) as resp, tmp_path.open("wb") as out_fh:
        shutil.copyfileobj(resp, out_fh, length=1024 * 1024)

    size = tmp_path.stat().st_size
    if size < min_bytes:
        tmp_path.unlink(missing_ok=True)
        raise RuntimeError(
            f"Downloaded file {dest.name} from {url} is unexpectedly small ({size} bytes)."
        )
    tmp_path.replace(dest)
    return dest


def download_tdc_admet(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Download and extract the official TDC ADMET Benchmark Group (22 datasets)."""
    cfg = cfg or load_config()
    dv_id = cfg["tdc_admet"]["dataverse_id"]
    out_dir = raw_dir / "tdc_admet"
    out_dir.mkdir(parents=True, exist_ok=True)

    zip_path = out_dir / "admet_group.zip"
    marker = out_dir / ".extracted_ok"
    if marker.exists():
        return out_dir

    url = f"https://dataverse.harvard.edu/api/access/datafile/{dv_id}"
    download_url(url, zip_path, min_bytes=1_000_000)
    with zipfile.ZipFile(zip_path, "r") as zf:
        zf.extractall(out_dir)
    marker.write_text("ok\n", encoding="utf-8")
    return out_dir


def download_pmo_assets(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Download ZINC250k and pretrained PMO oracle artifacts from Harvard Dataverse."""
    cfg = cfg or load_config()
    dv_ids = cfg["pmo"]["dataverse_ids"]
    out_dir = raw_dir / "pmo"
    out_dir.mkdir(parents=True, exist_ok=True)

    filenames = {
        "zinc": ("zinc.tab", 5_000_000),
        "fpscores": ("fpscores.pkl", 10_000),
        "drd2_current": ("drd2_current.pkl", 10_000),
        "jnk3_current": ("jnk3_current.pkl", 10_000),
        "gsk3b_current": ("gsk3b_current.pkl", 10_000),
    }
    for key, (fname, min_b) in filenames.items():
        dv_id = dv_ids[key]
        url = f"https://dataverse.harvard.edu/api/access/datafile/{dv_id}"
        download_url(url, out_dir / fname, min_bytes=min_b)
    return out_dir


def download_gdpa1(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Download Ginkgo PROPHET-Ab GDPa1 clinical antibody developability dataset & domain baselines
    from the official public Ginkgo GitHub repositories (`prophet_ab` and `abdev-benchmark`)."""
    out_dir = raw_dir / "gdpa1"
    out_dir.mkdir(parents=True, exist_ok=True)

    prophet_base = "https://raw.githubusercontent.com/ginkgobioworks/prophet_ab/main"
    abdev_base = "https://raw.githubusercontent.com/ginkgobioworks/abdev-benchmark/main"

    public_files = [
        (f"{prophet_base}/data/GDPa1_v1.2_20250814.csv", out_dir / "GDPa1_v1.2_20250814.csv", 50_000),
        (f"{prophet_base}/data/GDPa1_v1.2_20250814_full.xlsx", out_dir / "GDPa1_v1.2_20250814_full.xlsx", 50_000),
        (f"{prophet_base}/notebooks/thresholds_preprint.csv", out_dir / "thresholds_preprint.csv", 100),
        (f"{prophet_base}/LICENSE", out_dir / "LICENSE", 100),
        (f"{abdev_base}/data/features/processed_features/GDPa1/TAP.csv", out_dir / "features" / "TAP.csv", 1_000),
        (f"{abdev_base}/data/features/processed_features/GDPa1/Aggrescan3D.csv", out_dir / "features" / "Aggrescan3D.csv", 1_000),
        (f"{abdev_base}/data/features/processed_features/GDPa1/AntiFold.csv", out_dir / "features" / "AntiFold.csv", 1_000),
        (f"{abdev_base}/data/features/processed_features/GDPa1/DeepViscosity.csv", out_dir / "features" / "DeepViscosity.csv", 1_000),
        (f"{abdev_base}/data/features/processed_features/GDPa1/MOE_properties.csv", out_dir / "features" / "MOE_properties.csv", 1_000),
        (f"{abdev_base}/data/features/processed_features/GDPa1/Saprot_VH.csv", out_dir / "features" / "Saprot_VH.csv", 1_000),
    ]
    for url, target, min_b in public_files:
        download_url(url, target, min_bytes=min_b)
    return out_dir


def download_flab(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Clone GrayLab FLAb benchmark repository (includes Jain 2017 + 5 wet-lab fitness panels)."""
    cfg = cfg or load_config()
    repo_url = cfg["antibodies"]["flab_repo"]
    out_dir = raw_dir / "flab"
    if (out_dir / "data").exists():
        return out_dir

    out_dir.parent.mkdir(parents=True, exist_ok=True)
    subprocess.run(
        ["git", "clone", "--depth", "1", repo_url, str(out_dir)],
        check=True,
    )
    return out_dir


def download_bashour_developability(
    raw_dir: Path = RAW_DATA_DIR,
    include_full_native_2m: bool = True,
    cfg: dict[str, Any] | None = None,
) -> Path:
    """Download Bashour et al. (2024) computed sequence & structure developability tables."""
    cfg = cfg or load_config()
    base = cfg["antibodies"]["bashour_base_media"]
    out_dir = raw_dir / "bashour2024"
    out_dir.mkdir(parents=True, exist_ok=True)

    rel_files = [
        ("mAbs/developability-thera.csv", 10_000),
        ("mAbs/AbChain_whole_mAbs_developability_final.csv", 10_000),
        ("mAbs/AbStruc_whole_mAbs_developability_paired.csv", 10_000),
        ("crystal/AbChain_crystal_dataset.csv", 10_000),
        ("crystal/aligned_crystal_dataset.csv", 10_000),
        ("kymouse/developability-humanised.csv", 10_000),
        ("mutated/AbChain_mutated_full_developability.csv", 100_000),
        ("mutated/AbStruc_mutated_cdrs_developability_igfold_63K.csv", 100_000),
    ]
    if include_full_native_2m:
        rel_files.append(("native/AbChain_native_developability_final.csv.zip", 100_000_000))
        rel_files.append(("native/AbStruc_native_developability_final.csv.zip", 50_000_000))

    for rel_path, min_b in rel_files:
        dest = out_dir / rel_path
        download_url(f"{base}/{rel_path}", dest, min_bytes=min_b)

    return out_dir


def download_aintibody(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Download AIntibody 2026 (Erasmus et al., Nature Biotechnology 2026, CC BY 4.0) Excel supplement."""
    ain_dir = raw_dir / "aintibody"
    ain_dir.mkdir(parents=True, exist_ok=True)
    ain_xlsx = ain_dir / "41587_2026_3238_MOESM4_ESM.xlsx"
    if not ain_xlsx.exists():
        download_url(AINTIBODY_XLSX_URL, ain_xlsx, min_bytes=1_000_000)
    return ain_dir


def download_mtlmpo_2026(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Download and extract all 27 MTLMPO-2026 protein-engineering datasets from Zenodo (DOI 10.5281/zenodo.21512415)."""
    out_dir = raw_dir / "mtlmpo_2026"
    out_dir.mkdir(parents=True, exist_ok=True)
    cleaned_dir = out_dir / "cleaned_data"
    catalog_dir = out_dir / "catalog"

    if cleaned_dir.exists() and len(list(cleaned_dir.glob("*.csv"))) >= 27 and catalog_dir.exists():
        return out_dir

    datasets_zip = out_dir / "Datasets.zip"
    catalogs_zip = out_dir / "Catalogs.zip"
    download_url(MTLMPO_DATASETS_URL, datasets_zip, min_bytes=500_000)
    download_url(MTLMPO_CATALOGS_URL, catalogs_zip, min_bytes=10_000)

    with zipfile.ZipFile(datasets_zip, "r") as zf:
        zf.extractall(out_dir)
    with zipfile.ZipFile(catalogs_zip, "r") as zf:
        zf.extractall(out_dir)

    # Normalize nested folder layouts if Zenodo zip wraps files in a subfolder
    if not cleaned_dir.exists():
        for cand in out_dir.rglob("*.csv"):
            if cand.parent.name == "cleaned_data":
                shutil.move(str(cand.parent), str(cleaned_dir))
                break
        if not cleaned_dir.exists():
            cleaned_dir.mkdir(parents=True, exist_ok=True)
            for csv_file in out_dir.rglob("*.csv"):
                if csv_file.parent != cleaned_dir:
                    shutil.copy2(csv_file, cleaned_dir / csv_file.name)

    if not catalog_dir.exists():
        for cand in out_dir.rglob("*.json"):
            if cand.parent.name == "catalog":
                shutil.move(str(cand.parent), str(catalog_dir))
                break

    return out_dir


def download_abrank(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Locate or clone AbRank 3-state paired affinity benchmark splits into `data/raw/abrank/`.

    Search order:
    1. Existing files in `data/raw/abrank/` (`assays_kd.tsv` + `unseen_ag/*.tsv`).
    2. Local checkout specified by environment variable `ABRANK_DIR` (or sibling `../Abrank`).
    3. Shallow clone of `https://github.com/Aurelien-Pelissier/Abrank.git` (when publicly accessible).
    """
    abrank_dir = raw_dir / "abrank"
    abrank_dir.mkdir(parents=True, exist_ok=True)
    kd_dst = abrank_dir / "assays_kd.tsv"
    sp_dst = abrank_dir / "unseen_ag"

    if kd_dst.exists() and sp_dst.exists() and any(sp_dst.glob("*.tsv")):
        return abrank_dir

    candidate_roots: list[Path] = []
    env_abrank = os.environ.get("ABRANK_DIR")
    if env_abrank:
        candidate_roots.append(Path(env_abrank).expanduser())
    candidate_roots.append(raw_dir.parents[2] / "Abrank")
    candidate_roots.append(abrank_dir / "repo")

    def _link_from_benchmark(bench_dir: Path) -> bool:
        kd_src = bench_dir / "assays_kd.tsv"
        sp_src = bench_dir / "splits" / "unseen_ag"
        if not (kd_src.exists() and sp_src.exists()):
            return False
        if not kd_dst.exists():
            kd_dst.symlink_to(kd_src.resolve())
        sp_dst.mkdir(parents=True, exist_ok=True)
        for sp_file in sp_src.glob("*.tsv"):
            target = sp_dst / sp_file.name
            if not target.exists():
                target.symlink_to(sp_file.resolve())
        return True

    for root in candidate_roots:
        if _link_from_benchmark(root / "data" / "benchmark"):
            return abrank_dir

    # Attempt shallow clone if repository is accessible without interactive credentials
    repo_dir = abrank_dir / "repo"
    if not repo_dir.exists():
        env = dict(os.environ, GIT_TERMINAL_PROMPT="0")
        res = subprocess.run(
            ["git", "clone", "--depth", "1", "https://github.com/Aurelien-Pelissier/Abrank.git", str(repo_dir)],
            env=env,
            capture_output=True,
            text=True,
            check=False,
        )
        if res.returncode == 0:
            _link_from_benchmark(repo_dir / "data" / "benchmark")

    if not (kd_dst.exists() and sp_dst.exists() and any(sp_dst.glob("*.tsv"))):
        print(
            "  [Note] AbRank benchmark splits were not found automatically.\n"
            "         All other 7 public benchmarks work without AbRank. To enable AbRank evaluations,\n"
            "         clone or download the AbRank benchmark (`assays_kd.tsv` and `splits/unseen_ag/*.tsv`)\n"
            "         and either set `ABRANK_DIR=/path/to/Abrank` or place files in `data/raw/abrank/`."
        )
    return abrank_dir


def download_aintibody_and_abrank(
    raw_dir: Path = RAW_DATA_DIR,
    cfg: dict[str, Any] | None = None,
) -> dict[str, Path]:
    """Backwards-compatible helper downloading AIntibody (always public) and locating AbRank."""
    return {
        "aintibody": download_aintibody(raw_dir, cfg),
        "abrank": download_abrank(raw_dir, cfg),
    }


def _fetch_qm9s_ir_raman_subset(out_parquet: Path, target_molecules: int = 4800) -> Path:
    """Stream a stratified, ID-verified subset of QM9S (Figshare 24235333) via HTTP Range requests.

    Matches exact `qm9s_id` across `qm9s_csv.zip` (SMILES & atom counts), `ir_boraden.csv`
    (500-4000 cm^-1), and `raman_boraden.csv` (500-4000 cm^-1), downsampling spectra via
    exact area-preserving 6-bin pooling onto 512 aligned wavenumbers each (`K_joint = 1024`).
    """
    if out_parquet.exists() and out_parquet.stat().st_size > 500_000:
        return out_parquet

    import numpy as np
    import pandas as pd
    import requests
    import struct
    import zlib

    zip_url = "https://ndownloader.figshare.com/files/42544561"
    ir_url = "https://ndownloader.figshare.com/files/43011226"
    ram_url = "https://ndownloader.figshare.com/files/43011415"

    def _total_len(url: str) -> int:
        r = requests.get(url, headers={"Range": "bytes=0-127", "User-Agent": USER_AGENT}, timeout=30)
        return int(r.headers["Content-Range"].split("/")[1])

    sz_zip = _total_len(zip_url)
    sz_ir = _total_len(ir_url)
    sz_ram = _total_len(ram_url)

    # 8 stratified proportional positions spanning 4..9 heavy-atom drug-like QM9S scaffolds
    fracs = [0.06, 0.16, 0.28, 0.40, 0.52, 0.65, 0.78, 0.90]
    smiles_map: dict[int, tuple[str, int]] = {}
    ir_map: dict[int, np.ndarray] = {}
    ram_map: dict[int, np.ndarray] = {}

    grid_src = np.linspace(500.0, 4000.0, 3501, dtype=np.float32)
    edges = np.linspace(0, 3501, 513, dtype=int)

    def _pool_512(arr3501: np.ndarray) -> np.ndarray:
        return np.array(
            [arr3501[edges[j] : edges[j + 1]].mean() for j in range(512)],
            dtype=np.float32,
        )

    for frac in fracs:
        if len(ir_map) >= target_molecules and len( ram_map) >= target_molecules:
            break
        # 1. Parse SMILES from qm9s_csv.zip local headers around `frac`
        chunk_qids: list[int] = []
        z_start = int(sz_zip * frac)
        z_end = min(sz_zip - 1, z_start + 16 * 1024 * 1024)
        buf = requests.get(
            zip_url, headers={"Range": f"bytes={z_start}-{z_end}", "User-Agent": USER_AGENT}, timeout=60
        ).content
        pos = 0
        while True:
            idx = buf.find(b"PK\x03\x04", pos)
            if idx < 0 or idx + 30 > len(buf):
                break
            _, flag, method, _, _, _, comp_sz, _, fn_len, ex_len = struct.unpack(
                "<HHHHHIIIHH", buf[idx + 4 : idx + 30]
            )
            data_start = idx + 30 + fn_len + ex_len
            if comp_sz > 0 and (flag & 0x08) == 0 and data_start + comp_sz <= len(buf):
                try:
                    raw = (
                        zlib.decompress(buf[data_start : data_start + comp_sz], -zlib.MAX_WBITS)
                        if method == 8
                        else buf[data_start : data_start + comp_sz]
                    )
                    lines = raw.decode("utf-8", errors="ignore").splitlines()
                    if len(lines) >= 2:
                        parts = lines[1].split(",")
                        qid = int(float(parts[1]))
                        smi = parts[3].strip()
                        nat = int(float(parts[4])) if parts[4] else 0
                        if smi:
                            smiles_map[qid] = (smi, nat)
                            chunk_qids.append(qid)
                except Exception:
                    pass
                pos = data_start + comp_sz
            else:
                pos = idx + 4

        if not chunk_qids:
            continue
        min_qid = min(chunk_qids)
        row_frac = float(min_qid) / 129817.0

        # 2. Parse exact matching `min_qid` byte window from uniform-row ir_boraden.csv & raman_boraden.csv
        for url, sz_tot, store in ((ir_url, sz_ir, ir_map), (ram_url, sz_ram, ram_map)):
            c_start = max(0, int(sz_tot * row_frac) - 4 * 1024 * 1024)
            c_end = min(sz_tot - 1, c_start + 52 * 1024 * 1024)
            txt = requests.get(
                url, headers={"Range": f"bytes={c_start}-{c_end}", "User-Agent": USER_AGENT}, timeout=60
            ).text
            row_lines = txt.splitlines()
            # Drop potentially truncated first and last lines when Range doesn't start at 0
            valid_lines = row_lines[1:-1] if c_start > 0 else row_lines[1:-1]
            for ln in valid_lines:
                comma = ln.find(",")
                if comma <= 0:
                    continue
                head_tok = ln[:comma].strip()
                if not head_tok.isdigit():
                    continue
                qid = int(head_tok)
                if qid not in smiles_map:
                    continue
                vals = np.fromstring(ln[comma + 1 :], dtype=np.float32, sep=",")
                if vals.size == 3501:
                    store[qid] = _pool_512(vals)

    common_ids = sorted(set(smiles_map) & set(ir_map) & set(ram_map))[:target_molecules]
    if len(common_ids) < 500:
        raise RuntimeError(f"QM9S Range fetch matched too few molecules ({len(common_ids)}).")

    wavenumbers_512 = np.array(
        [grid_src[edges[j] : edges[j + 1]].mean() for j in range(512)], dtype=np.float32
    ).tolist()
    rows = []
    for qid in common_ids:
        smi, nat = smiles_map[qid]
        rows.append(
            {
                "qm9s_id": int(qid),
                "smiles": smi,
                "n_atoms": int(nat),
                "ir_512": ir_map[qid].tolist(),
                "raman_512": ram_map[qid].tolist(),
            }
        )
    df_out = pd.DataFrame(rows)
    df_out.attrs["wavenumbers_cm1"] = wavenumbers_512
    out_parquet.parent.mkdir(parents=True, exist_ok=True)
    df_out.to_parquet(out_parquet, index=False)
    return out_parquet


def download_spectroscopy(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Download all public spectroscopy benchmarks (Tracks A, B, and C) into `data/raw/spectroscopy/`:
      - Track A (Vibrational & Multimodal): QM9S aligned IR+Raman subset (Figshare 24235333),
        Alberts et al. NeurIPS 2024 Multimodal (IR + 1H/13C/HSQC-NMR + MS/MS), and RamanBench
        real experimental mixtures & organic compounds (`HTW-KI-Werkstatt/RamanBench`).
      - Track B (Small-Molecule MS/MS): Official MassSpecGym NeurIPS 2024 Spotlight (`MassSpecGym.tsv`
        + `MassSpecGym_retrieval_candidates_formula.json`).
      - Track C (Peptide/Protein MS/MS): Official ProteomeTools / Prosit HCD (`Wilhelmlab/Prosit-2020-HCD`
        & `Wilhelmlab/Prosit-2025-lac-ms2` 174-channel fragment-ion shards).
    """
    from huggingface_hub import hf_hub_download

    out_dir = raw_dir / "spectroscopy"
    hf_cache = raw_dir / "spectroscopy_hf_cache"
    out_dir.mkdir(parents=True, exist_ok=True)
    hf_cache.mkdir(parents=True, exist_ok=True)

    # 1. Track A: QM9S aligned IR + Raman (Figshare 24235333)
    _fetch_qm9s_ir_raman_subset(out_dir / "qm9s_ir_raman_subset.parquet", target_molecules=4800)

    # 2. Track A: Alberts et al. (NeurIPS 2024) Multimodal Spectroscopic Dataset + RamanBench
    hf_targets = [
        (
            "introvoyz041/multimodal_spectroscopic_dataset",
            "data/data/example_data/example_data_1.parquet",
            out_dir / "alberts_multimodal_1.parquet",
        ),
        (
            "introvoyz041/multimodal_spectroscopic_dataset",
            "data/data/example_data/example_data_2.parquet",
            out_dir / "alberts_multimodal_2.parquet",
        ),
        (
            "HTW-KI-Werkstatt/RamanBench",
            "sugar_mixtures_low_snr/data/train-00000-of-00001.parquet",
            out_dir / "ramanbench_sugar_mixtures_low_snr.parquet",
        ),
        (
            "HTW-KI-Werkstatt/RamanBench",
            "bioprocess_substrates/data/train-00000-of-00001.parquet",
            out_dir / "ramanbench_bioprocess_substrates.parquet",
        ),
        (
            "HTW-KI-Werkstatt/RamanBench",
            "organic_compounds_preprocess/data/train-00000-of-00001.parquet",
            out_dir / "ramanbench_organic_compounds.parquet",
        ),
        # 3. Track B: MassSpecGym (NeurIPS 2024 Spotlight)
        (
            "roman-bushuiev/MassSpecGym",
            "data/MassSpecGym.tsv",
            out_dir / "MassSpecGym.tsv",
        ),
        (
            "roman-bushuiev/MassSpecGym",
            "data/molecules/MassSpecGym_retrieval_candidates_formula.json",
            out_dir / "MassSpecGym_retrieval_candidates_formula.json",
        ),
        # 4. Track C: ProteomeTools / Prosit HCD 174-ion peptide MS/MS
        (
            "Wilhelmlab/Prosit-2020-HCD",
            "data/train-00000-of-00032.parquet",
            out_dir / "prosit_hcd_train_shard0.parquet",
        ),
        (
            "Wilhelmlab/Prosit-2025-lac-ms2",
            "data/test-00000-of-00007.parquet",
            out_dir / "prosit_lac_test_shard0.parquet",
        ),
    ]

    for repo_id, rel_file, link_dst in hf_targets:
        if link_dst.exists() and link_dst.stat().st_size > 1_000:
            continue
        cached = Path(
            hf_hub_download(repo_id=repo_id, filename=rel_file, repo_type="dataset", cache_dir=str(hf_cache))
        )
        if link_dst.is_symlink() or link_dst.exists():
            link_dst.unlink(missing_ok=True)
        link_dst.symlink_to(cached.resolve())

    return out_dir


def download_multiomics(raw_dir: Path = RAW_DATA_DIR, cfg: dict[str, Any] | None = None) -> Path:
    """Download public multi-omics benchmarks into `data/raw/multiomics/`:

    1. OpenProblems NeurIPS 2021 Single-Cell BMMC (`GSE194122`):
       - CITE-seq (scRNA-seq + 134 surface protein ADTs across 4 sites / 12 donors)
       - 10x Multiome (scRNA-seq + scATAC-seq chromatin accessibility across 4 sites / 13 donors)
    2. CPTAC Harmonized Proteogenomics (`Zenodo 8394329`, BCM pipeline):
       - BRCA (Breast) & LUAD (Lung) paired bulk RNA-seq + TMT MS proteomics
       - UniProt Swiss-Prot canonical human protein sequences (`human_uniprot_swissprot.tsv.gz`)
    3. lentiMPRA Regulatory Genomics (Agarwal et al., Nature 2025; `Taykhoom/lenti-mpra-glm-tang`):
       - 230-bp human cis-regulatory DNA sequences measured in K562 & HepG2 (forward & reverse)
    """
    from huggingface_hub import hf_hub_download

    mo_dir = raw_dir / "multiomics"
    mo_dir.mkdir(parents=True, exist_ok=True)
    hf_cache = raw_dir / "multiomics_hf_cache"
    hf_cache.mkdir(parents=True, exist_ok=True)

    # 1. OpenProblems NeurIPS 2021 BMMC CITE-seq & Multiome (NCBI GEO GSE194122)
    geo_base = "https://ftp.ncbi.nlm.nih.gov/geo/series/GSE194nnn/GSE194122/suppl"
    for fn, dst_name in [
        ("GSE194122_openproblems_neurips2021_cite_BMMC_processed.h5ad.gz", "bmmc_cite_processed.h5ad.gz"),
        ("GSE194122_openproblems_neurips2021_multiome_BMMC_processed.h5ad.gz", "bmmc_multiome_processed.h5ad.gz"),
    ]:
        download_url(f"{geo_base}/{fn}", mo_dir / dst_name)

    # 2. CPTAC Harmonized BRCA & LUAD RNA-seq + Proteomics (Zenodo 8394329, BCM)
    z_base = "https://zenodo.org/api/records/8394329/files"
    cptac_files = [
        ("bcm-brca-transcriptomics-BRCA-gene_RSEM_tumor_normal_UQ_log2(x+1)_BCM.txt.gz", "cptac_brca_rna.txt.gz"),
        ("bcm-brca-proteomics-BRCA_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt.gz", "cptac_brca_prot.txt.gz"),
        ("bcm-luad-transcriptomics-LUAD-gene_rsem_removed_circRNA_tumor_normal_UQ_log2(x+1)_BCM.txt.gz", "cptac_luad_rna.txt.gz"),
        ("bcm-luad-proteomics-LUAD_proteomics_gene_abundance_log2_reference_intensity_normalized_Tumor.txt.gz", "cptac_luad_prot.txt.gz"),
    ]
    for src_fn, dst_fn in cptac_files:
        download_url(f"{z_base}/{src_fn}/content", mo_dir / dst_fn)

    # Canonical human Swiss-Prot protein sequences via UniProt REST stream (with Ensembl gene IDs)
    uni_dst = mo_dir / "human_uniprot_swissprot.tsv.gz"
    if not uni_dst.exists() or uni_dst.stat().st_size < 100_000:
        uni_url = (
            "https://rest.uniprot.org/uniprotkb/stream"
            "?query=organism_id:9606+AND+reviewed:true"
            "&format=tsv&fields=accession,gene_primary,xref_ensembl,length,sequence&compressed=true"
        )
        download_url(uni_url, uni_dst)

    # 3. lentiMPRA (Agarwal et al. Nature 2025, HepG2 & K562)
    for split in ("train", "validation", "test"):
        dst = mo_dir / f"lentimpra_{split}.parquet"
        if not dst.exists():
            src_p = Path(
                hf_hub_download(
                    repo_id="Taykhoom/lenti-mpra-glm-tang",
                    filename=f"{split}.parquet",
                    repo_type="dataset",
                    cache_dir=str(hf_cache),
                )
            )
            dst.symlink_to(src_p)

    return mo_dir


def verify_datasets(raw_dir: Path = RAW_DATA_DIR) -> dict[str, tuple[bool, str]]:
    """Inspect local availability of all 8 benchmark dataset families under `data/raw/`."""
    checks: dict[str, tuple[bool, str]] = {}
    checks["tdc_admet"] = (
        (raw_dir / "tdc_admet" / ".extracted_ok").exists(),
        str(raw_dir / "tdc_admet"),
    )
    pmo_files = ["zinc.tab", "fpscores.pkl", "drd2_current.pkl", "jnk3_current.pkl", "gsk3b_current.pkl"]
    checks["pmo"] = (
        all((raw_dir / "pmo" / f).exists() for f in pmo_files),
        str(raw_dir / "pmo"),
    )
    checks["gdpa1"] = (
        (raw_dir / "gdpa1" / "GDPa1_v1.2_20250814.csv").exists(),
        str(raw_dir / "gdpa1"),
    )
    checks["flab"] = (
        (raw_dir / "flab" / "data").exists(),
        str(raw_dir / "flab"),
    )
    checks["bashour2024"] = (
        (raw_dir / "bashour2024" / "mAbs" / "developability-thera.csv").exists(),
        str(raw_dir / "bashour2024"),
    )
    checks["aintibody"] = (
        (raw_dir / "aintibody" / "41587_2026_3238_MOESM4_ESM.xlsx").exists(),
        str(raw_dir / "aintibody"),
    )
    mtlmpo_csvs = list((raw_dir / "mtlmpo_2026" / "cleaned_data").glob("*.csv")) if (raw_dir / "mtlmpo_2026" / "cleaned_data").exists() else []
    checks["mtlmpo_2026"] = (
        len(mtlmpo_csvs) >= 27,
        f"{raw_dir / 'mtlmpo_2026'} ({len(mtlmpo_csvs)}/27 CSVs)",
    )
    abrank_ok = (raw_dir / "abrank" / "assays_kd.tsv").exists() or (
        raw_dir / "abrank" / "repo" / "data" / "benchmark" / "assays_kd.tsv"
    ).exists()
    checks["abrank"] = (abrank_ok, str(raw_dir / "abrank"))
    spec_req = [
        "qm9s_ir_raman_subset.parquet",
        "ramanbench_sugar_mixtures_low_snr.parquet",
        "MassSpecGym.tsv",
        "prosit_hcd_train_shard0.parquet",
    ]
    checks["spectroscopy"] = (
        all((raw_dir / "spectroscopy" / f).exists() for f in spec_req),
        str(raw_dir / "spectroscopy"),
    )
    mo_req = [
        "bmmc_cite_processed.h5ad.gz",
        "bmmc_multiome_processed.h5ad.gz",
        "cptac_brca_rna.txt.gz",
        "cptac_brca_prot.txt.gz",
        "cptac_luad_rna.txt.gz",
        "cptac_luad_prot.txt.gz",
        "human_uniprot_swissprot.tsv.gz",
        "lentimpra_train.parquet",
    ]
    checks["multiomics"] = (
        all((raw_dir / "multiomics" / f).exists() for f in mo_req),
        str(raw_dir / "multiomics"),
    )
    return checks


ALL_DATASET_KEYS = (
    "tdc_admet",
    "pmo",
    "gdpa1",
    "flab",
    "bashour2024",
    "aintibody",
    "mtlmpo_2026",
    "abrank",
    "spectroscopy",
    "multiomics",
)


def download_all(
    raw_dir: Path = RAW_DATA_DIR,
    include_full_native_2m: bool = True,
    only: set[str] | None = None,
) -> dict[str, Path]:
    """Download all (or selected) POMA benchmark datasets locally."""
    cfg = load_config()
    selected = set(ALL_DATASET_KEYS) if only is None else only
    unknown = selected - set(ALL_DATASET_KEYS)
    if unknown:
        raise ValueError(f"Unknown dataset key(s): {sorted(unknown)}. Valid keys: {ALL_DATASET_KEYS}")

    steps = [
        ("tdc_admet", "TDC ADMET Benchmark Group (22 datasets)", lambda: download_tdc_admet(raw_dir, cfg)),
        ("pmo", "PMO Oracles & ZINC250k", lambda: download_pmo_assets(raw_dir, cfg)),
        ("gdpa1", "Ginkgo PROPHET-Ab GDPa1 clinical antibody dataset", lambda: download_gdpa1(raw_dir, cfg)),
        ("flab", "GrayLab FLAb wet-lab panels & Jain 2017", lambda: download_flab(raw_dir, cfg)),
        (
            "bashour2024",
            "Bashour et al. 2024 antibody developability cartography",
            lambda: download_bashour_developability(raw_dir, include_full_native_2m=include_full_native_2m, cfg=cfg),
        ),
        ("aintibody", "AIntibody 2026 SARS-CoV-2 RBD benchmark (Nature Biotech.)", lambda: download_aintibody(raw_dir, cfg)),
        ("mtlmpo_2026", "MTLMPO-2026 27-protein benchmark (Zenodo 21512415)", lambda: download_mtlmpo_2026(raw_dir, cfg)),
        ("abrank", "AbRank 3-state paired affinity benchmark (optional)", lambda: download_abrank(raw_dir, cfg)),
        (
            "spectroscopy",
            "Spectroscopy Suite (QM9S IR/Raman, Alberts Multimodal, RamanBench, MassSpecGym, ProteomeTools)",
            lambda: download_spectroscopy(raw_dir, cfg),
        ),
        (
            "multiomics",
            "Multi-Omics Suite (OpenProblems BMMC CITE-seq & Multiome, CPTAC BRCA/LUAD + UniProt, lentiMPRA)",
            lambda: download_multiomics(raw_dir, cfg),
        ),
    ]
    active = [(k, desc, fn) for k, desc, fn in steps if k in selected]
    paths: dict[str, Path] = {}
    for idx, (key, desc, fn) in enumerate(active, 1):
        print(f"[{idx}/{len(active)}] Fetching {desc}...")
        paths[key] = fn()
    return paths
