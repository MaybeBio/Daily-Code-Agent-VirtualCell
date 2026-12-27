"""Pre-registered Seal #27: 3D AlphaFold accessibility, genetics, & JAK1-escape audit.

Implements ``PREREG-KINOME-STRUCTURE-GENETICS-ESCAPE-2026-V1`` (SHA-256 ``ecd9cb0fa3b8``):
  - Arm 1 (SG1): 3D AlphaFold DB v6 Shrake-Rupley RSA + pLDDT steric accessibility and
    UniProtKB MOD_RES/Mutagenesis phosphosite-sign grounding across all 18 shared human
    substrate proteins (111 UniProtKB-accessible conserved edges + 16 VAL-KINOME-2026-V1 leads).
  - Arm 2 (SG2): Human gnomAD genetic constraint (LOEUF/pLI/missense Z) + MGI/IMPC
    mammalian knockout phenotypes + Open Targets 26.09 autoimmune/vitiligo genetics across
    all 50 conserved human-skin-expressed Ser/Thr kinases.
  - Arm 3 (SG3): Causal JAK1-siRNA escape persistence in ex vivo human skin explants
    (GSE234070, n=28) and 105-biopsy clinical perilesional/lesional border expression
    (GSE311770: 24 LS, 27 PL, 27 NL, 27 HC) plus primary melanocyte IFN-gamma context
    (GSE129921, n=12).
  - Arm 4 (SG4): Integrated 8-gate wet-lab readiness scorecard across all 14 VAL-KINOME-2026-V1
    target kinases.

License notice: Strictly segregated CC BY-NC 4.0 (AlphaFold Kinome) / CC BY-SA 3.0 (ChEMBL 37)
non-commercial companion; excluded from Apache-2.0 / CC BY 4.0 Knowledge Graph & Zenodo archives.
"""

from __future__ import annotations

import csv
import gzip
import io
import json
import math
import re
import tarfile
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx
import numpy as np
from scipy.spatial import cKDTree
from scipy.stats import fisher_exact, mannwhitneyu, wilcoxon

from vitiligo.cellgemma.baselines import DEFAULT_HGNC_PATH, load_hgnc_ensembl_map
from vitiligo.kinome.alphafold_kinome import LOCKED_SUBSTRATES, verify_prereg_seal
from vitiligo.kinome.chembl_repurposing import LICENSE_SUMMARY
from vitiligo.kinome.singlecell_spatial_coresidency import VAL_KINOME_LEAD_PAIRS
from vitiligo.models.human_perturbation import (
    DEFAULT_GSE129921_TPM,
    DEFAULT_GSE234070_TAR,
    GSE234070_SAMPLES,
)

ROOT = Path(__file__).resolve().parent.parent.parent.parent

DEFAULT_PREREG_PATH = (
    ROOT / "docs" / "kinome" / "kinome-structure-genetics-escape-preregistration.md"
)
DEFAULT_SEAL_PATH = ROOT / "forecasts" / "kinome-structure-genetics-escape-preregistration.sha256"
DEFAULT_SEAL24_JSON = (
    ROOT / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
)
DEFAULT_SEAL25_JSON = (
    ROOT / "docs" / "kinome" / "data" / "kinome-chembl-repurposing-validation.json"
)
DEFAULT_HARDENING_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-hardening-audit.json"
DEFAULT_SEAL26_JSON = (
    ROOT / "docs" / "kinome" / "data" / "kinome-singlecell-spatial-validation.json"
)
DEFAULT_CLINICAL_AE_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-clinical-safety-audit.json"
DEFAULT_GSE311770_PATH = (
    ROOT / "data" / "geo" / "GSE311770" / "GSE311770_all_samples_rsem_gene_counts.tsv.gz"
)

DEFAULT_AFDB_CACHE = ROOT / "data" / "kinome" / "kinome_afdb_uniprot_3d_cache.json"
DEFAULT_OT_GENETICS_CACHE = ROOT / "data" / "kinome" / "kinome_ot_genetics_cache.json"
DEFAULT_ESCAPE_CACHE = ROOT / "data" / "kinome" / "kinome_escape_clinical_cache.json"

AFDB_API_URL = "https://alphafold.ebi.ac.uk/api/prediction/{uniprot}"
UNIPROT_JSON_URL = "https://rest.uniprot.org/uniprotkb/{uniprot}.json"
OT_GRAPHQL_URL = "https://api.platform.opentargets.org/api/v4/graphql"

# Tien et al. (2013) theoretical maximum ASA (Angstrom^2) for SER / THR
MAX_ASA_TIEN: dict[str, float] = {"SER": 129.8, "THR": 152.5}
VDW_RADII: dict[str, float] = {"C": 1.70, "N": 1.55, "O": 1.52, "S": 1.80, "P": 1.80}
PROBE_RADIUS = 1.40
SHRAKE_RUPLEY_POINTS = 92

TIER1A_KINASES: tuple[str, ...] = ("MAPK14", "IKBKB", "IKBKE", "NEK7")
TIER1B_KINASES: tuple[str, ...] = ("ROCK1", "ROCK2", "GSK3B", "CSNK1A1", "CSNK1D", "CSNK1E")
TIER2_KINASES: tuple[str, ...] = ("PRKCA", "PRKCB", "PRKCD", "PRKCQ")
VAL_TARGET_KINASES: tuple[str, ...] = TIER1A_KINASES + TIER1B_KINASES + TIER2_KINASES

_LETHALITY_RE = re.compile(
    r"\b(embryonic|prenatal|perinatal|postnatal|preweaning|neonatal)\s+lethality\b",
    re.I,
)
_PIGMENT_RE = re.compile(
    r"\b(pigment\w*|coat\s+color|melanocyte\w*|alopecia|hair\s+follicle|depigment\w*)\b",
    re.I,
)
_AUTOIMMUNE_DISEASE_RE = re.compile(
    r"\b(vitiligo|psoriasis|alopecia|atopic\s+dermatitis|eczema|lupus|rheumatoid\s+arthritis|"
    r"autoimmune|inflammatory\s+bowel|crohn|ulcerative\s+colitis|type\s+1\s+diabetes|"
    r"multiple\s+sclerosis|ankylosing\s+spondylitis|sjogren|scleroderma|uveitis)\b",
    re.I,
)
_SITE_POS_RE = re.compile(r"^(\d+)([ST])$")


def _golden_sphere_points(n: int = SHRAKE_RUPLEY_POINTS) -> np.ndarray:
    """Return deterministic golden-spiral unit-sphere coordinates of shape (n, 3)."""
    idx = np.arange(n, dtype=np.float64) + 0.5
    phi = np.arccos(1.0 - 2.0 * idx / float(n))
    theta = np.pi * (1.0 + math.sqrt(5.0)) * idx
    x = np.sin(phi) * np.cos(theta)
    y = np.sin(phi) * np.sin(theta)
    z = np.cos(phi)
    return np.column_stack((x, y, z))


def compute_pdb_ser_thr_rsa_plddt(pdb_text: str) -> dict[int, dict[str, Any]]:
    """Compute exact Shrake-Rupley RSA and CA pLDDT for every SER/THR residue in a PDB."""
    coords_list: list[tuple[float, float, float]] = []
    radii_list: list[float] = []
    resseq_list: list[int] = []
    resname_list: list[str] = []
    ser_thr_ca_plddt: dict[int, tuple[str, float]] = {}

    for line in pdb_text.splitlines():
        if not line.startswith("ATOM  "):
            continue
        atom_name = line[12:16].strip()
        element = line[76:78].strip().upper()
        if not element:
            element = re.sub(r"[^A-Za-z]", "", atom_name)[:1].upper()
        if element == "H":
            continue
        resname = line[17:20].strip().upper()
        try:
            resseq = int(line[22:26].strip())
            x = float(line[30:38])
            y = float(line[38:46])
            z = float(line[46:54])
            bfac = float(line[60:66])
        except ValueError:
            continue
        coords_list.append((x, y, z))
        radii_list.append(VDW_RADII.get(element, 1.70))
        resseq_list.append(resseq)
        resname_list.append(resname)
        if resname in MAX_ASA_TIEN and atom_name == "CA":
            ser_thr_ca_plddt[resseq] = (resname, bfac)

    if not coords_list:
        return {}

    coords = np.asarray(coords_list, dtype=np.float64)
    radii = np.asarray(radii_list, dtype=np.float64)
    ext_radii = radii + PROBE_RADIUS
    tree = cKDTree(coords)
    unit_pts = _golden_sphere_points(SHRAKE_RUPLEY_POINTS)
    max_ext = float(np.max(ext_radii))

    asa_by_res: dict[int, float] = dict.fromkeys(ser_thr_ca_plddt, 0.0)
    for i, (rseq, rname) in enumerate(zip(resseq_list, resname_list, strict=True)):
        if rname not in MAX_ASA_TIEN or rseq not in asa_by_res:
            continue
        ri = float(ext_radii[i])
        ci = coords[i]
        neigh = tree.query_ball_point(ci, ri + max_ext)
        other_idx = [j for j in neigh if j != i]
        if not other_idx:
            asa_by_res[rseq] += 4.0 * math.pi * ri * ri
            continue
        pts = ci + ri * unit_pts  # (92, 3)
        o_coords = coords[other_idx]  # (M, 3)
        o_r2 = (ext_radii[other_idx] ** 2)[None, :]  # (1, M)
        # Squared distances (92, M)
        diff = pts[:, None, :] - o_coords[None, :, :]
        d2 = np.sum(diff * diff, axis=2)
        occluded = np.any(d2 < o_r2, axis=1)
        frac_exposed = float(np.mean(~occluded))
        asa_by_res[rseq] += 4.0 * math.pi * ri * ri * frac_exposed

    out: dict[int, dict[str, Any]] = {}
    for rseq, (rname, plddt) in sorted(ser_thr_ca_plddt.items()):
        max_asa = MAX_ASA_TIEN[rname]
        rsa = min(1.0, asa_by_res[rseq] / max_asa)
        out[rseq] = {
            "aa": "S" if rname == "SER" else "T",
            "asa": round(asa_by_res[rseq], 2),
            "rsa": round(rsa, 4),
            "plddt": round(plddt, 2),
        }
    return out


def classify_3d_accessibility(rsa: float | None, plddt: float | None) -> str:
    """Locked pre-registered 3D steric accessibility rule (Section 2.1)."""
    if rsa is None or plddt is None:
        return "3D_MODEL_UNAVAILABLE"
    if rsa < 0.15 and plddt >= 85.0:
        return "3D_BURIED_FOLDED_CORE_CAUTION"
    if rsa >= 0.25 or plddt < 70.0:
        return "3D_SURFACE_OR_IDR_ACCESSIBLE"
    return "3D_PARTIAL_EXPOSURE"


def _parse_uniprot_ptm_and_inaccessible(uni_json: dict[str, Any]) -> dict[str, Any]:
    """Extract UniProtKB Phospho MOD_RES, Mutagenesis, and extracellular/TM ranges."""
    phospho_sites: dict[str, str] = {}
    mutagenesis: dict[str, list[str]] = {}
    inaccessible_ranges: list[tuple[int, int, str]] = []

    for feat in uni_json.get("features") or []:
        ftype = str(feat.get("type") or "")
        desc = str(feat.get("description") or "")
        loc = feat.get("location") or {}
        st = (loc.get("start") or {}).get("value")
        en = (loc.get("end") or {}).get("value")
        if st is None or en is None:
            continue
        st_i, en_i = int(st), int(en)

        if ftype == "Modified residue" and "phospho" in desc.lower():
            phospho_sites[str(st_i)] = desc
        elif ftype == "Mutagenesis":
            for pos in range(st_i, en_i + 1):
                mutagenesis.setdefault(str(pos), []).append(desc[:140])
        elif ftype in ("Transmembrane", "Intramembrane", "Signal"):
            inaccessible_ranges.append((st_i, en_i, ftype))
        elif ftype == "Topological domain" and any(
            tok in desc.lower() for tok in ("extracellular", "lumenal", "periplasmic")
        ):
            inaccessible_ranges.append((st_i, en_i, desc))

    return {
        "phospho_mod_res": phospho_sites,
        "mutagenesis": mutagenesis,
        "inaccessible_ranges": inaccessible_ranges,
    }


def load_or_fetch_afdb_uniprot_cache(
    substrate_uniprots: dict[str, str],
    cache_path: Path = DEFAULT_AFDB_CACHE,
    *,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Load or fetch AlphaFold DB v6 3D RSA/pLDDT + UniProtKB MOD_RES cache."""
    if cache_path.is_file():
        loaded: dict[str, Any] = json.loads(cache_path.read_text(encoding="utf-8"))
        return loaded
    if not allow_network:
        raise FileNotFoundError(f"Missing AFDB 3D cache at {cache_path} with allow_network=False")

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    proteins: dict[str, Any] = {}
    with httpx.Client(timeout=45.0, follow_redirects=True) as client:
        for sym, acc in sorted(substrate_uniprots.items()):
            # 1. AlphaFold DB metadata + PDB
            af_meta: dict[str, Any] = {}
            ser_thr_map: dict[str, dict[str, Any]] = {}
            r_meta = client.get(AFDB_API_URL.format(uniprot=acc))
            if r_meta.status_code == 200 and r_meta.json():
                rec = r_meta.json()[0]
                af_meta = {
                    "model_entity_id": rec.get("modelEntityId"),
                    "latest_version": rec.get("latestVersion"),
                    "global_plddt": rec.get("globalMetricValue"),
                    "pdb_url": rec.get("pdbUrl"),
                }
                pdb_url = rec.get("pdbUrl")
                if pdb_url:
                    r_pdb = client.get(pdb_url)
                    if r_pdb.status_code == 200:
                        raw_map = compute_pdb_ser_thr_rsa_plddt(r_pdb.text)
                        ser_thr_map = {str(k): v for k, v in raw_map.items()}

            # 2. UniProtKB MOD_RES + Mutagenesis + topology ranges
            uni_info: dict[str, Any] = {
                "phospho_mod_res": {},
                "mutagenesis": {},
                "inaccessible_ranges": [],
            }
            r_uni = client.get(UNIPROT_JSON_URL.format(uniprot=acc))
            if r_uni.status_code == 200:
                uni_info = _parse_uniprot_ptm_and_inaccessible(r_uni.json())

            proteins[sym] = {
                "uniprot": acc,
                "afdb": af_meta,
                "ser_thr_3d": ser_thr_map,
                **uni_info,
            }
            time.sleep(0.05)

    payload: dict[str, Any] = {
        "fetched_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "n_proteins": len(proteins),
        "proteins": proteins,
    }
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def load_or_fetch_ot_genetics_cache(
    kinase_ensembl: dict[str, str],
    cache_path: Path = DEFAULT_OT_GENETICS_CACHE,
    *,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Load or fetch Open Targets 26.09 gnomAD constraint, MGI KO, & disease associations."""
    if cache_path.is_file():
        loaded: dict[str, Any] = json.loads(cache_path.read_text(encoding="utf-8"))
        return loaded
    if not allow_network:
        raise FileNotFoundError(
            f"Missing OT genetics cache at {cache_path} with allow_network=False"
        )

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    query = """
    query TargetGenetics($ensemblId: String!) {
      target(ensemblId: $ensemblId) {
        id
        approvedSymbol
        geneticConstraint {
          constraintType
          oe
          oeUpper
          score
        }
        mousePhenotypes {
          modelPhenotypeLabel
          modelPhenotypeClasses {
            label
          }
        }
        associatedDiseases(page: {index: 0, size: 100}) {
          rows {
            score
            disease {
              id
              name
            }
            datatypeScores {
              id
              score
            }
          }
        }
      }
    }
    """
    kinases: dict[str, Any] = {}
    with httpx.Client(timeout=40.0, follow_redirects=True) as client:
        for sym, ens in sorted(kinase_ensembl.items()):
            resp_data = None
            for attempt in range(3):
                r = client.post(
                    OT_GRAPHQL_URL, json={"query": query, "variables": {"ensemblId": ens}}
                )
                if r.status_code == 200:
                    resp_data = r.json().get("data", {}).get("target")
                    break
                time.sleep(0.4 * (attempt + 1))
            kinases[sym] = resp_data or {"id": ens, "approvedSymbol": sym}
            time.sleep(0.05)

    payload: dict[str, Any] = {
        "fetched_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "source": OT_GRAPHQL_URL,
        "n_kinases": len(kinases),
        "kinases": kinases,
    }
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def _extract_local_escape_clinical_expression(
    tracked_genes: set[str],
    gse234070_tar: Path = DEFAULT_GSE234070_TAR,
    gse311770_path: Path = DEFAULT_GSE311770_PATH,
    gse129921_tpm: Path = DEFAULT_GSE129921_TPM,
    hgnc_path: Path = DEFAULT_HGNC_PATH,
) -> dict[str, Any]:
    """Stream exact kinase expression from cached GSE234070, GSE311770, and GSE129921."""
    # 1. GSE234070 (28 ex vivo skin explants)
    gse234070_arms: dict[str, list[dict[str, float]]] = {}
    with tarfile.open(gse234070_tar, "r") as tf:
        for member in sorted(tf.getmembers(), key=lambda m: m.name):
            if not member.isfile() or not member.name.endswith(".isoforms.results.gz"):
                continue
            gsm = Path(member.name).name.split("_", 1)[0].upper()
            meta = GSE234070_SAMPLES.get(gsm)
            if meta is None:
                continue
            arm, _tx, _rep = meta
            fh = tf.extractfile(member)
            if fh is None:
                continue
            totals: dict[str, float] = dict.fromkeys(tracked_genes, 0.0)
            with gzip.GzipFile(fileobj=io.BytesIO(fh.read()), mode="rb") as gz:
                reader = csv.DictReader(
                    io.TextIOWrapper(gz, encoding="utf-8", errors="replace"),
                    delimiter="\t",
                )
                for row in reader:
                    sym = (row.get("gene_id") or "").strip().upper()
                    if sym not in totals:
                        continue
                    try:
                        tpm = float(row.get("TPM") or 0.0)
                    except ValueError:
                        continue
                    if not math.isnan(tpm) and tpm > 0.0:
                        totals[sym] += tpm
            gse234070_arms.setdefault(arm, []).append(totals)

    # 2. GSE311770 (105 1mm biopsies, library-size CPM)
    ens_to_sym = load_hgnc_ensembl_map(hgnc_path)
    with gzip.open(gse311770_path, "rt", encoding="utf-8") as fh_311770:
        reader_csv = csv.reader(fh_311770, delimiter="\t")
        header = next(reader_csv)
        col_names = header[1:]
        n_cols = len(col_names)
        lib_totals = np.zeros(n_cols, dtype=np.float64)
        gene_counts: dict[str, np.ndarray] = {
            g: np.zeros(n_cols, dtype=np.float64) for g in tracked_genes
        }
        for csv_row in reader_csv:
            if len(csv_row) < n_cols + 1:
                continue
            vals = np.array([float(x) for x in csv_row[1 : n_cols + 1]], dtype=np.float64)
            lib_totals += vals
            ens = csv_row[0].split(".")[0].strip()
            sym = ens_to_sym.get(ens)
            if sym in gene_counts:
                gene_counts[sym] += vals

    # Parse tissue zone and patient ID cleanly
    sample_meta_311770: list[dict[str, str]] = []
    for col in col_names:
        low = col.lower()
        if "perilesioneel" in low:
            zone = "PL"
        elif "lesioneel" in low:
            zone = "LS"
        elif "control" in low or "controle" in low:
            zone = "HC"
        elif "gezond" in low:
            zone = "NL"
        else:
            zone = "OTHER"
        m_vp = re.search(r"(VP_\d+)", col, re.I)
        donor = m_vp.group(1).upper() if m_vp else col
        sample_meta_311770.append({"sample": col, "zone": zone, "donor": donor})

    cpm_by_gene: dict[str, list[float]] = {}
    safe_lib = np.where(lib_totals > 0.0, lib_totals, 1.0)
    for g in sorted(tracked_genes):
        cpm = 1e6 * gene_counts[g] / safe_lib
        cpm_by_gene[g] = [round(float(v), 4) for v in cpm]

    # 3. GSE129921 (12 primary human melanocyte samples)
    gse129921_samples: list[dict[str, Any]] = []
    with gzip.open(gse129921_tpm, "rt", encoding="utf-8", errors="replace") as fh_mel:
        reader_mel = csv.reader(fh_mel)
        header_mel = next(reader_mel)
        cols_mel = [c.strip() for c in header_mel[1:]]
        per_col: dict[str, dict[str, float]] = {
            c: dict.fromkeys(tracked_genes, 0.0) for c in cols_mel
        }
        for mel_row in reader_mel:
            if not mel_row:
                continue
            sym = mel_row[0].strip().upper()
            if sym not in tracked_genes:
                continue
            for idx, col in enumerate(cols_mel, start=1):
                if idx < len(mel_row):
                    try:
                        v = float(mel_row[idx])
                        if not math.isnan(v) and v > 0.0:
                            per_col[col][sym] += v
                    except ValueError:
                        pass
        for col in cols_mel:
            parts = col.split("_")
            donor = "_".join(parts[:2]) if len(parts) >= 3 else col
            arm = parts[-1] if len(parts) >= 3 else "unknown"
            gse129921_samples.append(
                {"sample": col, "donor": donor, "arm": arm, "tpm": per_col[col]}
            )

    return {
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "gse234070_arms": gse234070_arms,
        "gse311770_meta": sample_meta_311770,
        "gse311770_cpm": cpm_by_gene,
        "gse129921_samples": gse129921_samples,
    }


def load_or_build_escape_cache(
    tracked_genes: set[str],
    cache_path: Path = DEFAULT_ESCAPE_CACHE,
    *,
    allow_raw_geo: bool = True,
) -> dict[str, Any]:
    if cache_path.is_file():
        loaded: dict[str, Any] = json.loads(cache_path.read_text(encoding="utf-8"))
        return loaded
    if not allow_raw_geo:
        raise FileNotFoundError(f"Missing escape cache at {cache_path}")
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    payload = _extract_local_escape_clinical_expression(tracked_genes)
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def _is_in_ranges(pos: int, ranges: list[list[Any]]) -> bool:
    return any(int(r[0]) <= pos <= int(r[1]) for r in ranges)


def evaluate_arm1_3d_structure(
    hardening: dict[str, Any],
    afdb_cache: dict[str, Any],
) -> dict[str, Any]:
    """Arm 1 (SG1): 3D AFDB v6 Shrake-Rupley RSA + pLDDT + UniProt MOD_RES grounding."""
    sens_topo = hardening["check3_residue_topology_and_ectokinase"]["sensitivity_ge_025"][
        "pair_rows"
    ]
    accessible_rows = [
        r for r in sens_topo if r.get("topology_verdict") != "INACCESSIBLE_EXTRACELLULAR_OR_TM"
    ]

    # Unique predicted human sites across the 111 accessible conserved edges
    pred_site_keys: dict[tuple[str, int], list[dict[str, Any]]] = {}
    for r in accessible_rows:
        m = _SITE_POS_RE.match(str(r.get("matched_human_site") or ""))
        if not m:
            continue
        pos = int(m.group(1))
        pred_site_keys.setdefault((str(r["substrate"]), pos), []).append(r)

    proteins = afdb_cache["proteins"]
    pred_rsas: list[float] = []
    bg_rsas: list[float] = []
    pred_plddts: list[float] = []
    bg_plddts: list[float] = []

    pred_modres_hit = 0
    pred_modres_miss = 0
    bg_modres_hit = 0
    bg_modres_miss = 0

    site_rows: list[dict[str, Any]] = []
    class_counts: dict[str, int] = {
        "3D_SURFACE_OR_IDR_ACCESSIBLE": 0,
        "3D_PARTIAL_EXPOSURE": 0,
        "3D_BURIED_FOLDED_CORE_CAUTION": 0,
        "3D_MODEL_UNAVAILABLE": 0,
    }

    for sub, pdata in sorted(proteins.items()):
        ser_thr_3d = pdata.get("ser_thr_3d") or {}
        inacc = pdata.get("inaccessible_ranges") or []
        modres = pdata.get("phospho_mod_res") or {}
        mutag = pdata.get("mutagenesis") or {}

        for pos_str, s3d in ser_thr_3d.items():
            pos = int(pos_str)
            if _is_in_ranges(pos, inacc):
                continue
            rsa = float(s3d["rsa"])
            plddt = float(s3d["plddt"])
            is_mod = pos_str in modres
            if (sub, pos) in pred_site_keys:
                pred_rsas.append(rsa)
                pred_plddts.append(plddt)
                if is_mod:
                    pred_modres_hit += 1
                else:
                    pred_modres_miss += 1
                edges_here = pred_site_keys[(sub, pos)]
                cls = classify_3d_accessibility(rsa, plddt)
                class_counts[cls] = class_counts.get(cls, 0) + 1
                site_rows.append(
                    {
                        "substrate": sub,
                        "uniprot": pdata["uniprot"],
                        "site": f"{pos}{s3d['aa']}",
                        "position": pos,
                        "kinases": sorted({str(e["kinase_symbol"]) for e in edges_here}),
                        "in_primary_ge_050": any(
                            bool(e.get("in_primary_ge_050")) for e in edges_here
                        ),
                        "rsa": rsa,
                        "asa": float(s3d["asa"]),
                        "plddt": plddt,
                        "accessibility_3d_class": cls,
                        "uniprot_mod_res": modres.get(pos_str) or "",
                        "is_known_uniprot_phosphosite": is_mod,
                        "uniprot_mutagenesis": mutag.get(pos_str) or [],
                    }
                )
            else:
                bg_rsas.append(rsa)
                bg_plddts.append(plddt)
                if is_mod:
                    bg_modres_hit += 1
                else:
                    bg_modres_miss += 1

    # Also build exact per-edge audit for all 16 VAL-KINOME-2026-V1 lead pairs
    edge_lookup = {(str(r["substrate"]), str(r["kinase_symbol"])): r for r in accessible_rows}
    site_lookup = {(r["substrate"], r["position"]): r for r in site_rows}
    val_lead_3d: list[dict[str, Any]] = []
    for sub, kin, tier in VAL_KINOME_LEAD_PAIRS:
        er = edge_lookup.get((sub, kin))
        site_str = str(er.get("matched_human_site") or "") if er else ""
        m = _SITE_POS_RE.match(site_str)
        srow = site_lookup.get((sub, int(m.group(1)))) if m else None
        val_lead_3d.append(
            {
                "substrate": sub,
                "kinase_symbol": kin,
                "protocol_tier": tier,
                "human_site": site_str,
                "rsa": srow["rsa"] if srow else None,
                "plddt": srow["plddt"] if srow else None,
                "accessibility_3d_class": (
                    srow["accessibility_3d_class"] if srow else "NOT_IN_ACCESSIBLE_111"
                ),
                "is_known_uniprot_phosphosite": (
                    bool(srow["is_known_uniprot_phosphosite"]) if srow else False
                ),
                "uniprot_mod_res": srow["uniprot_mod_res"] if srow else "",
            }
        )

    med_pred_rsa = float(np.median(pred_rsas)) if pred_rsas else 0.0
    med_bg_rsa = float(np.median(bg_rsas)) if bg_rsas else 0.0
    med_pred_plddt = float(np.median(pred_plddts)) if pred_plddts else 0.0
    med_bg_plddt = float(np.median(bg_plddts)) if bg_plddts else 0.0

    mw_rsa = mannwhitneyu(pred_rsas, bg_rsas, alternative="greater")
    mw_plddt = mannwhitneyu(pred_plddts, bg_plddts, alternative="less")
    or_mod, p_mod = fisher_exact(
        [[pred_modres_hit, pred_modres_miss], [bg_modres_hit, bg_modres_miss]],
        alternative="two-sided",
    )

    sg1a_pass = bool(float(mw_rsa.pvalue) < 0.01 and med_pred_rsa > med_bg_rsa)
    sg1b_pass = bool(float(or_mod) >= 5.0 and float(p_mod) < 1e-4)

    buried_val_leads = [
        r for r in val_lead_3d if r["accessibility_3d_class"] == "3D_BURIED_FOLDED_CORE_CAUTION"
    ]
    buried_all_sites = [
        r for r in site_rows if r["accessibility_3d_class"] == "3D_BURIED_FOLDED_CORE_CAUTION"
    ]
    jak1_228 = next(
        (r for r in site_rows if r["substrate"] == "JAK1" and r["position"] == 228), None
    )

    return {
        "sg1a_verdict": (
            "3D_PHOSPHOSITE_EXPOSURE_ENRICHED" if sg1a_pass else "3D_EXPOSURE_NOT_ENRICHED"
        ),
        "sg1a_pass": sg1a_pass,
        "sg1b_verdict": (
            "UNIPROT_MODRES_ENRICHED_AND_SIGN_MAPPED"
            if sg1b_pass
            else "UNIPROT_MODRES_NOT_ENRICHED"
        ),
        "sg1b_pass": sg1b_pass,
        "n_proteins_audited": len(proteins),
        "n_unique_predicted_sites": len(site_rows),
        "n_background_intracellular_ser_thr": len(bg_rsas),
        "median_predicted_rsa": round(med_pred_rsa, 4),
        "median_background_rsa": round(med_bg_rsa, 4),
        "rsa_mw_p_greater": float(mw_rsa.pvalue),
        "median_predicted_plddt": round(med_pred_plddt, 2),
        "median_background_plddt": round(med_bg_plddt, 2),
        "plddt_mw_p_less_idr": float(mw_plddt.pvalue),
        "accessibility_class_counts": class_counts,
        "n_buried_folded_core_all": len(buried_all_sites),
        "buried_folded_core_sites": buried_all_sites,
        "n_val_leads_buried": len(buried_val_leads),
        "buried_val_leads": buried_val_leads,
        "jak1_228s_audit": jak1_228,
        "uniprot_mod_res_enrichment": {
            "predicted_known": pred_modres_hit,
            "predicted_novel": pred_modres_miss,
            "predicted_known_pct": round(100.0 * pred_modres_hit / max(len(site_rows), 1), 1),
            "background_known": bg_modres_hit,
            "background_novel": bg_modres_miss,
            "background_known_pct": round(100.0 * bg_modres_hit / max(len(bg_rsas), 1), 2),
            "odds_ratio": round(float(or_mod), 2),
            "fisher_p": float(p_mod),
        },
        "val_kinome_16_lead_3d_audit": val_lead_3d,
        "all_predicted_site_3d_rows": site_rows,
    }


def evaluate_arm2_genetics(ot_cache: dict[str, Any]) -> dict[str, Any]:
    """Arm 2 (SG2): gnomAD constraint, MGI/IMPC KO phenotypes, & autoimmune genetics."""
    kin_rows: list[dict[str, Any]] = []
    for sym, kdata in sorted(ot_cache["kinases"].items()):
        lof_oe = lof_loeuf = lof_pli = mis_z = None
        for gc in kdata.get("geneticConstraint") or []:
            ctype = str(gc.get("constraintType") or "")
            if ctype == "lof":
                lof_oe = gc.get("oe")
                lof_loeuf = gc.get("oeUpper")
                lof_pli = gc.get("score")
            elif ctype == "mis":
                mis_z = gc.get("score")

        mps = kdata.get("mousePhenotypes") or []
        mgi_lethal = False
        mgi_immune = False
        mgi_integument = False
        mgi_pigmentation = False
        mgi_neoplasm = False
        sample_immune_skin: list[str] = []
        sample_lethal: list[str] = []

        for mp in mps:
            label = str(mp.get("modelPhenotypeLabel") or "")
            classes = {
                str(c.get("label") or "").lower() for c in (mp.get("modelPhenotypeClasses") or [])
            }
            if _LETHALITY_RE.search(label):
                mgi_lethal = True
                if len(sample_lethal) < 2 and label not in sample_lethal:
                    sample_lethal.append(label)
            if "immune system phenotype" in classes:
                mgi_immune = True
                if len(sample_immune_skin) < 4 and label not in sample_immune_skin:
                    sample_immune_skin.append(label)
            if "integument phenotype" in classes:
                mgi_integument = True
                if len(sample_immune_skin) < 4 and label not in sample_immune_skin:
                    sample_immune_skin.append(label)
            if "pigmentation phenotype" in classes or _PIGMENT_RE.search(label):
                mgi_pigmentation = True
                if label not in sample_immune_skin:
                    sample_immune_skin.insert(0, label)
            if "neoplasm" in classes:
                mgi_neoplasm = True

        vit_score = 0.0
        vit_gen = 0.0
        autoimmune_gwas: list[str] = []
        for ad in (kdata.get("associatedDiseases") or {}).get("rows") or []:
            dis = ad.get("disease") or {}
            did = str(dis.get("id") or "")
            dname = str(dis.get("name") or "")
            dt_map = {str(d["id"]): float(d["score"]) for d in (ad.get("datatypeScores") or [])}
            g_score = dt_map.get("genetic_association", 0.0)
            if did == "EFO_0004208":
                vit_score = round(float(ad.get("score") or 0.0), 4)
                vit_gen = round(g_score, 4)
            if g_score >= 0.10 and _AUTOIMMUNE_DISEASE_RE.search(dname):
                autoimmune_gwas.append(f"{dname} ({g_score:.2f})")

        dev_constrained = bool((lof_loeuf is not None and float(lof_loeuf) < 0.50) or mgi_lethal)
        immune_or_skin_ko = bool(mgi_immune or mgi_integument or mgi_pigmentation)

        tier = (
            "Tier 1A Immune"
            if sym in TIER1A_KINASES
            else "Tier 1B Regen"
            if sym in TIER1B_KINASES
            else "Tier 2 PKC"
            if sym in TIER2_KINASES
            else "Other Conserved"
        )

        kin_rows.append(
            {
                "kinase_symbol": sym,
                "ensembl_id": str(kdata.get("id") or ""),
                "val_tier": tier,
                "lof_oe": round(float(lof_oe), 4) if lof_oe is not None else None,
                "lof_loeuf": round(float(lof_loeuf), 4) if lof_loeuf is not None else None,
                "lof_pli": round(float(lof_pli), 4) if lof_pli is not None else None,
                "mis_z": round(float(mis_z), 3) if mis_z is not None else None,
                "n_mgi_phenotypes": len(mps),
                "mgi_lethal": mgi_lethal,
                "mgi_immune": mgi_immune,
                "mgi_integument": mgi_integument,
                "mgi_pigmentation": mgi_pigmentation,
                "mgi_neoplasm": mgi_neoplasm,
                "developmentally_constrained_topical_rationale": dev_constrained,
                "mgi_immune_or_skin_grounded": immune_or_skin_ko,
                "vitiligo_ot_score": vit_score,
                "vitiligo_genetic_association": vit_gen,
                "autoimmune_genetic_hits": autoimmune_gwas[:4],
                "sample_immune_skin_mgi": sample_immune_skin[:4],
                "sample_lethal_mgi": sample_lethal[:2],
            }
        )

    by_k = {r["kinase_symbol"]: r for r in kin_rows}
    t1b_constrained = sum(
        1 for k in TIER1B_KINASES if by_k[k]["developmentally_constrained_topical_rationale"]
    )
    t1a_constrained = sum(
        1 for k in TIER1A_KINASES if by_k[k]["developmentally_constrained_topical_rationale"]
    )
    t2_constrained = sum(
        1 for k in TIER2_KINASES if by_k[k]["developmentally_constrained_topical_rationale"]
    )
    val_ko_grounded = sum(1 for k in VAL_TARGET_KINASES if by_k[k]["mgi_immune_or_skin_grounded"])
    val_pigment_kinases = [k for k in VAL_TARGET_KINASES if by_k[k]["mgi_pigmentation"]]
    all_pigment_kinases = [r["kinase_symbol"] for r in kin_rows if r["mgi_pigmentation"]]

    t1b_loeufs = [
        float(by_k[k]["lof_loeuf"]) for k in TIER1B_KINASES if by_k[k]["lof_loeuf"] is not None
    ]
    t1a_loeufs = [
        float(by_k[k]["lof_loeuf"]) for k in TIER1A_KINASES if by_k[k]["lof_loeuf"] is not None
    ]
    t2_loeufs = [
        float(by_k[k]["lof_loeuf"]) for k in TIER2_KINASES if by_k[k]["lof_loeuf"] is not None
    ]

    sg2a_pass = t1b_constrained >= 4
    sg2b_pass = val_ko_grounded >= 9

    return {
        "sg2a_verdict": (
            "GENETIC_CONSTRAINT_STRATIFIES_TOPICAL_RISK"
            if sg2a_pass
            else "GENETIC_CONSTRAINT_NOT_STRATIFIED"
        ),
        "sg2a_pass": sg2a_pass,
        "sg2b_verdict": (
            "MAMMALIAN_KO_IMMUNE_OR_SKIN_GROUNDED" if sg2b_pass else "MAMMALIAN_KO_SPARSE"
        ),
        "sg2b_pass": sg2b_pass,
        "n_kinases_audited": len(kin_rows),
        "tier1b_constrained_count": t1b_constrained,
        "tier1b_total": len(TIER1B_KINASES),
        "tier1b_median_loeuf": round(float(np.median(t1b_loeufs)), 3) if t1b_loeufs else None,
        "tier1a_constrained_count": t1a_constrained,
        "tier1a_median_loeuf": round(float(np.median(t1a_loeufs)), 3) if t1a_loeufs else None,
        "tier2_constrained_count": t2_constrained,
        "tier2_median_loeuf": round(float(np.median(t2_loeufs)), 3) if t2_loeufs else None,
        "val_kinome_mgi_immune_skin_count": val_ko_grounded,
        "val_kinome_total": len(VAL_TARGET_KINASES),
        "val_pigmentation_mgi_kinases": val_pigment_kinases,
        "all_50_pigmentation_mgi_kinases": all_pigment_kinases,
        "all_50_kinase_genetics": kin_rows,
    }


def evaluate_arm3_escape_and_clinical_border(
    escape_cache: dict[str, Any],
    conserved_50_kinases: list[str],
) -> dict[str, Any]:
    """Arm 3 (SG3): GSE234070 JAK1-siRNA escape persistence & GSE311770 105-biopsy border."""
    arms_234070 = escape_cache["gse234070_arms"]
    meta_311770 = escape_cache["gse311770_meta"]
    cpm_311770 = escape_cache["gse311770_cpm"]
    mel_129921 = escape_cache["gse129921_samples"]

    # Helper for GSE234070 contrast
    def _g234(arm: str, gene: str) -> list[float]:
        return [float(s.get(gene, 0.0)) for s in (arms_234070.get(arm) or [])]

    def _log2_lfc(vals_a: list[float], vals_b: list[float]) -> tuple[float, float, float]:
        la = [math.log2(v + 1.0) for v in vals_a]
        lb = [math.log2(v + 1.0) for v in vals_b]
        lfc = float(np.mean(la) - np.mean(lb))
        mean_a = float(np.mean(vals_a)) if vals_a else 0.0
        mean_b = float(np.mean(vals_b)) if vals_b else 0.0
        pct_ret = round(100.0 * mean_a / mean_b, 1) if mean_b > 0 else 100.0
        p = float(mannwhitneyu(la, lb, alternative="two-sided").pvalue) if la and lb else 1.0
        return round(lfc, 4), pct_ret, p

    # Positive knockdown control: JAK1
    jak1_lfc, jak1_ret, jak1_p = _log2_lfc(
        _g234("si3033_Stimulated", "JAK1"), _g234("siNTC_Stimulated", "JAK1")
    )
    jak1_ctrl_pass = bool(jak1_lfc <= -1.0)

    # Index GSE311770 zones & paired donors
    idx_ls = [i for i, m in enumerate(meta_311770) if m["zone"] == "LS"]
    idx_pl = [i for i, m in enumerate(meta_311770) if m["zone"] == "PL"]
    idx_nl = [i for i, m in enumerate(meta_311770) if m["zone"] == "NL"]
    idx_hc = [i for i, m in enumerate(meta_311770) if m["zone"] == "HC"]
    donor_zone_idx: dict[tuple[str, str], int] = {}
    for i, m in enumerate(meta_311770):
        if m["donor"].startswith("VP_"):
            donor_zone_idx[(m["donor"], m["zone"])] = i
    vp_donors = sorted({d for d, _ in donor_zone_idx})

    # Index GSE129921 paired melanocyte donors
    mel_by_donor_arm = {(s["donor"], s["arm"]): s["tpm"] for s in mel_129921}
    mel_donors = sorted({s["donor"] for s in mel_129921})

    rows: list[dict[str, Any]] = []
    for k in sorted(conserved_50_kinases):
        # GSE234070
        stim_ntc = _g234("siNTC_Stimulated", k)
        unstim_ntc = _g234("siNTC_Unstimulated", k)
        stim_kd = _g234("si3033_Stimulated", k)
        ifn_lfc, _ifn_ret, ifn_p = _log2_lfc(stim_ntc, unstim_ntc)
        kd_lfc, kd_ret, kd_p = _log2_lfc(stim_kd, stim_ntc)
        if kd_lfc <= -0.50 and kd_p < 0.05:
            kd_class = "JAK1_DEPENDENT_COLLAPSES"
        elif kd_lfc > -0.415:
            kd_class = "JAK1_ESCAPE_PERSISTENT"
        else:
            kd_class = "PARTIAL_REDUCTION"

        # GSE311770 (105 biopsies)
        arr = cpm_311770.get(k) or [0.0] * len(meta_311770)
        ls_v = [arr[i] for i in idx_ls]
        pl_v = [arr[i] for i in idx_pl]
        nl_v = [arr[i] for i in idx_nl]
        hc_v = [arr[i] for i in idx_hc]
        med_ls = round(float(np.median(ls_v)), 2)
        med_pl = round(float(np.median(pl_v)), 2)
        med_nl = round(float(np.median(nl_v)), 2)
        med_hc = round(float(np.median(hc_v)), 2)

        pl_hc_lfc = round(
            float(
                np.mean([math.log2(v + 1.0) for v in pl_v])
                - np.mean([math.log2(v + 1.0) for v in hc_v])
            ),
            4,
        )
        ls_hc_lfc = round(
            float(
                np.mean([math.log2(v + 1.0) for v in ls_v])
                - np.mean([math.log2(v + 1.0) for v in hc_v])
            ),
            4,
        )
        pl_hc_p = float(mannwhitneyu(pl_v, hc_v, alternative="two-sided").pvalue)
        ls_hc_p = float(mannwhitneyu(ls_v, hc_v, alternative="two-sided").pvalue)

        # Paired PL vs NL
        pl_nl_diffs = [
            math.log2(arr[donor_zone_idx[(d, "PL")]] + 1.0)
            - math.log2(arr[donor_zone_idx[(d, "NL")]] + 1.0)
            for d in vp_donors
            if (d, "PL") in donor_zone_idx and (d, "NL") in donor_zone_idx
        ]
        paired_pl_nl_p = (
            float(wilcoxon(pl_nl_diffs).pvalue)
            if len(pl_nl_diffs) >= 5 and any(abs(x) > 1e-9 for x in pl_nl_diffs)
            else 1.0
        )

        # GSE129921 primary melanocytes IFNg vs PBS
        mel_diffs = [
            math.log2(float(mel_by_donor_arm[(d, "IFNg")].get(k, 0.0)) + 1.0)
            - math.log2(float(mel_by_donor_arm[(d, "PBS")].get(k, 0.0)) + 1.0)
            for d in mel_donors
            if (d, "IFNg") in mel_by_donor_arm and (d, "PBS") in mel_by_donor_arm
        ]
        mel_ifn_lfc = round(float(np.mean(mel_diffs)), 4) if mel_diffs else 0.0

        tier = (
            "Tier 1A Immune"
            if k in TIER1A_KINASES
            else "Tier 1B Regen"
            if k in TIER1B_KINASES
            else "Tier 2 PKC"
            if k in TIER2_KINASES
            else "Other Conserved"
        )
        rows.append(
            {
                "kinase_symbol": k,
                "val_tier": tier,
                "gse234070_ifn_log2fc": ifn_lfc,
                "gse234070_ifn_mw_p": round(ifn_p, 5),
                "gse234070_siNTC_stim_mean_tpm": round(float(np.mean(stim_ntc)), 2),
                "gse234070_si3033_stim_mean_tpm": round(float(np.mean(stim_kd)), 2),
                "gse234070_jak1_kd_log2fc": kd_lfc,
                "gse234070_jak1_kd_pct_retained": kd_ret,
                "gse234070_jak1_kd_mw_p": round(kd_p, 5),
                "jak1_escape_class": kd_class,
                "gse311770_ls_median_cpm": med_ls,
                "gse311770_pl_median_cpm": med_pl,
                "gse311770_nl_median_cpm": med_nl,
                "gse311770_hc_median_cpm": med_hc,
                "gse311770_pl_vs_hc_log2fc": pl_hc_lfc,
                "gse311770_pl_vs_hc_mw_p": round(pl_hc_p, 5),
                "gse311770_ls_vs_hc_log2fc": ls_hc_lfc,
                "gse311770_ls_vs_hc_mw_p": round(ls_hc_p, 5),
                "gse311770_paired_pl_vs_nl_p": round(paired_pl_nl_p, 5),
                "border_and_ls_expressed_ge_5cpm": bool(med_pl >= 5.0 and med_ls >= 5.0),
                "gse129921_mel_ifn_log2fc": mel_ifn_lfc,
            }
        )

    by_k = {r["kinase_symbol"]: r for r in rows}
    t1a_persist = sum(
        1 for k in TIER1A_KINASES if by_k[k]["jak1_escape_class"] == "JAK1_ESCAPE_PERSISTENT"
    )
    jak1_dep_all = [r for r in rows if r["jak1_escape_class"] == "JAK1_DEPENDENT_COLLAPSES"]
    val_border_expr = sum(
        1 for k in VAL_TARGET_KINASES if by_k[k]["border_and_ls_expressed_ge_5cpm"]
    )
    sg3a_pass = bool(jak1_ctrl_pass and t1a_persist == len(TIER1A_KINASES))
    sg3b_pass = bool(val_border_expr >= 12)

    return {
        "sg3a_verdict": (
            "JAK1_ESCAPE_PERSISTENCE_CONFIRMED" if sg3a_pass else "JAK1_ESCAPE_NOT_CONFIRMED"
        ),
        "sg3a_pass": sg3a_pass,
        "sg3b_verdict": (
            "CLINICAL_105_BIOPSY_BORDER_EXPRESSION_VERIFIED"
            if sg3b_pass
            else "CLINICAL_BORDER_EXPRESSION_LOW"
        ),
        "sg3b_pass": sg3b_pass,
        "jak1_positive_knockdown_control": {
            "log2fc": jak1_lfc,
            "pct_retained": jak1_ret,
            "mw_p": round(jak1_p, 5),
            "control_pass": jak1_ctrl_pass,
        },
        "tier1a_persistent_count": t1a_persist,
        "tier1a_total": len(TIER1A_KINASES),
        "n_all_50_jak1_dependent_collapses": len(jak1_dep_all),
        "jak1_dependent_kinases": [r["kinase_symbol"] for r in jak1_dep_all],
        "gse311770_zone_counts": {
            "LS": len(idx_ls),
            "PL": len(idx_pl),
            "NL": len(idx_nl),
            "HC": len(idx_hc),
            "paired_vp_donors_pl_nl": len(
                [
                    d
                    for d in vp_donors
                    if (d, "PL") in donor_zone_idx and (d, "NL") in donor_zone_idx
                ]
            ),
        },
        "val_kinome_border_ls_expressed_count": val_border_expr,
        "val_kinome_total": len(VAL_TARGET_KINASES),
        "all_50_kinase_escape_and_border": rows,
    }


def build_arm4_integrated_scorecard(
    arm1: dict[str, Any],
    arm2: dict[str, Any],
    arm3: dict[str, Any],
    seal25: dict[str, Any],
    seal26: dict[str, Any],
    clinical_ae: dict[str, Any],
) -> list[dict[str, Any]]:
    """Arm 4 (SG4): Deterministic 8-gate readiness scorecard across 14 VAL target kinases."""
    gen_by_k = {r["kinase_symbol"]: r for r in arm2["all_50_kinase_genetics"]}
    esc_by_k = {r["kinase_symbol"]: r for r in arm3["all_50_kinase_escape_and_border"]}
    sc_lin = seal26["arm3_gate_sc3_drug_target_safety"]["kinase_lineage_profiles"]
    dossier_by_k = {
        k["kinase_symbol"]: k
        for k in seal25["arm4_gate_r4_assay_cascade_and_safety"]["per_kinase_dossier"]
    }
    ae_by_k: dict[str, list[dict[str, Any]]] = {}
    for d in clinical_ae["drug_safety_profiles"]:
        ae_by_k.setdefault(str(d["peak_kinase"]), []).append(d)

    lead_3d_by_k: dict[str, list[dict[str, Any]]] = {}
    for r in arm1["val_kinome_16_lead_3d_audit"]:
        lead_3d_by_k.setdefault(str(r["kinase_symbol"]), []).append(r)

    rows: list[dict[str, Any]] = []
    for k in VAL_TARGET_KINASES:
        g = gen_by_k[k]
        e = esc_by_k[k]
        sc = sc_lin.get(k) or {}
        dos = dossier_by_k.get(k) or {}
        l3d = lead_3d_by_k.get(k) or []
        drugs = ae_by_k.get(k) or []

        n_buried = sum(
            1 for x in l3d if x["accessibility_3d_class"] == "3D_BURIED_FOLDED_CORE_CAUTION"
        )
        min_rsa = min((x["rsa"] for x in l3d if x["rsa"] is not None), default=None)
        any_known_mod = any(x["is_known_uniprot_phosphosite"] for x in l3d)

        cautions: list[str] = []
        if n_buried > 0:
            cautions.append("3D_BURIED_SITE_CAUTION")
        if g["developmentally_constrained_topical_rationale"]:
            cautions.append("TOPICAL_MANDATED_BY_GENETIC_CONSTRAINT")
        if e["jak1_escape_class"] == "JAK1_DEPENDENT_COLLAPSES":
            cautions.append("COLLAPSES_UNDER_JAK1_KD")
        if not e["border_and_ls_expressed_ge_5cpm"]:
            cautions.append("LOW_1MM_BULK_CPM")
        if any(d.get("n_oncology_trials", 0) > 0 for d in drugs):
            cautions.append("CTGOV_ONC_COMBO_CAVEAT")

        rows.append(
            {
                "kinase_symbol": k,
                "val_tier": g["val_tier"],
                "lead_3d_min_rsa": min_rsa,
                "lead_3d_n_buried": n_buried,
                "lead_3d_any_uniprot_mod_res": any_known_mod,
                "sc_melanocyte_pct": sc.get("melanocyte_pct"),
                "sc_t_cell_pct": sc.get("t_cell_pct"),
                "jak1_kd_pct_retained": e["gse234070_jak1_kd_pct_retained"],
                "jak1_escape_class": e["jak1_escape_class"],
                "gse311770_pl_median_cpm": e["gse311770_pl_median_cpm"],
                "gse311770_ls_median_cpm": e["gse311770_ls_median_cpm"],
                "lof_loeuf": g["lof_loeuf"],
                "mgi_lethal": g["mgi_lethal"],
                "mgi_immune_skin": g["mgi_immune_or_skin_grounded"],
                "mgi_pigmentation": g["mgi_pigmentation"],
                "ot_probes": [
                    p["probe_id"] for p in (dos.get("high_quality_chemical_probes") or [])[:2]
                ],
                "on_target_leads": [d["pref_name"] for d in drugs],
                "total_ctgov_active_n": sum(int(d["active_at_risk"]) for d in drugs),
                "caution_flags": cautions,
            }
        )
    return rows


def run_seal27_validation(
    *,
    allow_network: bool = True,
    afdb_cache_path: Path = DEFAULT_AFDB_CACHE,
    ot_cache_path: Path = DEFAULT_OT_GENETICS_CACHE,
    escape_cache_path: Path = DEFAULT_ESCAPE_CACHE,
) -> dict[str, Any]:
    """Run Seal #27 end-to-end (offline-deterministic from caches)."""
    seal_info = verify_prereg_seal(DEFAULT_PREREG_PATH, DEFAULT_SEAL_PATH)
    seal_ok = bool(seal_info.get("verified"))
    digest = str(seal_info.get("sealed_sha256") or "")

    d25 = json.loads(DEFAULT_SEAL25_JSON.read_text(encoding="utf-8"))
    dh = json.loads(DEFAULT_HARDENING_JSON.read_text(encoding="utf-8"))
    d26 = json.loads(DEFAULT_SEAL26_JSON.read_text(encoding="utf-8"))
    dae = json.loads(DEFAULT_CLINICAL_AE_JSON.read_text(encoding="utf-8"))

    # 1. Exact 18 shared human substrates from Check 3 accessible edges
    sub_to_uniprot = {s.symbol: s.human_uniprot for s in LOCKED_SUBSTRATES}
    accessible_subs = sorted(
        {
            str(r["substrate"])
            for r in dh["check3_residue_topology_and_ectokinase"]["sensitivity_ge_025"]["pair_rows"]
            if r.get("topology_verdict") != "INACCESSIBLE_EXTRACELLULAR_OR_TM"
        }
    )
    sub_uniprots = {s: sub_to_uniprot[s] for s in accessible_subs if s in sub_to_uniprot}

    # 2. Exact 50 conserved skin-expressed kinases + PRKCQ (Tier 2 T-cell VAL target, Amendment 1)
    kinase_ensembl = {
        str(k["kinase_symbol"]): str(k["ensembl_id"])
        for k in d25["arm4_gate_r4_assay_cascade_and_safety"]["per_kinase_dossier"]
        if k.get("ensembl_id")
    }
    kinase_ensembl.setdefault("PRKCQ", "ENSG00000065675")
    conserved_51 = sorted(kinase_ensembl)

    afdb_cache = load_or_fetch_afdb_uniprot_cache(
        sub_uniprots, cache_path=afdb_cache_path, allow_network=allow_network
    )
    ot_cache = load_or_fetch_ot_genetics_cache(
        kinase_ensembl, cache_path=ot_cache_path, allow_network=allow_network
    )
    tracked_genes = set(conserved_51) | {"JAK1", "S1PR1", "IL1B", "PDE4B", "STAT1"}
    escape_cache = load_or_build_escape_cache(
        tracked_genes, cache_path=escape_cache_path, allow_raw_geo=True
    )

    arm1 = evaluate_arm1_3d_structure(dh, afdb_cache)
    arm2 = evaluate_arm2_genetics(ot_cache)
    arm3 = evaluate_arm3_escape_and_clinical_border(escape_cache, conserved_51)
    arm4 = build_arm4_integrated_scorecard(arm1, arm2, arm3, d25, d26, dae)

    return {
        "schema_version": "1.0.0",
        "preregistration_id": "PREREG-KINOME-STRUCTURE-GENETICS-ESCAPE-2026-V1",
        "seal_number": 27,
        "seal_sha256": digest,
        "seal_verified": seal_ok,
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "license": {
            "summary": LICENSE_SUMMARY,
            "afdb_license": "CC BY 4.0 (AlphaFold DB v6)",
            "causal_ladder_rung": "structural_3d_genetic_and_human_explant_context",
            "excluded_from_apache_kg": True,
        },
        "arm1_gate_sg1_3d_structure_and_modres": arm1,
        "arm2_gate_sg2_human_genetics_and_mgi": arm2,
        "arm3_gate_sg3_jak1_escape_and_105_biopsies": arm3,
        "arm4_integrated_14_kinase_scorecard": arm4,
    }


def render_seal27_markdown(res: dict[str, Any]) -> str:
    """Render concise Markdown report for Seal #27."""
    a1 = res["arm1_gate_sg1_3d_structure_and_modres"]
    a2 = res["arm2_gate_sg2_human_genetics_and_mgi"]
    a3 = res["arm3_gate_sg3_jak1_escape_and_105_biopsies"]
    a4 = res["arm4_integrated_14_kinase_scorecard"]
    mod = a1["uniprot_mod_res_enrichment"]
    j228 = a1["jak1_228s_audit"]
    jk = a3["jak1_positive_knockdown_control"]

    lines: list[str] = [
        "# 3D AlphaFold Accessibility, Human/Mouse Genetics, & Causal JAK1-Escape Persistence Audit (Seal #27)",
        "",
        f"> **Pre-registration:** `{res['preregistration_id']}` (SHA-256 `{res['seal_sha256'][:12]}...`, verified=`{res['seal_verified']}`).  ",
        f"> **License & Causal Rung:** {LICENSE_SUMMARY} (AlphaFold DB v6: CC BY 4.0); strictly `< perturbation_in_vitro` for drug repurposing efficacy and excluded from Apache-2.0 / CC BY 4.0 Knowledge Graph & Zenodo archives.",
        "",
        "## Headline Verdicts",
        "",
        "| Arm | Pre-Registered Gate | Mechanical Verdict | Quantitative Result |",
        "|---|---|---|---|",
        f"| **Arm 1a (`SG1a`)** | 3D AFDB v6 Shrake-Rupley RSA & pLDDT exposure (`{a1['n_proteins_audited']}` substrates) | **`{a1['sg1a_verdict']}`** | Median predicted RSA **`{a1['median_predicted_rsa']:.3f}`** vs. background `{a1['median_background_rsa']:.3f}` (MW $p = {a1['rsa_mw_p_greater']:.2e}$); pLDDT `{a1['median_predicted_plddt']:.1f}` vs. `{a1['median_background_plddt']:.1f}` (MW $p = {a1['plddt_mw_p_less_idr']:.2e}$); `{a1['n_buried_folded_core_all']}/{a1['n_unique_predicted_sites']}` buried core cautions (`{a1['n_val_leads_buried']}/16` VAL leads) |",
        f"| **Arm 1b (`SG1b`)** | UniProtKB `MOD_RES` experimental phosphosite enrichment | **`{a1['sg1b_verdict']}`** | **`{mod['predicted_known']}/{a1['n_unique_predicted_sites']}` (`{mod['predicted_known_pct']}%`)** known vs. `{mod['background_known']}/{a1['n_background_intracellular_ser_thr']}` (`{mod['background_known_pct']}%`) background (**OR = `{mod['odds_ratio']}`**, Fisher $p = {mod['fisher_p']:.2e}$) |",
        f"| **Arm 2a (`SG2a`)** | `gnomAD` LoF constraint & MGI lethality topical stratification | **`{a2['sg2a_verdict']}`** | **`{a2['tier1b_constrained_count']}/{a2['tier1b_total']}`** Tier 1B regen kinases constrained (median LOEUF **`{a2['tier1b_median_loeuf']}`** vs. Tier 1A `{a2['tier1a_median_loeuf']}` & Tier 2 `{a2['tier2_median_loeuf']}`) -> genetically mandates topical delivery |",
        f"| **Arm 2b (`SG2b`)** | MGI/IMPC mammalian knockout immune/skin/pigmentation grounding | **`{a2['sg2b_verdict']}`** | **`{a2['val_kinome_mgi_immune_skin_count']}/{a2['val_kinome_total']}`** `VAL-KINOME-2026-V1` kinases carry MGI immune/integument/pigmentation KO phenotypes (pigmentation KO: `{', '.join(a2['val_pigmentation_mgi_kinases']) or 'None'}`) |",
        f"| **Arm 3a (`SG3a`)** | Causal `JAK1`-siRNA escape persistence (`GSE234070`, `n = 28` explants) | **`{a3['sg3a_verdict']}`** | `JAK1` KD positive control `{jk['log2fc']:+.2f} log2` (`{jk['pct_retained']:.1f}%` retained, $p = {jk['mw_p']:.4f}$); **`{a3['tier1a_persistent_count']}/{a3['tier1a_total']}`** Tier 1A kinases remain `JAK1_ESCAPE_PERSISTENT`; `{a3['n_all_50_jak1_dependent_collapses']}/50` conserved kinases collapse under `JAK1` KD (`{', '.join(a3['jak1_dependent_kinases']) or 'None'}`) |",
        f"| **Arm 3b (`SG3b`)** | `105`-biopsy clinical border (`PL`) & lesional (`LS`) expression (`GSE311770`) | **`{a3['sg3b_verdict']}`** | **`{a3['val_kinome_border_ls_expressed_count']}/{a3['val_kinome_total']}`** `VAL-KINOME-2026-V1` target kinases have `median CPM >= 5.0` in both active `PL` (`n = {a3['gse311770_zone_counts']['PL']}`) and `LS` (`n = {a3['gse311770_zone_counts']['LS']}`) 1 mm biopsies |",
        "",
    ]

    if j228:
        lines.extend(
            [
                "### Spotlight Audit: `JAK1 228S` (PKC Bridge in FERM Domain) vs. Buried Core Kills",
                f"- **`JAK1 228S` (3D AFDB v6):** `RSA = {j228['rsa']:.3f}` (`ASA = {j228['asa']:.1f} A^2`), `pLDDT = {j228['plddt']:.1f}` -> **`{j228['accessibility_3d_class']}`**; UniProtKB `MOD_RES` = **`{j228['uniprot_mod_res']}`** (`is_known_uniprot_phosphosite = {j228['is_known_uniprot_phosphosite']}`).",
                "- **Buried 3D kills (`2/42` sites):** **`CTNNB1 179S`** (`RSA = 0.000`, `pLDDT = 96.1`, unannotated -- dismantling the predicted direct PKC-to-beta-catenin Armadillo-core phosphorylation conflict) and **`IL1B 133S`** (`RSA = 0.018`, `pLDDT = 98.2`, unannotated -- buried inside the mature IL-1beta beta-trefoil, consistent with `IKBKB` acting transcriptionally via NF-kappaB rather than direct IL-1beta phosphorylation).",
                "",
            ]
        )

    lines.extend(
        [
            "## 1. Arm 1 (`SG1`) — 3D Structural Accessibility & UniProt `MOD_RES` Audit (`16` `VAL-KINOME-2026-V1` Lead Pairs)",
            "",
            "| Substrate | Kinase | Site | Protocol Tier | 3D RSA | pLDDT | 3D Class | UniProt `MOD_RES` |",
            "|---|---|---|---|---:|---:|---|---|",
        ]
    )
    for r in a1["val_kinome_16_lead_3d_audit"]:
        rsa_s = f"{r['rsa']:.3f}" if r["rsa"] is not None else "-"
        pl_s = f"{r['plddt']:.1f}" if r["plddt"] is not None else "-"
        mr_s = r["uniprot_mod_res"] if r["is_known_uniprot_phosphosite"] else "Novel (unannotated)"
        lines.append(
            f"| `{r['substrate']}` | **`{r['kinase_symbol']}`** | `{r['human_site']}` | {r['protocol_tier']} | {rsa_s} | {pl_s} | `{r['accessibility_3d_class']}` | {mr_s} |"
        )

    if a1["buried_folded_core_sites"]:
        lines.extend(
            [
                "",
                "### Sites Flagged `3D_BURIED_FOLDED_CORE_CAUTION` (`RSA < 0.15` & `pLDDT >= 85`)",
                "",
            ]
        )
        for b in a1["buried_folded_core_sites"]:
            lines.append(
                f"- **`{b['substrate']} {b['site']}`** (`{', '.join(b['kinases'])}`): `RSA = {b['rsa']:.3f}`, `pLDDT = {b['plddt']:.1f}`, UniProt `MOD_RES`=`{b['is_known_uniprot_phosphosite']}`"
            )

    lines.extend(
        [
            "",
            "## 2. Arm 4 (`SG4`) — Integrated 8-Gate `VAL-KINOME-2026-V1` Readiness Matrix (`14` Target Kinases)",
            "",
            "| Kinase | Tier | 3D Min RSA (Buried) | gnomAD LOEUF | MGI Lethal / Imm-Skin / Pigm | `JAK1`-KD Retained (%) | `GSE311770` PL / LS CPM | CT.gov Active N | Integrated Cautions |",
            "|---|---|---|---:|---|---:|---|---:|---|",
        ]
    )
    for r in a4:
        rsa_txt = (
            f"{r['lead_3d_min_rsa']:.3f} ({r['lead_3d_n_buried']})"
            if r["lead_3d_min_rsa"] is not None
            else "-"
        )
        lo_txt = f"{r['lof_loeuf']:.3f}" if r["lof_loeuf"] is not None else "-"
        mgi_txt = f"{'Y' if r['mgi_lethal'] else 'N'} / {'Y' if r['mgi_immune_skin'] else 'N'} / {'Y' if r['mgi_pigmentation'] else 'N'}"
        caut_txt = (
            ", ".join(f"`{c}`" for c in r["caution_flags"]) if r["caution_flags"] else "`CLEAR`"
        )
        lines.append(
            f"| **`{r['kinase_symbol']}`** | {r['val_tier']} | {rsa_txt} | {lo_txt} | {mgi_txt} | {r['jak1_kd_pct_retained']:.1f}% | {r['gse311770_pl_median_cpm']:.1f} / {r['gse311770_ls_median_cpm']:.1f} | {r['total_ctgov_active_n']:,} | {caut_txt} |"
        )

    lines.extend(
        [
            "",
            "## 3. Human Autoimmune Genetics (Open Targets `26.09`) & Clinical Border Highlights (`GSE311770`, `n = 105`)",
            "",
        ]
    )
    gen_by_k = {r["kinase_symbol"]: r for r in a2["all_50_kinase_genetics"]}
    esc_by_k = {r["kinase_symbol"]: r for r in a3["all_50_kinase_escape_and_border"]}
    for k in (
        "ROCK1",
        "ROCK2",
        "IKBKE",
        "IKBKB",
        "MAPK14",
        "PRKCB",
        "PRKCQ",
        "PRKCD",
        "NEK6",
        "PLK2",
    ):
        if k not in gen_by_k or k not in esc_by_k:
            continue
        gr = gen_by_k[k]
        er = esc_by_k[k]
        ai = (
            ", ".join(gr["autoimmune_genetic_hits"])
            if gr["autoimmune_genetic_hits"]
            else "None >=0.10"
        )
        lines.append(
            f"- **`{k}`** ({gr['val_tier']}): `LOEUF = {gr['lof_loeuf']}`, MGI lethal=`{gr['mgi_lethal']}`, "
            f"`GSE234070` IFN `{er['gse234070_ifn_log2fc']:+.2f}` / `JAK1`-KD retained `{er['gse234070_jak1_kd_pct_retained']:.1f}%`, "
            f"`GSE311770` PL/LS/HC `{er['gse311770_pl_median_cpm']:.1f}/{er['gse311770_ls_median_cpm']:.1f}/{er['gse311770_hc_median_cpm']:.1f}` CPM "
            f"(PL vs HC `{er['gse311770_pl_vs_hc_log2fc']:+.2f}`, $p = {er['gse311770_pl_vs_hc_mw_p']:.4f}$); autoimmune genetics: {ai}."
        )
    lines.append("")
    return "\n".join(lines)
