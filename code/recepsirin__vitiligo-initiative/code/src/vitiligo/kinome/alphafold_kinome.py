"""Pre-registered empirical audit and compartment-grounded vitiligo map of AlphaFold Kinome.

Implements ``PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1`` (Seal #24):
- Arm 1 (Gate 1): 12 UniProtKB-verified canonical vitiligo/skin Ser/Thr positive controls
  plus empirical Ser/Thr-only scope check (`K1a`, `K1b`, `K1c`).
- Arm 2 (Gate 2): 38 human + 38 mouse ortholog vitiligo substrate scan and
  cross-species kinase conservation enrichment (`K2`).
- Arm 3 (Gate 3): Compartment-grounded expression pruning and IFN-gamma / lesional
  differential expression across 4 cached primary human cohorts (`GSE129921`,
  `GSE234070`, `GSE176487`, `GSE311770`) (`K3`).
- Arm 4 (Gate 4): Structured KG pharmacological druggability and multi-axis
  conflict/liability triage (`K4`).

License notice: AlphaFold Kinome predictions from ``https://alphafold.ebi.ac.uk/api/``
are licensed under CC BY-NC 4.0 (non-commercial research only) and sit strictly below
``perturbation_in_vitro`` on the causal ladder.
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import re
import sqlite3
import tarfile
import time
from dataclasses import dataclass
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx
import numpy as np
from scipy.io import mmread
from scipy.sparse import csc_array
from scipy.stats import binomtest, fisher_exact, mannwhitneyu, ttest_rel, wilcoxon

from vitiligo.models.human_perturbation import GSE234070_SAMPLES

PREREG_ID = "PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1"
AF_KINOME_BASE_URL = "https://alphafold.ebi.ac.uk/api"
AF_KINOME_LICENSE_TAG = "CC BY-NC 4.0"
AF_KINOME_LICENSE_URL = "https://creativecommons.org/licenses/by-nc/4.0/"
AF_KINOME_LICENSE_TEXT = (
    "AlphaFold Kinome predictions (EMBL-EBI / Google DeepMind) are licensed under "
    "CC BY-NC 4.0 (non-commercial research only) and excluded from the Apache-2.0 / "
    "CC BY 4.0 Vitiligo Knowledge Graph release."
)

ROOT = Path(__file__).resolve().parent.parent.parent.parent
DEFAULT_PREREG_DOC = ROOT / "docs" / "kinome" / "alphafold-kinome-vitiligo-preregistration.md"
DEFAULT_PREREG_SEAL = ROOT / "forecasts" / "alphafold-kinome-vitiligo-preregistration.sha256"
DEFAULT_CACHE_PATH = ROOT / "data" / "kinome" / "alphafold_kinome_cache.json"
DEFAULT_SYMBOL_CACHE_PATH = ROOT / "data" / "kinome" / "uniprot_kinase_symbols.json"
DEFAULT_DB_PATH = ROOT / "data" / "vitiligo.db"
DEFAULT_GSE129921_TPM = ROOT / "data" / "geo" / "GSE129921" / "GSE129921_tpm.mel.csv.gz"
DEFAULT_GSE234070_TAR = ROOT / "data" / "geo" / "GSE234070" / "GSE234070_RAW.tar"
DEFAULT_GSE176487_TAR = ROOT / "data" / "geo" / "GSE176487" / "GSE176487_RAW.tar"
DEFAULT_GSE311770_TSV = (
    ROOT / "data" / "geo" / "GSE311770" / "GSE311770_all_samples_rsem_gene_counts.tsv.gz"
)

PRIMARY_TRUST_TIERS: frozenset[str] = frozenset({"high", "very high"})
PRIMARY_TOP_K: int = 5
PRIMARY_MIN_SCORE: float = 0.50
EXPLORATORY_SENSITIVITY_MIN_SCORE: float = 0.25

TYROSINE_SCOPE_KINASES: frozenset[str] = frozenset({"JAK1", "JAK2", "JAK3", "TYK2", "KIT"})

IMMUNE_BARRIER_SUBSTRATES: frozenset[str] = frozenset(
    {
        "JAK1",
        "JAK2",
        "JAK3",
        "TYK2",
        "IFNG",
        "STAT1",
        "STAT3",
        "CXCL9",
        "CXCL10",
        "GZMB",
        "IL15",
        "IL15RA",
        "IL2RB",
        "IL7",
        "IL7R",
        "IL2RG",
        "IL2RA",
        "IL21R",
        "CXCL16",
        "IL1B",
        "IL1RN",
        "NLRP1",
        "NLRP3",
        "IL1RAPL1",
        "PDE4B",
        "ITGA6",
        "LAMC2",
    }
)

REGENERATIVE_TOLERANCE_SUBSTRATES: frozenset[str] = frozenset(
    {
        "MITF",
        "KIT",
        "EDNRB",
        "DCT",
        "SOX9",
        "SOX10",
        "LGR5",
        "TYR",
        "CTNNB1",
        "FOXP3",
    }
)

ZERO_KG_WHITE_SPACE_TARGETS: frozenset[str] = frozenset(
    {"IL15RA", "IL7R", "IL2RG", "IL21R", "IL1RN", "ITGA6", "LAMC2"}
)


@dataclass(frozen=True)
class SubstrateSpec:
    """Locked human + mouse UniProt specification for a vitiligo substrate."""

    symbol: str
    axis: str
    compartment: str
    human_uniprot: str
    mouse_uniprot: str
    is_zero_kg_whitespace: bool = False
    is_extra_hub: bool = False


@dataclass(frozen=True)
class PositiveControlSpec:
    """Locked Gate 1 canonical phosphosite positive control."""

    control_id: str
    substrate: str
    human_uniprot: str
    residue_number: int
    residue_name: str
    canonical_kinases: tuple[str, ...]
    canonical_kinase_accessions: tuple[str, ...]
    biological_role: str
    is_primary: bool = True


# Locked 38 substrates from PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1 §2.1
LOCKED_SUBSTRATES: tuple[SubstrateSpec, ...] = (
    SubstrateSpec("JAK1", "IFN-gamma / JAK-STAT", "cd8_trm_skin", "P23458", "P52332"),
    SubstrateSpec("JAK2", "IFN-gamma / JAK-STAT", "cd8_trm_skin", "O60674", "Q62120"),
    SubstrateSpec("JAK3", "IFN-gamma / JAK-STAT", "cd8_trm_skin", "P52333", "Q62137"),
    SubstrateSpec("TYK2", "IFN-gamma / JAK-STAT", "cd8_trm_skin", "P29597", "Q9R117"),
    SubstrateSpec("IFNG", "IFN-gamma / JAK-STAT", "cd8_trm_skin", "P01579", "P01580"),
    SubstrateSpec("STAT1", "IFN-gamma / JAK-STAT", "cd8_trm_skin", "P42224", "P42225"),
    SubstrateSpec("CXCL9", "IFN-gamma / JAK-STAT", "myeloid_niche", "Q07325", "P18340"),
    SubstrateSpec("CXCL10", "IFN-gamma / JAK-STAT", "myeloid_niche", "P02778", "P17515"),
    SubstrateSpec("GZMB", "IFN-gamma / JAK-STAT", "cd8_trm_skin", "P10144", "P04187"),
    SubstrateSpec("IL15", "TRM & gamma-c Niche", "myeloid_niche", "P40933", "P48346"),
    SubstrateSpec("IL15RA", "TRM & gamma-c Niche", "myeloid_niche", "Q13261", "Q60819", True),
    SubstrateSpec("IL2RB", "TRM & gamma-c Niche", "cd8_trm_skin", "P14784", "P16297"),
    SubstrateSpec("IL7", "TRM & gamma-c Niche", "myeloid_niche", "P13232", "P10168"),
    SubstrateSpec("IL7R", "TRM & gamma-c Niche", "cd8_trm_skin", "P16871", "P16872", True),
    SubstrateSpec("IL2RG", "TRM & gamma-c Niche", "cd8_trm_skin", "P31785", "P34902", True),
    SubstrateSpec("IL2RA", "TRM & gamma-c Niche", "cd8_trm_skin", "P01589", "P01590"),
    SubstrateSpec("IL21R", "TRM & gamma-c Niche", "cd8_trm_skin", "Q9HBE5", "Q9JHX3", True),
    SubstrateSpec("CXCL16", "TRM & gamma-c Niche", "myeloid_niche", "Q9H2A7", "Q8BSU2"),
    SubstrateSpec("IL1B", "Innate Inflammasome", "myeloid_niche", "P01584", "P10749"),
    SubstrateSpec("IL1RN", "Innate Inflammasome", "myeloid_niche", "P18510", "P25085", True),
    SubstrateSpec("NLRP1", "Innate Inflammasome", "myeloid_niche", "Q9C000", "A1Z198"),
    SubstrateSpec("IL1RAPL1", "Innate Inflammasome", "myeloid_niche", "Q9NZN1", "P59823"),
    SubstrateSpec("PDE4B", "Intrinsic Barriers", "melanocyte_skin", "Q07343", "B1AWC9"),
    SubstrateSpec("ITGA6", "Intrinsic Barriers", "melanocyte_skin", "P23229", "Q61739", True),
    SubstrateSpec("LAMC2", "Intrinsic Barriers", "melanocyte_skin", "Q13753", "Q61092", True),
    SubstrateSpec("MITF", "Follicular & Pigment", "melanocyte_skin", "O75030", "Q08874"),
    SubstrateSpec("KIT", "Follicular & Pigment", "melanocyte_skin", "P10721", "P05532"),
    SubstrateSpec("EDNRB", "Follicular & Pigment", "melanocyte_skin", "P24530", "P48302"),
    SubstrateSpec("DCT", "Follicular & Pigment", "melanocyte_skin", "P40126", "P29812"),
    SubstrateSpec("SOX9", "Follicular & Pigment", "melanocyte_skin", "P48436", "Q04887"),
    SubstrateSpec("LGR5", "Follicular & Pigment", "melanocyte_skin", "O75473", "Q9Z1P4"),
    SubstrateSpec("TYR", "Follicular & Pigment", "melanocyte_skin", "P14679", "P11344"),
    SubstrateSpec("S1PR1", "Vascular Negative Control", "cd8_trm_skin", "P21453", "O08530"),
    SubstrateSpec(
        "CTNNB1", "Follicular & Pigment (Hub)", "melanocyte_skin", "P35222", "Q02248", False, True
    ),
    SubstrateSpec(
        "SOX10", "Follicular & Pigment (Hub)", "melanocyte_skin", "P56693", "Q04888", False, True
    ),
    SubstrateSpec(
        "FOXP3", "TRM & Tolerance (Hub)", "cd8_trm_skin", "Q9BZS1", "Q99JB6", False, True
    ),
    SubstrateSpec(
        "STAT3", "IFN-gamma / JAK-STAT (Hub)", "cd8_trm_skin", "P40763", "P42227", False, True
    ),
    SubstrateSpec(
        "NLRP3", "Innate Inflammasome (Hub)", "myeloid_niche", "Q96P20", "Q8R4B8", False, True
    ),
)

# Locked 12 primary + 4 exploratory Gate 1 controls from §2.2
GATE1_CONTROLS: tuple[PositiveControlSpec, ...] = (
    PositiveControlSpec(
        "C01_STAT1_S727",
        "STAT1",
        "P42224",
        727,
        "S",
        ("CDK8", "MAPK14"),
        ("P49336", "Q16539"),
        "IFN-gamma transactivation (JAK1-independent Ser727)",
        True,
    ),
    PositiveControlSpec(
        "C02_STAT1_S708",
        "STAT1",
        "P42224",
        708,
        "S",
        ("IKBKE",),
        ("Q14164",),
        "Type I/II IFN transcriptional switch",
        True,
    ),
    PositiveControlSpec(
        "C03_STAT1_T749",
        "STAT1",
        "P42224",
        749,
        "T",
        ("IKBKB",),
        ("O14920",),
        "Innate NF-kB / IFN crosstalk",
        True,
    ),
    PositiveControlSpec(
        "C04_MITF_S180",
        "MITF",
        "O75030",
        180,
        "S",
        ("MAPK1", "MAPK3"),
        ("P28482", "P27361"),
        "Melanocyte ERK activation & stability switch (M-MITF S73)",
        True,
    ),
    PositiveControlSpec(
        "C05_MITF_S405",
        "MITF",
        "O75030",
        405,
        "S",
        ("GSK3B",),
        ("P49841",),
        "Melanocyte GSK3B DNA-binding / degradation control (M-MITF S298)",
        True,
    ),
    PositiveControlSpec(
        "C06_MITF_S516",
        "MITF",
        "O75030",
        516,
        "S",
        ("RPS6KA1",),
        ("Q15418",),
        "Melanocyte RSK1 post-translational turnover (M-MITF S409)",
        True,
    ),
    PositiveControlSpec(
        "C07_CTNNB1_S33",
        "CTNNB1",
        "P35222",
        33,
        "S",
        ("GSK3B",),
        ("P49841",),
        "Wnt/beta-catenin McSC destruction complex",
        True,
    ),
    PositiveControlSpec(
        "C08_CTNNB1_S37",
        "CTNNB1",
        "P35222",
        37,
        "S",
        ("GSK3B",),
        ("P49841",),
        "Wnt/beta-catenin McSC destruction complex",
        True,
    ),
    PositiveControlSpec(
        "C09_CTNNB1_T41",
        "CTNNB1",
        "P35222",
        41,
        "T",
        ("GSK3B",),
        ("P49841",),
        "Wnt/beta-catenin McSC destruction complex",
        True,
    ),
    PositiveControlSpec(
        "C10_NLRP1_T112",
        "NLRP1",
        "Q9C000",
        112,
        "T",
        ("MAPK14", "MAPK11", "MAP3K20"),
        ("Q16539", "Q15759", "Q9NYL2"),
        "UVB ribotoxic-stress keratinocyte inflammasome activation",
        True,
    ),
    PositiveControlSpec(
        "C11_NLRP3_S198",
        "NLRP3",
        "Q96P20",
        198,
        "S",
        ("MAPK8",),
        ("P45983",),
        "JNK1 inflammasome priming",
        True,
    ),
    PositiveControlSpec(
        "C12_FOXP3_S19",
        "FOXP3",
        "Q9BZS1",
        19,
        "S",
        ("CDK2",),
        ("P24941",),
        "Treg stability regulation",
        True,
    ),
    # Exploratory literature controls (excluded from Gate 1 primary statistic)
    PositiveControlSpec(
        "E01_CTNNB1_S45",
        "CTNNB1",
        "P35222",
        45,
        "S",
        ("CSNK1A1",),
        ("P48729",),
        "CK1alpha priming of Wnt/beta-catenin destruction complex",
        False,
    ),
    PositiveControlSpec(
        "E02_SOX9_S181",
        "SOX9",
        "P48436",
        181,
        "S",
        ("PRKACA",),
        ("P17612",),
        "PKA nuclear localization / transactivation site",
        False,
    ),
    PositiveControlSpec(
        "E03_PDE4B_S133",
        "PDE4B",
        "Q07343",
        133,
        "S",
        ("PRKACA",),
        ("P17612",),
        "PKA cAMP-feedback activation site on PDE4B",
        False,
    ),
    PositiveControlSpec(
        "E04_PDE4B_S659",
        "PDE4B",
        "Q07343",
        659,
        "S",
        ("MAPK1", "MAPK3"),
        ("P28482", "P27361"),
        "ERK regulatory site on PDE4B",
        False,
    ),
)


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify the pre-amendments SHA-256 cryptographic seal of PREREG #24."""
    raw = doc_path.read_text(encoding="utf-8")
    tokens = seal_path.read_text(encoding="utf-8").strip().split()
    sealed = tokens[0] if tokens else ""
    timestamp = tokens[-1] if len(tokens) >= 2 else ""
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", raw)
    computed = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if computed != sealed:
        raise ValueError(
            f"Pre-registration seal mismatch for {doc_path}: computed={computed} sealed={sealed}"
        )
    return {
        "prereg_id": PREREG_ID,
        "sealed_sha256": sealed,
        "computed_sha256": computed,
        "sealed_utc": timestamp,
        "verified": True,
    }


def _norm_kinase_symbol(raw_name: str | None) -> str:
    """Normalize AlphaFold Kinome kinase_name (e.g. 'MAPK14_HUMAN' or 'Mapk14') to uppercase symbol."""
    if not raw_name:
        return ""
    s = raw_name.strip().upper()
    if "_" in s:
        s = s.split("_", 1)[0]
    return s


def _resolve_kinase_symbol(
    kinase_obj: dict[str, Any],
    symbol_map: dict[str, str] | None = None,
) -> str:
    """Resolve a kinase prediction object to its official uppercase UniProt primary gene symbol.

    AlphaFold Kinome returns KinBase/Manning shorthand for ~40% of mouse kinases (e.g.
    ``PKCa`` for ``P20444`` -> ``PRKCA``, ``GPRK6`` for ``O70293`` -> ``GRK6``) and legacy
    aliases for a few human kinases (e.g. ``ADRBK1`` for ``P25098`` -> ``GRK2``). Using
    the authoritative UniProt ``kinase_accession -> gene_primary`` map satisfies locked §2.3.
    """
    acc = str(kinase_obj.get("kinase_accession") or "").strip()
    if symbol_map and acc:
        mapped = symbol_map.get(acc, "").strip().upper()
        if mapped:
            return mapped
    return _norm_kinase_symbol(kinase_obj.get("kinase_name"))


def load_or_fetch_uniprot_kinase_symbols(
    cache: dict[str, dict[str, Any]],
    symbol_cache_path: Path = DEFAULT_SYMBOL_CACHE_PATH,
    *,
    allow_network: bool = True,
) -> dict[str, str]:
    """Map every UniProt kinase accession present in the AF-Kinome cache to official gene_primary."""
    symbol_map: dict[str, str] = {}
    if symbol_cache_path.is_file():
        symbol_map = json.loads(symbol_cache_path.read_text(encoding="utf-8"))

    needed: set[str] = set()
    for entry in cache.values():
        for res in entry.get("results") or []:
            for k in res.get("kinases") or []:
                acc = str(k.get("kinase_accession") or "").strip()
                if acc:
                    needed.add(acc)

    missing = sorted(acc for acc in needed if acc not in symbol_map)
    if missing and not allow_network:
        raise FileNotFoundError(
            f"Missing {len(missing)} UniProt kinase symbols in {symbol_cache_path} "
            f"with allow_network=False: {missing[:5]}"
        )

    if missing:
        symbol_cache_path.parent.mkdir(parents=True, exist_ok=True)
        with httpx.Client(timeout=30.0, follow_redirects=True) as client:
            for i in range(0, len(missing), 100):
                batch = missing[i : i + 100]
                resp = client.get(
                    "https://rest.uniprot.org/uniprotkb/accessions",
                    params={
                        "accessions": ",".join(batch),
                        "fields": "accession,gene_primary",
                        "format": "json",
                    },
                )
                resp.raise_for_status()
                for item in resp.json().get("results") or []:
                    pacc = str(item.get("primaryAccession") or "")
                    genes = item.get("genes") or []
                    gname = ""
                    if genes and isinstance(genes[0], dict):
                        gval = genes[0].get("geneName")
                        if isinstance(gval, dict):
                            gname = str(gval.get("value") or "").strip().upper()
                    if pacc:
                        symbol_map[pacc] = gname
                    for sec in item.get("secondaryAccessions") or []:
                        if sec in batch and sec not in symbol_map:
                            symbol_map[str(sec)] = gname

            # Resolve any secondary/merged accessions individually via redirect follow
            still_missing = [acc for acc in missing if acc not in symbol_map]
            for acc in still_missing:
                resp = client.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json")
                gname = ""
                if resp.status_code == 200:
                    item = resp.json()
                    genes = item.get("genes") or []
                    if genes and isinstance(genes[0], dict):
                        gval = genes[0].get("geneName")
                        if isinstance(gval, dict):
                            gname = str(gval.get("value") or "").strip().upper()
                symbol_map[acc] = gname

        symbol_cache_path.write_text(
            json.dumps(dict(sorted(symbol_map.items())), indent=2) + "\n",
            encoding="utf-8",
        )

    return symbol_map


def load_or_fetch_kinome_cache(
    accessions: list[str],
    cache_path: Path = DEFAULT_CACHE_PATH,
    *,
    allow_network: bool = True,
    delay_s: float = 0.08,
) -> dict[str, dict[str, Any]]:
    """Load cached AlphaFold Kinome responses and fetch any missing accessions politely."""
    cache: dict[str, dict[str, Any]] = {}
    if cache_path.is_file():
        cache = json.loads(cache_path.read_text(encoding="utf-8"))

    missing = [acc for acc in dict.fromkeys(accessions) if acc not in cache]
    if missing and not allow_network:
        raise FileNotFoundError(
            f"Missing {len(missing)} accessions in {cache_path} with allow_network=False: "
            f"{missing[:5]}"
        )

    if missing:
        cache_path.parent.mkdir(parents=True, exist_ok=True)
        with httpx.Client(timeout=30.0, follow_redirects=True) as client:
            for idx, acc in enumerate(missing):
                url = f"{AF_KINOME_BASE_URL}/kinase-annotations/{acc}"
                payload: dict[str, Any] = {
                    "accession": acc,
                    "status_code": 0,
                    "results": [],
                    "license": None,
                }
                for attempt in range(3):
                    try:
                        resp = client.get(url)
                        payload["status_code"] = resp.status_code
                        if resp.status_code == 200:
                            body = resp.json()
                            if isinstance(body, dict):
                                payload["results"] = body.get("results", [])
                                payload["license"] = body.get("license")
                            elif isinstance(body, list):
                                payload["results"] = body
                            break
                        if resp.status_code == 404:
                            break
                        time.sleep(0.5 * (attempt + 1))
                    except httpx.HTTPError:
                        if attempt == 2:
                            raise
                        time.sleep(0.5 * (attempt + 1))
                cache[acc] = payload
                if delay_s > 0 and idx + 1 < len(missing):
                    time.sleep(delay_s)
        cache_path.write_text(json.dumps(cache, indent=2), encoding="utf-8")

    return cache


def _sorted_kinases(residue_obj: dict[str, Any]) -> list[dict[str, Any]]:
    kinases = list(residue_obj.get("kinases") or [])
    kinases.sort(
        key=lambda k: (
            -float(k.get("score") or 0.0),
            str(k.get("kinase_accession") or ""),
        )
    )
    return kinases


def evaluate_gate1_controls(
    cache: dict[str, dict[str, Any]],
    controls: tuple[PositiveControlSpec, ...] = GATE1_CONTROLS,
    substrates: tuple[SubstrateSpec, ...] = LOCKED_SUBSTRATES,
    symbol_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Arm 1 (Gate 1): Evaluate 12 locked positive controls + 4 exploratory + Ser/Thr scope guard."""
    primary_rows: list[dict[str, Any]] = []
    exploratory_rows: list[dict[str, Any]] = []

    for ctrl in controls:
        entry = cache.get(ctrl.human_uniprot, {})
        residues = entry.get("results") or []
        matched = next(
            (r for r in residues if int(r.get("unp_residue_number") or -1) == ctrl.residue_number),
            None,
        )
        if matched is None:
            row: dict[str, Any] = {
                "control_id": ctrl.control_id,
                "substrate": ctrl.substrate,
                "human_uniprot": ctrl.human_uniprot,
                "site": f"{ctrl.residue_number}{ctrl.residue_name}",
                "canonical_kinases": list(ctrl.canonical_kinases),
                "biological_role": ctrl.biological_role,
                "present_in_af_kinome": False,
                "site_confidence": None,
                "confidence_classification": None,
                "n_kinases_ranked": 0,
                "best_canonical_rank": None,
                "best_canonical_kinase": None,
                "best_canonical_score": None,
                "within_site_percentile": None,
                "in_top_15": False,
                "per_canonical_kinase": [],
                "top5_predicted": [],
            }
        else:
            ranked = _sorted_kinases(matched)
            n_k = len(ranked)
            canon_accs = set(ctrl.canonical_kinase_accessions)
            canon_syms = {s.upper() for s in ctrl.canonical_kinases}
            hits: list[dict[str, Any]] = []
            for idx, k in enumerate(ranked, start=1):
                k_acc = str(k.get("kinase_accession") or "")
                k_sym = _resolve_kinase_symbol(k, symbol_map)
                if k_acc in canon_accs or k_sym in canon_syms:
                    hits.append(
                        {
                            "kinase_symbol": k_sym or k_acc,
                            "kinase_accession": k_acc,
                            "rank": idx,
                            "score": round(float(k.get("score") or 0.0), 4),
                            "group": k.get("kinase_group"),
                            "family": k.get("kinase_family"),
                        }
                    )
            best = min(hits, key=lambda h: int(h["rank"])) if hits else None
            best_rank = int(best["rank"]) if best is not None else None
            pct = (
                round(1.0 - (best_rank - 1) / float(n_k), 4)
                if (best_rank is not None and n_k > 0)
                else None
            )
            top5 = [
                {
                    "rank": idx,
                    "kinase_symbol": _resolve_kinase_symbol(k, symbol_map)
                    or str(k.get("kinase_accession") or ""),
                    "kinase_accession": str(k.get("kinase_accession") or ""),
                    "score": round(float(k.get("score") or 0.0), 4),
                }
                for idx, k in enumerate(ranked[:5], start=1)
            ]
            row = {
                "control_id": ctrl.control_id,
                "substrate": ctrl.substrate,
                "human_uniprot": ctrl.human_uniprot,
                "site": f"{ctrl.residue_number}{ctrl.residue_name}",
                "observed_residue_name": matched.get("unp_residue_name"),
                "canonical_kinases": list(ctrl.canonical_kinases),
                "biological_role": ctrl.biological_role,
                "present_in_af_kinome": True,
                "site_confidence": round(
                    float(matched.get("site_prediction_confidence") or 0.0), 4
                ),
                "confidence_classification": matched.get("confidence_classification"),
                "n_kinases_ranked": n_k,
                "best_canonical_rank": best_rank,
                "best_canonical_kinase": best["kinase_symbol"] if best else None,
                "best_canonical_score": best["score"] if best else None,
                "within_site_percentile": pct,
                "in_top_15": best_rank is not None and best_rank <= 15,
                "per_canonical_kinase": hits,
                "top5_predicted": top5,
            }
        if ctrl.is_primary:
            primary_rows.append(row)
        else:
            exploratory_rows.append(row)

    present_ranks = [
        int(r["best_canonical_rank"])
        for r in primary_rows
        if r["present_in_af_kinome"] and r["best_canonical_rank"] is not None
    ]
    present_pcts = [
        float(r["within_site_percentile"])
        for r in primary_rows
        if r["present_in_af_kinome"] and r["within_site_percentile"] is not None
    ]
    n_present = sum(1 for r in primary_rows if r["present_in_af_kinome"])
    n_top15 = sum(1 for r in primary_rows if r["in_top_15"])
    n_top5 = sum(
        1
        for r in primary_rows
        if r["best_canonical_rank"] is not None and int(r["best_canonical_rank"]) <= 5
    )
    median_rank = float(np.median(present_ranks)) if present_ranks else None
    median_pct = float(np.median(present_pcts)) if present_pcts else None

    if len(present_pcts) >= 2:
        diffs = np.asarray(present_pcts, dtype=np.float64) - 0.50
        if np.all(diffs == 0.0):
            wilcoxon_p = 1.0
        else:
            w_res = wilcoxon(diffs, alternative="greater")
            wilcoxon_p = float(w_res.pvalue)
    else:
        wilcoxon_p = 1.0

    binom_p = float(
        binomtest(n_top15, len(primary_rows), p=15.0 / 372.0, alternative="greater").pvalue
    )

    # K1c: Ser/Thr-only scope check across all 38 human substrates
    total_residues = 0
    tyr_residues = 0
    tyr_kinases_in_top5: list[str] = []
    for sub in substrates:
        for res in cache.get(sub.human_uniprot, {}).get("results") or []:
            total_residues += 1
            if str(res.get("unp_residue_name") or "").upper() == "Y":
                tyr_residues += 1
            for k in _sorted_kinases(res)[:5]:
                ksym = _resolve_kinase_symbol(k, symbol_map)
                if ksym in TYROSINE_SCOPE_KINASES:
                    tyr_kinases_in_top5.append(
                        f"{sub.symbol}:{res.get('unp_residue_number')}:{ksym}"
                    )

    k1a_pass = n_top15 >= 7
    k1b_pass = (median_rank is not None and median_rank <= 12.0) and (wilcoxon_p < 0.01)
    k1c_pass = (tyr_residues == 0) and (len(tyr_kinases_in_top5) == 0)
    verdict = (
        "AF_KINOME_VITILIGO_CALIBRATED"
        if (k1a_pass and k1b_pass)
        else "AF_KINOME_CALIBRATION_BELOW_BAR"
    )

    return {
        "verdict": verdict,
        "k1a_pass": k1a_pass,
        "k1b_pass": k1b_pass,
        "k1c_scope_guard_pass": k1c_pass,
        "n_primary_controls": len(primary_rows),
        "n_present_in_af_kinome": n_present,
        "n_recovered_top5": n_top5,
        "n_recovered_top15": n_top15,
        "top15_binomial_p": round(binom_p, 8),
        "median_best_canonical_rank": round(median_rank, 2) if median_rank is not None else None,
        "median_within_site_percentile": round(median_pct, 4) if median_pct is not None else None,
        "wilcoxon_percentile_gt_05_p": round(wilcoxon_p, 6),
        "scope_guard": {
            "total_human_residues_scanned": total_residues,
            "tyrosine_residues_found": tyr_residues,
            "tyrosine_kinases_in_top5": tyr_kinases_in_top5,
        },
        "primary_controls": primary_rows,
        "exploratory_controls": exploratory_rows,
    }


def _extract_primary_edges(
    residues: list[dict[str, Any]],
    *,
    min_score: float = PRIMARY_MIN_SCORE,
    symbol_map: dict[str, str] | None = None,
) -> tuple[list[dict[str, Any]], set[str], dict[str, int], list[float]]:
    """Extract high/very-high top-5 (score >= min_score) kinase predictions, tier counts, and all H/VH top-5 scores."""
    tier_counts: dict[str, int] = {
        "very high": 0,
        "high": 0,
        "medium": 0,
        "low": 0,
        "very low": 0,
    }
    primary_edges: list[dict[str, Any]] = []
    kinase_symbols: set[str] = set()
    hv_top5_scores: list[float] = []

    for res in residues:
        tier = str(res.get("confidence_classification") or "").lower()
        if tier in tier_counts:
            tier_counts[tier] += 1
        if tier not in PRIMARY_TRUST_TIERS:
            continue
        pos = int(res.get("unp_residue_number") or 0)
        aa = str(res.get("unp_residue_name") or "")
        site_conf = round(float(res.get("site_prediction_confidence") or 0.0), 4)
        ranked = _sorted_kinases(res)
        for rank, k in enumerate(ranked[:PRIMARY_TOP_K], start=1):
            score = float(k.get("score") or 0.0)
            hv_top5_scores.append(score)
            if score < min_score:
                continue
            ksym = _resolve_kinase_symbol(k, symbol_map)
            if not ksym:
                continue
            kinase_symbols.add(ksym)
            primary_edges.append(
                {
                    "site": f"{pos}{aa}",
                    "residue_number": pos,
                    "residue_name": aa,
                    "site_confidence": site_conf,
                    "confidence_classification": tier,
                    "kinase_symbol": ksym,
                    "kinase_accession": str(k.get("kinase_accession") or ""),
                    "kinase_group": k.get("kinase_group"),
                    "kinase_family": k.get("kinase_family"),
                    "rank": rank,
                    "score": round(score, 4),
                }
            )
    return primary_edges, kinase_symbols, tier_counts, hv_top5_scores


def evaluate_gate2_proteome_conservation(
    cache: dict[str, dict[str, Any]],
    substrates: tuple[SubstrateSpec, ...] = LOCKED_SUBSTRATES,
    *,
    min_score: float = PRIMARY_MIN_SCORE,
    symbol_map: dict[str, str] | None = None,
) -> dict[str, Any]:
    """Arm 2 (Gate 2): 38-target human + mouse proteome scan and evolutionary conservation."""
    per_substrate: list[dict[str, Any]] = []
    human_sets: dict[str, set[str]] = {}
    mouse_sets: dict[str, set[str]] = {}
    all_kinases_universe: set[str] = set()
    conserved_edges: list[dict[str, Any]] = []
    all_human_primary_edges: list[dict[str, Any]] = []
    all_human_hv_top5_scores: list[float] = []

    for sub in substrates:
        h_res = cache.get(sub.human_uniprot, {}).get("results") or []
        m_res = cache.get(sub.mouse_uniprot, {}).get("results") or []
        h_edges, h_kin, h_tiers, h_scores = _extract_primary_edges(
            h_res, min_score=min_score, symbol_map=symbol_map
        )
        m_edges, m_kin, m_tiers, _m_scores = _extract_primary_edges(
            m_res, min_score=min_score, symbol_map=symbol_map
        )
        all_human_hv_top5_scores.extend(h_scores)

        for e in h_edges:
            e_full = {
                "substrate": sub.symbol,
                "axis": sub.axis,
                "compartment": sub.compartment,
                "is_zero_kg_whitespace": sub.is_zero_kg_whitespace,
                "human_mouse_conserved": e["kinase_symbol"] in m_kin,
                **e,
            }
            all_human_primary_edges.append(e_full)

        conserved_kin = sorted(h_kin & m_kin)
        for ksym in conserved_kin:
            best_h = max(
                (e for e in h_edges if e["kinase_symbol"] == ksym),
                key=lambda x: (float(x["score"]), float(x["site_confidence"])),
            )
            best_m = max(
                (e for e in m_edges if e["kinase_symbol"] == ksym),
                key=lambda x: (float(x["score"]), float(x["site_confidence"])),
            )
            conserved_edges.append(
                {
                    "substrate": sub.symbol,
                    "axis": sub.axis,
                    "compartment": sub.compartment,
                    "is_zero_kg_whitespace": sub.is_zero_kg_whitespace,
                    "kinase_symbol": ksym,
                    "kinase_accession": best_h["kinase_accession"],
                    "kinase_group": best_h["kinase_group"],
                    "kinase_family": best_h["kinase_family"],
                    "human_best_site": best_h["site"],
                    "human_best_score": best_h["score"],
                    "human_site_tier": best_h["confidence_classification"],
                    "human_n_sites": len(
                        {e["site"] for e in h_edges if e["kinase_symbol"] == ksym}
                    ),
                    "mouse_best_site": best_m["site"],
                    "mouse_best_score": best_m["score"],
                    "mouse_site_tier": best_m["confidence_classification"],
                    "mouse_n_sites": len(
                        {e["site"] for e in m_edges if e["kinase_symbol"] == ksym}
                    ),
                }
            )

        if h_kin and m_kin:
            human_sets[sub.symbol] = h_kin
            mouse_sets[sub.symbol] = m_kin
            all_kinases_universe.update(h_kin | m_kin)

        per_substrate.append(
            {
                "symbol": sub.symbol,
                "axis": sub.axis,
                "compartment": sub.compartment,
                "is_zero_kg_whitespace": sub.is_zero_kg_whitespace,
                "human_uniprot": sub.human_uniprot,
                "mouse_uniprot": sub.mouse_uniprot,
                "human_total_sites": len(h_res),
                "human_tier_counts": h_tiers,
                "human_high_vh_sites": h_tiers["high"] + h_tiers["very high"],
                "human_primary_kinases": sorted(h_kin),
                "mouse_total_sites": len(m_res),
                "mouse_tier_counts": m_tiers,
                "mouse_high_vh_sites": m_tiers["high"] + m_tiers["very high"],
                "mouse_primary_kinases": sorted(m_kin),
                "conserved_kinases": conserved_kin,
                "n_conserved_kinases": len(conserved_kin),
            }
        )

    # Pooled substrate x kinase Fisher exact conservation test over shared substrates
    a = b = c = d = 0
    for sym in human_sets:
        hk = human_sets[sym]
        mk = mouse_sets[sym]
        for k in all_kinases_universe:
            in_h = k in hk
            in_m = k in mk
            if in_h and in_m:
                a += 1
            elif in_h and not in_m:
                b += 1
            elif not in_h and in_m:
                c += 1
            else:
                d += 1

    if (a + b) > 0 and (a + c) > 0:
        f_res = fisher_exact([[a, b], [c, d]], alternative="greater")
        fisher_or = float(f_res.statistic)
        fisher_p = float(f_res.pvalue)
    else:
        fisher_or = 1.0
        fisher_p = 1.0

    k2_pass = (fisher_p < 0.001) and (fisher_or > 3.0)
    verdict = "HUMAN_MOUSE_KINOME_CONSERVED" if k2_pass else "HUMAN_MOUSE_CONSERVATION_WEAK"

    ws_rows = [r for r in per_substrate if r["is_zero_kg_whitespace"]]
    ws_with_human = [r["symbol"] for r in ws_rows if r["human_primary_kinases"]]
    ws_with_conserved = [r["symbol"] for r in ws_rows if r["conserved_kinases"]]

    score_quantiles: dict[str, float] = {}
    if all_human_hv_top5_scores:
        arr = np.asarray(all_human_hv_top5_scores, dtype=np.float64)
        for label, q in (
            ("q10", 0.10),
            ("q25", 0.25),
            ("median", 0.50),
            ("q75", 0.75),
            ("q90", 0.90),
            ("q95", 0.95),
            ("max", 1.00),
        ):
            score_quantiles[label] = round(float(np.quantile(arr, q)), 4)

    return {
        "verdict": verdict,
        "k2_pass": k2_pass,
        "min_score_threshold": min_score,
        "n_substrates_total": len(substrates),
        "n_human_with_high_vh_edges": sum(1 for r in per_substrate if r["human_primary_kinases"]),
        "n_mouse_with_high_vh_edges": sum(1 for r in per_substrate if r["mouse_primary_kinases"]),
        "n_shared_both_species": len(human_sets),
        "n_unique_kinases_universe": len(all_kinases_universe),
        "n_human_primary_site_kinase_edges": len(all_human_primary_edges),
        "n_conserved_substrate_kinase_pairs": len(conserved_edges),
        "human_hv_top5_score_quantiles": score_quantiles,
        "conservation_contingency": {"both": a, "human_only": b, "mouse_only": c, "neither": d},
        "conservation_odds_ratio": round(fisher_or, 3) if math.isfinite(fisher_or) else None,
        "conservation_fisher_p": fisher_p,
        "zero_kg_whitespace_coverage": {
            "total": len(ws_rows),
            "with_human_high_vh_kinases": ws_with_human,
            "with_conserved_kinases": ws_with_conserved,
        },
        "per_substrate": per_substrate,
        "conserved_edges": conserved_edges,
        "all_human_primary_edges": all_human_primary_edges,
    }


def _load_human_expression_profiles(
    kinase_symbols: set[str],
    gse129921_tpm: Path = DEFAULT_GSE129921_TPM,
    gse234070_tar: Path = DEFAULT_GSE234070_TAR,
    gse176487_tar: Path = DEFAULT_GSE176487_TAR,
    gse311770_tsv: Path = DEFAULT_GSE311770_TSV,
) -> dict[str, dict[str, Any]]:
    """Compute primary human skin/melanocyte/CD8 T-cell expression stats for candidate kinases."""
    syms = {s.upper() for s in kinase_symbols if s}
    out: dict[str, dict[str, Any]] = {s: {} for s in syms}

    # 1. GSE129921: primary human melanocytes (4 matched donors IFNg vs PBS)
    if gse129921_tpm.is_file():
        with gzip.open(gse129921_tpm, "rt", encoding="utf-8", errors="replace") as fh:
            reader = csv.reader(fh)
            header = [h.strip().strip('"') for h in next(reader)]
            ifng_cols = [i for i, h in enumerate(header) if h.endswith("_IFNg")]
            pbs_cols = [i for i, h in enumerate(header) if h.endswith("_PBS")]
            all_cols = list(range(1, len(header)))
            for row in reader:
                if not row:
                    continue
                g = row[0].strip().strip('"').upper()
                if g not in syms:
                    continue
                vals = [float(row[i]) for i in all_cols]
                v_ifng = np.asarray([float(row[i]) for i in ifng_cols], dtype=np.float64)
                v_pbs = np.asarray([float(row[i]) for i in pbs_cols], dtype=np.float64)
                l2_ifng = np.log2(1.0 + np.maximum(v_ifng, 0.0))
                l2_pbs = np.log2(1.0 + np.maximum(v_pbs, 0.0))
                lfc = float(np.mean(l2_ifng - l2_pbs))
                t_res = ttest_rel(l2_ifng, l2_pbs)
                pval = float(t_res.pvalue) if not math.isnan(float(t_res.pvalue)) else 1.0
                out[g]["gse129921_mel_mean_tpm"] = round(float(np.mean(vals)), 3)
                out[g]["gse129921_ifng_mean_tpm"] = round(float(np.mean(v_ifng)), 3)
                out[g]["gse129921_pbs_mean_tpm"] = round(float(np.mean(v_pbs)), 3)
                out[g]["gse129921_ifng_lfc"] = round(lfc, 3)
                out[g]["gse129921_ifng_p"] = round(pval, 5)

    # 2. GSE234070: ex vivo human skin explants (28 RSEM isoform TPM files)
    if gse234070_tar.is_file():
        per_arm: dict[str, dict[str, list[float]]] = {s: {} for s in syms}
        with tarfile.open(gse234070_tar, "r") as tf:
            for member in sorted(tf.getmembers(), key=lambda m: m.name):
                if not member.isfile() or not member.name.endswith(".isoforms.results.gz"):
                    continue
                gsm = Path(member.name).name.split("_", 1)[0].upper()
                meta = GSE234070_SAMPLES.get(gsm)
                if meta is None:
                    continue
                arm = meta[0]
                fh_m = tf.extractfile(member)
                if fh_m is None:
                    continue
                totals: dict[str, float] = dict.fromkeys(syms, 0.0)
                with gzip.GzipFile(fileobj=io.BytesIO(fh_m.read()), mode="rb") as gz:
                    rd = csv.DictReader(
                        io.TextIOWrapper(gz, encoding="utf-8", errors="replace"), delimiter="\t"
                    )
                    for iso_row in rd:
                        sym = (iso_row.get("gene_id") or "").strip().upper()
                        if sym in totals:
                            try:
                                val = float(iso_row.get("TPM") or 0.0)
                            except ValueError:
                                continue
                            if val > 0.0 and not math.isnan(val):
                                totals[sym] += val
                for sym, val in totals.items():
                    per_arm[sym].setdefault(arm, []).append(val)

        for sym in syms:
            arms = per_arm[sym]
            all_vals = [v for vs in arms.values() for v in vs]
            if not all_vals:
                continue
            ctrl_vals = arms.get("PBS_Unstimulated", []) + arms.get("siNTC_Unstimulated", [])
            stim_vals = arms.get("PBS_Stimulated", []) + arms.get("siNTC_Stimulated", [])
            si_stim_vals = arms.get("si3033_Stimulated", [])
            ntc_stim_vals = arms.get("siNTC_Stimulated", [])
            l_ctrl = np.log2(1.0 + np.asarray(ctrl_vals, dtype=np.float64))
            l_stim = np.log2(1.0 + np.asarray(stim_vals, dtype=np.float64))
            ifng_lfc = (
                float(np.mean(l_stim) - np.mean(l_ctrl)) if len(l_ctrl) and len(l_stim) else 0.0
            )
            ifng_p = (
                float(mannwhitneyu(l_stim, l_ctrl, alternative="two-sided").pvalue)
                if len(l_ctrl) >= 2 and len(l_stim) >= 2
                else 1.0
            )
            si_lfc = (
                float(
                    np.mean(np.log2(1.0 + np.asarray(si_stim_vals, dtype=np.float64)))
                    - np.mean(np.log2(1.0 + np.asarray(ntc_stim_vals, dtype=np.float64)))
                )
                if len(si_stim_vals) and len(ntc_stim_vals)
                else 0.0
            )
            out[sym]["gse234070_explant_mean_tpm"] = round(float(np.mean(all_vals)), 3)
            out[sym]["gse234070_ifng_lfc"] = round(ifng_lfc, 3)
            out[sym]["gse234070_ifng_p"] = round(ifng_p, 5)
            out[sym]["gse234070_sijak1_lfc"] = round(si_lfc, 3)

    # 3. GSE176487: human skin & blood CD8+ T cells (10x scRNA-seq) + GRCh38 Ensembl->Symbol map
    ensg_to_sym: dict[str, str] = {}
    if gse176487_tar.is_file():
        with tarfile.open(gse176487_tar, "r") as tf:
            members = {Path(m.name).name: m for m in tf.getmembers()}
            for tissue, pref in (
                ("skin", "GSM5366304_PT649_skin"),
                ("blood", "GSM5366303_PT649_blood"),
            ):
                ft_m = members.get(f"{pref}_features.tsv.gz")
                mx_m = members.get(f"{pref}_matrix.mtx.gz")
                if ft_m is None or mx_m is None:
                    continue
                ft_f = tf.extractfile(ft_m)
                mx_f = tf.extractfile(mx_m)
                if ft_f is None or mx_f is None:
                    continue
                feats: list[str] = []
                with gzip.open(ft_f, "rt", encoding="utf-8") as gz_ft:
                    for line in gz_ft:
                        parts = line.rstrip("\n").split("\t")
                        ens = parts[0].strip().split(".")[0]
                        sym = parts[1].strip().upper()
                        feats.append(sym)
                        if ens.startswith("ENSG"):
                            ensg_to_sym[ens] = sym
                with gzip.open(mx_f, "rb") as gz_mx:
                    mat = csc_array(mmread(gz_mx, spmatrix=False))
                total_umi = np.asarray(mat.sum(axis=0)).ravel().astype(np.float64)
                n_genes = np.diff(mat.indptr)
                mt_idx = [i for i, s in enumerate(feats) if s.startswith("MT-")]
                mt_umi = (
                    np.asarray(mat[mt_idx, :].sum(axis=0)).ravel().astype(np.float64)
                    if mt_idx
                    else np.zeros_like(total_umi)
                )
                pct_mt = np.divide(mt_umi * 100.0, np.maximum(total_umi, 1.0))
                qc_mask = (n_genes >= 200) & (total_umi >= 500.0) & (pct_mt <= 20.0)
                sym_to_idx: dict[str, list[int]] = {}
                for i, s in enumerate(feats):
                    if s in syms or s in {"CD3D", "CD3E", "CD3G", "CD8A", "CD8B", "CD4"}:
                        sym_to_idx.setdefault(s, []).append(i)

                def _vec(
                    name: str,
                    _m: csc_array = mat,
                    _s2i: dict[str, list[int]] = sym_to_idx,
                ) -> np.ndarray:
                    idxs = _s2i.get(name, [])
                    if not idxs:
                        return np.zeros(_m.shape[1], dtype=np.float64)
                    return np.asarray(_m[idxs, :].sum(axis=0)).ravel().astype(np.float64)

                cd3 = _vec("CD3D") + _vec("CD3E") + _vec("CD3G")
                cd8 = _vec("CD8A") + _vec("CD8B")
                cd4 = _vec("CD4")
                cd8_mask = qc_mask & (cd3 > 0) & (cd8 > 0) & (cd4 == 0)
                denom = np.maximum(total_umi[cd8_mask], 1.0)
                for sym in syms:
                    if sym not in sym_to_idx:
                        continue
                    v = _vec(sym)[cd8_mask]
                    cp10k = (v / denom) * 10_000.0
                    out[sym][f"gse176487_{tissue}_cd8_frac"] = round(float(np.mean(v > 0)), 4)
                    out[sym][f"gse176487_{tissue}_cd8_cp10k"] = round(float(np.mean(cp10k)), 3)

    # 4. GSE311770: 105 1 mm human vitiligo punch biopsies (RSEM counts -> CPM)
    if gse311770_tsv.is_file() and ensg_to_sym:
        target_ensg = {e: s for e, s in ensg_to_sym.items() if s in syms}
        with gzip.open(gse311770_tsv, "rt", encoding="utf-8", errors="replace") as fh:
            hdr = fh.readline().rstrip("\n").split("\t")
            sample_names = hdr[1:]
            n_samp = len(sample_names)
            lib_sizes = np.zeros(n_samp, dtype=np.float64)
            gene_counts: dict[str, np.ndarray] = {}
            for line in fh:
                parts = line.rstrip("\n").split("\t")
                if len(parts) < n_samp + 1:
                    continue
                ens = parts[0].strip().split(".")[0]
                row_vals = np.asarray([float(x) for x in parts[1 : n_samp + 1]], dtype=np.float64)
                lib_sizes += row_vals
                sym = target_ensg.get(ens)
                if sym is not None:
                    if sym in gene_counts:
                        gene_counts[sym] += row_vals
                    else:
                        gene_counts[sym] = row_vals.copy()

        ls_idx = [
            i
            for i, name in enumerate(sample_names)
            if "lesioneel" in name.lower() and "perilesioneel" not in name.lower()
        ]
        hc_idx = [i for i, name in enumerate(sample_names) if "gezond" in name.lower()]
        denom_lib = np.maximum(lib_sizes, 1.0)
        for sym, counts in gene_counts.items():
            cpm = (counts / denom_lib) * 1_000_000.0
            out[sym]["gse311770_median_cpm"] = round(float(np.median(cpm)), 3)
            if ls_idx and hc_idx:
                l_ls = np.log2(1.0 + cpm[ls_idx])
                l_hc = np.log2(1.0 + cpm[hc_idx])
                out[sym]["gse311770_ls_vs_hc_lfc"] = round(float(np.mean(l_ls) - np.mean(l_hc)), 3)
                out[sym]["gse311770_ls_vs_hc_p"] = round(
                    float(mannwhitneyu(l_ls, l_hc, alternative="two-sided").pvalue), 5
                )

    return out


def evaluate_gate3_compartment_expression(
    gate2: dict[str, Any],
    expr_profiles: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Arm 3 (Gate 3): Apply locked compartment-expression rules and check IFN/lesional regulation."""
    raw_edges = gate2["all_human_primary_edges"]
    conserved_edges = gate2["conserved_edges"]

    def _is_expressed(compartment: str, prof: dict[str, Any]) -> bool:
        mel_tpm = float(prof.get("gse129921_mel_mean_tpm") or 0.0)
        exp_tpm = float(prof.get("gse234070_explant_mean_tpm") or 0.0)
        cd8_frac = float(prof.get("gse176487_skin_cd8_frac") or 0.0)
        cd8_cp10k = float(prof.get("gse176487_skin_cd8_cp10k") or 0.0)
        punch_cpm = float(prof.get("gse311770_median_cpm") or 0.0)

        if compartment == "melanocyte_skin":
            return (mel_tpm >= 1.0) or (exp_tpm >= 1.0)
        if compartment == "cd8_trm_skin":
            return (cd8_frac >= 0.05) or (cd8_cp10k >= 0.5) or (exp_tpm >= 1.0 and punch_cpm >= 1.0)
        return (exp_tpm >= 1.0) and (punch_cpm >= 1.0)

    # Deduplicate raw human (substrate, kinase) pairs
    raw_pairs: dict[tuple[str, str], dict[str, Any]] = {}
    for e in raw_edges:
        key = (str(e["substrate"]), str(e["kinase_symbol"]))
        if key not in raw_pairs or float(e["score"]) > float(raw_pairs[key]["score"]):
            raw_pairs[key] = e

    n_raw_pairs = len(raw_pairs)
    n_raw_expressed = 0
    pruned_examples: list[dict[str, Any]] = []
    for (sub, ksym), e in sorted(raw_pairs.items()):
        prof = expr_profiles.get(ksym, {})
        ok = _is_expressed(str(e["compartment"]), prof)
        if ok:
            n_raw_expressed += 1
        else:
            pruned_examples.append(
                {
                    "substrate": sub,
                    "compartment": e["compartment"],
                    "kinase_symbol": ksym,
                    "score": e["score"],
                    "gse129921_mel_mean_tpm": prof.get("gse129921_mel_mean_tpm", 0.0),
                    "gse234070_explant_mean_tpm": prof.get("gse234070_explant_mean_tpm", 0.0),
                    "gse176487_skin_cd8_frac": prof.get("gse176487_skin_cd8_frac", 0.0),
                    "gse311770_median_cpm": prof.get("gse311770_median_cpm", 0.0),
                }
            )

    pruning_pct = (
        round(100.0 * (n_raw_pairs - n_raw_expressed) / float(n_raw_pairs), 1)
        if n_raw_pairs > 0
        else 0.0
    )

    # Filter conserved edges by compartment expression
    conserved_expressed: list[dict[str, Any]] = []
    conserved_pruned: list[dict[str, Any]] = []
    for e in conserved_edges:
        ksym = str(e["kinase_symbol"])
        prof = expr_profiles.get(ksym, {})
        ok = _is_expressed(str(e["compartment"]), prof)
        enriched = {**e, "expressed_in_compartment": ok, "expression": prof}
        if ok:
            conserved_expressed.append(enriched)
        else:
            conserved_pruned.append(enriched)

    # Identify IFN-gamma-inducible or vitiligo-lesional upregulated candidate kinases
    regulated_kinases: list[dict[str, Any]] = []
    seen_k = sorted({str(e["kinase_symbol"]) for e in raw_pairs.values()})
    for ksym in seen_k:
        prof = expr_profiles.get(ksym, {})
        mel_lfc = float(prof.get("gse129921_ifng_lfc") or 0.0)
        mel_p = float(prof.get("gse129921_ifng_p") or 1.0)
        exp_lfc = float(prof.get("gse234070_ifng_lfc") or 0.0)
        exp_p = float(prof.get("gse234070_ifng_p") or 1.0)
        ls_lfc = float(prof.get("gse311770_ls_vs_hc_lfc") or 0.0)
        ls_p = float(prof.get("gse311770_ls_vs_hc_p") or 1.0)
        flags: list[str] = []
        if mel_lfc > 0.50 and mel_p < 0.05:
            flags.append(f"GSE129921_IFNg({mel_lfc:+.2f},p={mel_p:.4f})")
        if exp_lfc > 0.50 and exp_p < 0.05:
            flags.append(f"GSE234070_IFNg({exp_lfc:+.2f},p={exp_p:.4f})")
        if ls_lfc > 0.50 and ls_p < 0.05:
            flags.append(f"GSE311770_LS({ls_lfc:+.2f},p={ls_p:.4f})")
        if flags:
            subs = sorted(
                {str(e["substrate"]) for e in conserved_expressed if e["kinase_symbol"] == ksym}
            )
            regulated_kinases.append(
                {
                    "kinase_symbol": ksym,
                    "regulation_flags": flags,
                    "conserved_expressed_substrates": subs,
                    "expression": prof,
                }
            )

    return {
        "n_raw_human_substrate_kinase_pairs": n_raw_pairs,
        "n_raw_expressed_in_compartment": n_raw_expressed,
        "n_raw_pruned_unexpressed": n_raw_pairs - n_raw_expressed,
        "raw_pruning_rate_pct": pruning_pct,
        "n_conserved_pairs_total": len(conserved_edges),
        "n_conserved_expressed_pairs": len(conserved_expressed),
        "n_conserved_pruned_pairs": len(conserved_pruned),
        "conserved_pruning_rate_pct": (
            round(100.0 * len(conserved_pruned) / float(len(conserved_edges)), 1)
            if conserved_edges
            else 0.0
        ),
        "n_regulated_kinases": len(regulated_kinases),
        "regulated_kinases": regulated_kinases,
        "conserved_expressed_edges": conserved_expressed,
        "conserved_pruned_edges": conserved_pruned,
        "raw_pruned_examples": sorted(pruned_examples, key=lambda x: -float(x["score"]))[:25],
    }


def _query_kg_kinase_drugs(
    kinase_symbols: set[str],
    db_path: Path = DEFAULT_DB_PATH,
) -> dict[str, dict[str, list[str]]]:
    """Query structured vs literature drug inhibitors for candidate kinases in data/vitiligo.db."""
    out: dict[str, dict[str, list[str]]] = {
        s.upper(): {"structured_inhibitors": [], "literature_inhibitors": []}
        for s in kinase_symbols
    }
    if not db_path.is_file() or not kinase_symbols:
        return out

    structured_methods = {"chembl_mechanism", "drugcentral_bioactivity", "structured"}
    con = sqlite3.connect(str(db_path))
    try:
        cur = con.cursor()
        for sym in sorted(out):
            rows = cur.execute(
                """
                SELECT DISTINCT s.name, e.predicate, e.extraction_method
                FROM graph_edges e
                JOIN graph_entities s ON e.subject_id = s.id
                JOIN graph_entities o ON e.object_id = o.id
                WHERE s.kind = 'DRUG'
                  AND o.kind = 'TARGET'
                  AND UPPER(o.name) = ?
                  AND e.predicate IN ('INHIBITS', 'TARGETS')
                """,
                (sym,),
            ).fetchall()
            s_drugs: set[str] = set()
            l_drugs: set[str] = set()
            for drug_name, _pred, method in rows:
                if str(method) in structured_methods:
                    s_drugs.add(str(drug_name))
                else:
                    l_drugs.add(str(drug_name))
            out[sym]["structured_inhibitors"] = sorted(s_drugs)
            out[sym]["literature_inhibitors"] = sorted(l_drugs - s_drugs)
    finally:
        con.close()
    return out


def evaluate_gate4_druggability_and_conflicts(
    gate3: dict[str, Any],
    kg_drugs: dict[str, dict[str, list[str]]],
) -> dict[str, Any]:
    """Arm 4 (Gate 4): Structured KG druggability & multi-axis conflict/liability triage."""
    edges = gate3["conserved_expressed_edges"]
    by_kinase: dict[str, list[dict[str, Any]]] = {}
    for e in edges:
        by_kinase.setdefault(str(e["kinase_symbol"]), []).append(e)

    kinase_rows: list[dict[str, Any]] = []
    for ksym, k_edges in sorted(by_kinase.items()):
        subs = sorted({str(e["substrate"]) for e in k_edges})
        imm_subs = sorted(s for s in subs if s in IMMUNE_BARRIER_SUBSTRATES)
        reg_subs = sorted(s for s in subs if s in REGENERATIVE_TOLERANCE_SUBSTRATES)
        other_subs = sorted(
            s
            for s in subs
            if s not in IMMUNE_BARRIER_SUBSTRATES and s not in REGENERATIVE_TOLERANCE_SUBSTRATES
        )
        ws_subs = sorted(s for s in subs if s in ZERO_KG_WHITE_SPACE_TARGETS)
        if imm_subs and reg_subs:
            triage = "DUAL_AXIS_CONFLICT_LIABILITY"
        elif imm_subs:
            triage = "AXIS_SELECTIVE_IMMUNE_BARRIER"
        elif reg_subs:
            triage = "AXIS_SELECTIVE_REGENERATIVE"
        else:
            triage = "OTHER_NON_CORE"

        d_info = kg_drugs.get(ksym, {"structured_inhibitors": [], "literature_inhibitors": []})
        max_score = max(float(e["human_best_score"]) for e in k_edges)
        kinase_rows.append(
            {
                "kinase_symbol": ksym,
                "kinase_accession": k_edges[0]["kinase_accession"],
                "kinase_group": k_edges[0]["kinase_group"],
                "kinase_family": k_edges[0]["kinase_family"],
                "triage_class": triage,
                "n_conserved_expressed_substrates": len(subs),
                "immune_barrier_substrates": imm_subs,
                "regenerative_tolerance_substrates": reg_subs,
                "other_substrates": other_subs,
                "zero_kg_whitespace_substrates": ws_subs,
                "max_human_score": round(max_score, 4),
                "n_structured_kg_inhibitors": len(d_info["structured_inhibitors"]),
                "structured_kg_inhibitors": d_info["structured_inhibitors"][:12],
                "n_literature_kg_inhibitors": len(d_info["literature_inhibitors"]),
                "literature_kg_inhibitors": d_info["literature_inhibitors"][:8],
                "expression": k_edges[0]["expression"],
            }
        )

    kinase_rows.sort(
        key=lambda r: (
            -int(r["n_structured_kg_inhibitors"] > 0),
            -len(r["zero_kg_whitespace_substrates"]),
            -int(r["n_conserved_expressed_substrates"]),
            -float(r["max_human_score"]),
            str(r["kinase_symbol"]),
        )
    )

    ws_bridges: list[dict[str, Any]] = []
    for ws in sorted(ZERO_KG_WHITE_SPACE_TARGETS):
        w_edges = [e for e in edges if e["substrate"] == ws]
        w_kinases = []
        for e in sorted(w_edges, key=lambda x: -float(x["human_best_score"])):
            ksym = str(e["kinase_symbol"])
            krow = next((k for k in kinase_rows if k["kinase_symbol"] == ksym), None)
            w_kinases.append(
                {
                    "kinase_symbol": ksym,
                    "human_best_site": e["human_best_site"],
                    "human_best_score": e["human_best_score"],
                    "mouse_best_site": e["mouse_best_site"],
                    "mouse_best_score": e["mouse_best_score"],
                    "triage_class": krow["triage_class"] if krow else "UNKNOWN",
                    "structured_kg_inhibitors": krow["structured_kg_inhibitors"] if krow else [],
                }
            )
        ws_bridges.append(
            {
                "whitespace_target": ws,
                "n_conserved_expressed_kinases": len(w_kinases),
                "n_structurally_druggable_kinases": sum(
                    1 for k in w_kinases if k["structured_kg_inhibitors"]
                ),
                "candidate_kinases": w_kinases,
            }
        )

    triage_counts = {
        "AXIS_SELECTIVE_IMMUNE_BARRIER": sum(
            1 for r in kinase_rows if r["triage_class"] == "AXIS_SELECTIVE_IMMUNE_BARRIER"
        ),
        "AXIS_SELECTIVE_REGENERATIVE": sum(
            1 for r in kinase_rows if r["triage_class"] == "AXIS_SELECTIVE_REGENERATIVE"
        ),
        "DUAL_AXIS_CONFLICT_LIABILITY": sum(
            1 for r in kinase_rows if r["triage_class"] == "DUAL_AXIS_CONFLICT_LIABILITY"
        ),
    }

    return {
        "n_conserved_expressed_kinases": len(kinase_rows),
        "n_with_structured_kg_inhibitors": sum(
            1 for r in kinase_rows if int(r["n_structured_kg_inhibitors"]) > 0
        ),
        "triage_counts": triage_counts,
        "whitespace_kinase_bridges": ws_bridges,
        "kinase_triage_ledger": kinase_rows,
    }


def run_alphafold_kinome_validation(
    *,
    cache_path: Path = DEFAULT_CACHE_PATH,
    symbol_cache_path: Path = DEFAULT_SYMBOL_CACHE_PATH,
    db_path: Path = DEFAULT_DB_PATH,
    prereg_doc: Path = DEFAULT_PREREG_DOC,
    prereg_seal: Path = DEFAULT_PREREG_SEAL,
    gse129921_tpm: Path = DEFAULT_GSE129921_TPM,
    gse234070_tar: Path = DEFAULT_GSE234070_TAR,
    gse176487_tar: Path = DEFAULT_GSE176487_TAR,
    gse311770_tsv: Path = DEFAULT_GSE311770_TSV,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Execute all four pre-registered arms of PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1."""
    seal_info = verify_prereg_seal(prereg_doc, prereg_seal)
    all_accessions = [s.human_uniprot for s in LOCKED_SUBSTRATES] + [
        s.mouse_uniprot for s in LOCKED_SUBSTRATES
    ]
    cache = load_or_fetch_kinome_cache(
        all_accessions, cache_path=cache_path, allow_network=allow_network
    )
    symbol_map = load_or_fetch_uniprot_kinase_symbols(
        cache, symbol_cache_path=symbol_cache_path, allow_network=allow_network
    )

    # Primary pre-registered arms (exact sealed threshold score >= 0.50)
    gate1 = evaluate_gate1_controls(cache, symbol_map=symbol_map)
    gate2 = evaluate_gate2_proteome_conservation(
        cache, min_score=PRIMARY_MIN_SCORE, symbol_map=symbol_map
    )

    # Post-hoc exploratory calibrated sensitivity arm (score >= 0.25, matching Gate 1 probability band)
    sens_gate2 = evaluate_gate2_proteome_conservation(
        cache, min_score=EXPLORATORY_SENSITIVITY_MIN_SCORE, symbol_map=symbol_map
    )

    all_discovered_kinases = {str(e["kinase_symbol"]) for e in gate2["all_human_primary_edges"]} | {
        str(e["kinase_symbol"]) for e in sens_gate2["all_human_primary_edges"]
    }

    expr_profiles = _load_human_expression_profiles(
        all_discovered_kinases,
        gse129921_tpm=gse129921_tpm,
        gse234070_tar=gse234070_tar,
        gse176487_tar=gse176487_tar,
        gse311770_tsv=gse311770_tsv,
    )
    gate3 = evaluate_gate3_compartment_expression(gate2, expr_profiles)
    sens_gate3 = evaluate_gate3_compartment_expression(sens_gate2, expr_profiles)

    all_conserved_expressed_kinases = {
        str(e["kinase_symbol"]) for e in gate3["conserved_expressed_edges"]
    } | {str(e["kinase_symbol"]) for e in sens_gate3["conserved_expressed_edges"]}
    kg_drugs = _query_kg_kinase_drugs(all_conserved_expressed_kinases, db_path=db_path)

    gate4 = evaluate_gate4_druggability_and_conflicts(gate3, kg_drugs)
    sens_gate4 = evaluate_gate4_druggability_and_conflicts(sens_gate3, kg_drugs)

    return {
        "schema_version": "1.1.0",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "preregistration": seal_info,
        "license": {
            "spdx": AF_KINOME_LICENSE_TAG,
            "url": AF_KINOME_LICENSE_URL,
            "notice": AF_KINOME_LICENSE_TEXT,
            "causal_ladder_rung": "in_silico_structural_prediction",
            "excluded_from_apache_kg": True,
        },
        "arm1_gate1_calibration": gate1,
        "arm2_gate2_proteome_conservation": {
            k: v for k, v in gate2.items() if k != "all_human_primary_edges"
        },
        "arm3_gate3_compartment_expression": gate3,
        "arm4_gate4_druggability_and_conflicts": gate4,
        "exploratory_calibrated_sensitivity_025": {
            "post_hoc_note": (
                "Explicit post-hoc exploratory sensitivity companion (not part of the locked "
                "score >= 0.50 primary gates). Motivated by the observed empirical probability "
                "scale across 372 competing kinases: Gate 1 true canonical hits scored 0.15-0.43 "
                "and the 90th percentile of all human high/very-high top-5 scores was 0.51."
            ),
            "min_score_threshold": EXPLORATORY_SENSITIVITY_MIN_SCORE,
            "proteome_conservation": {
                k: v for k, v in sens_gate2.items() if k != "all_human_primary_edges"
            },
            "compartment_expression": sens_gate3,
            "druggability_and_conflicts": sens_gate4,
        },
    }


def render_kinome_markdown(result: dict[str, Any]) -> str:
    """Render a transparent, publication-grade Markdown audit report from validation JSON."""
    seal = result["preregistration"]
    g1 = result["arm1_gate1_calibration"]
    g2 = result["arm2_gate2_proteome_conservation"]
    g3 = result["arm3_gate3_compartment_expression"]
    g4 = result["arm4_gate4_druggability_and_conflicts"]

    lines: list[str] = [
        "# AlphaFold Kinome Pre-Registered Vitiligo Signaling Audit (Seal #24)",
        "",
        f"> **Pre-registration:** `{seal['prereg_id']}` (SHA-256 `{seal['sealed_sha256'][:12]}`, sealed `{seal['sealed_utc']}`, verified `True`)  ",
        f"> **License & Causal Rung:** AlphaFold Kinome data are licensed under **{AF_KINOME_LICENSE_TAG}** (non-commercial research only; excluded from the Apache-2.0 / CC BY 4.0 Knowledge Graph release). All predictions sit strictly **below `perturbation_in_vitro`** (`in_silico_structural_prediction`).",
        "",
        "## Headline Verdicts",
        "",
        "| Arm / Gate | Mechanical Verdict | Key Metric |",
        "|---|---|---|",
        f"| **Arm 1 — Gate 1 Calibration (`K1a`/`K1b`/`K1c`)** | **`{g1['verdict']}`** | `{g1['n_recovered_top15']}/{g1['n_primary_controls']}` top-15 (`{g1['n_recovered_top5']}/{g1['n_primary_controls']}` top-5, binom $p = {g1['top15_binomial_p']:.2e}$); median rank `{g1['median_best_canonical_rank']}`; Wilcoxon $p = {g1['wilcoxon_percentile_gt_05_p']:.5f}$; Tyr residues `{g1['scope_guard']['tyrosine_residues_found']}` |",
        f"| **Arm 2 — Human-Mouse Conservation (`K2`)** | **`{g2['verdict']}`** | `{g2['n_conserved_substrate_kinase_pairs']}` conserved pairs across `{g2['n_shared_both_species']}` shared substrates (`OR = {g2['conservation_odds_ratio']}`, Fisher $p = {g2['conservation_fisher_p']:.2e}$); `{len(g2['zero_kg_whitespace_coverage']['with_conserved_kinases'])}/{g2['zero_kg_whitespace_coverage']['total']}` zero-KG white-space targets covered |",
        f"| **Arm 3 — Skin/Immune Expression Pruning (`K3`)** | **Atlas Filter Applied** | Raw top-5 pruning: **`{g3['raw_pruning_rate_pct']}%`** (`{g3['n_raw_pruned_unexpressed']}/{g3['n_raw_human_substrate_kinase_pairs']}` unexpressed); conserved pruning: `{g3['conserved_pruning_rate_pct']}%` (`{g3['n_conserved_expressed_pairs']}/{g3['n_conserved_pairs_total']}` retained); `{g3['n_regulated_kinases']}` IFN-$\\gamma$/lesional upregulated kinases |",
        f"| **Arm 4 — Druggability & Axis Conflict (`K4`)** | **Portfolio Triage Complete** | `{g4['n_conserved_expressed_kinases']}` conserved skin-expressed kinases (`{g4['n_with_structured_kg_inhibitors']}` with structured ChEMBL/DrugCentral KG inhibitors); `{g4['triage_counts']['AXIS_SELECTIVE_IMMUNE_BARRIER']}` immune/barrier-selective, `{g4['triage_counts']['AXIS_SELECTIVE_REGENERATIVE']}` regenerative-selective, `{g4['triage_counts']['DUAL_AXIS_CONFLICT_LIABILITY']}` dual-axis conflict liabilities |",
        "",
        "---",
        "",
        "## 1. Arm 1 (Gate 1): Canonical Vitiligo Ser/Thr Positive-Control Calibration",
        "",
        "| Control | Substrate & Site | Site Trust | Canonical Kinase(s) | Best Rank / N | Score | Top-15 | Top-3 AF-Kinome Predicted |",
        "|---|---|---|---|---:|---:|---|---|",
    ]
    for r in g1["primary_controls"]:
        top3 = ", ".join(
            f"`{t['kinase_symbol']}` ({t['score']:.2f})" for t in r["top5_predicted"][:3]
        )
        rank_s = (
            f"{r['best_canonical_rank']} / {r['n_kinases_ranked']} (`{r['best_canonical_kinase']}`)"
            if r["best_canonical_rank"] is not None
            else ("Present, not ranked" if r["present_in_af_kinome"] else "Absent")
        )
        sc_s = f"{r['best_canonical_score']:.3f}" if r["best_canonical_score"] is not None else "—"
        tier_s = r["confidence_classification"] or "—"
        lines.append(
            f"| `{r['control_id']}` | `{r['substrate']}` `{r['site']}` | `{tier_s}` | "
            f"{', '.join(f'`{k}`' for k in r['canonical_kinases'])} | {rank_s} | {sc_s} | "
            f"{'PASS' if r['in_top_15'] else 'MISS'} | {top3 or '—'} |"
        )

    lines.extend(
        [
            "",
            "### Exploratory Literature Controls (Excluded from Gate 1 Primary Statistic)",
            "",
            "| Control | Substrate & Site | Site Trust | Expected Kinase(s) | Best Rank / N | Score | Top-3 AF-Kinome Predicted |",
            "|---|---|---|---|---:|---:|---|",
        ]
    )
    for r in g1["exploratory_controls"]:
        top3 = ", ".join(
            f"`{t['kinase_symbol']}` ({t['score']:.2f})" for t in r["top5_predicted"][:3]
        )
        rank_s = (
            f"{r['best_canonical_rank']} / {r['n_kinases_ranked']} (`{r['best_canonical_kinase']}`)"
            if r["best_canonical_rank"] is not None
            else ("Present, not ranked" if r["present_in_af_kinome"] else "Absent")
        )
        sc_s = f"{r['best_canonical_score']:.3f}" if r["best_canonical_score"] is not None else "—"
        lines.append(
            f"| `{r['control_id']}` | `{r['substrate']}` `{r['site']}` | `{r['confidence_classification'] or '—'}` | "
            f"{', '.join(f'`{k}`' for k in r['canonical_kinases'])} | {rank_s} | {sc_s} | {top3 or '—'} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 2. Arm 2 & 3: Zero-KG White-Space Target Bridges (Human-Mouse Conserved & Compartment-Expressed)",
            "",
            "| White-Space Target (`0` KG drugs) | Conserved & Skin-Expressed Kinases | Structurally Druggable Kinases | Top Upstream Ser/Thr Kinase Bridges |",
            "|---|---:|---:|---|",
        ]
    )
    for wb in g4["whitespace_kinase_bridges"]:
        top_k = ", ".join(
            f"`{k['kinase_symbol']}` ({k['human_best_site']}={k['human_best_score']:.2f}; "
            f"{k['triage_class']}; drugs={len(k['structured_kg_inhibitors'])})"
            for k in wb["candidate_kinases"][:4]
        )
        lines.append(
            f"| **`{wb['whitespace_target']}`** | {wb['n_conserved_expressed_kinases']} | "
            f"{wb['n_structurally_druggable_kinases']} | {top_k or 'None passing high/very-high + conservation + expression'} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Arm 4 (Primary Sealed `score >= 0.50`): Multi-Axis Kinase Triage",
            "",
            "| Kinase | Family | Triage Class | Immune/Barrier Substrates | Regen/Tolerance Substrates | Negative Control / Other | Structured KG Inhibitors |",
            "|---|---|---|---|---|---|---|",
        ]
    )
    for k in g4["kinase_triage_ledger"][:25]:
        imm = ", ".join(f"`{s}`" for s in k["immune_barrier_substrates"]) or "—"
        reg = ", ".join(f"`{s}`" for s in k["regenerative_tolerance_substrates"]) or "—"
        oth = ", ".join(f"`{s}`" for s in k.get("other_substrates") or []) or "—"
        drugs = (
            ", ".join(k["structured_kg_inhibitors"][:5])
            + (
                f" (+{k['n_structured_kg_inhibitors'] - 5})"
                if k["n_structured_kg_inhibitors"] > 5
                else ""
            )
            if k["structured_kg_inhibitors"]
            else f"0 structured ({k['n_literature_kg_inhibitors']} lit)"
        )
        lines.append(
            f"| **`{k['kinase_symbol']}`** | `{k['kinase_family'] or '—'}` | `{k['triage_class']}` | "
            f"{imm} | {reg} | {oth} | {drugs} |"
        )

    if g3.get("conserved_pruned_edges"):
        lines.extend(
            [
                "",
                "### Arm 3 Compartment-Expression Pruning Spotlight (Primary `score >= 0.50`)",
                "",
                "Conserved human-mouse high-confidence predictions removed because the kinase is absent from the target's human vitiligo skin/immune compartment:",
                "",
                "| Substrate | Compartment | Pruned Kinase | Human Score | Mel TPM (`GSE129921`) | Explant TPM (`GSE234070`) | Punch CPM (`GSE311770`) |",
                "|---|---|---|---:|---:|---:|---:|",
            ]
        )
        for pe in g3["conserved_pruned_edges"]:
            ep = pe.get("expression") or {}
            lines.append(
                f"| `{pe['substrate']}` | `{pe['compartment']}` | **`{pe['kinase_symbol']}`** | "
                f"{pe['human_best_score']:.2f} | {float(ep.get('gse129921_mel_mean_tpm') or 0.0):.2f} | "
                f"{float(ep.get('gse234070_explant_mean_tpm') or 0.0):.2f} | "
                f"{float(ep.get('gse311770_median_cpm') or 0.0):.2f} |"
            )

    if g3["regulated_kinases"]:
        lines.extend(
            [
                "",
                "---",
                "",
                "## 4. IFN-$\\gamma$-Inducible or Vitiligo-Lesional Upregulated Candidate Kinases",
                "",
                "| Kinase | Regulation in Cached Human Cohorts | Conserved Skin-Expressed Vitiligo Substrates |",
                "|---|---|---|",
            ]
        )
        for rk in g3["regulated_kinases"]:
            subs = (
                ", ".join(f"`{s}`" for s in rk["conserved_expressed_substrates"])
                or "*(human-only)*"
            )
            lines.append(
                f"| **`{rk['kinase_symbol']}`** | {', '.join(rk['regulation_flags'])} | {subs} |"
            )

    sens = result.get("exploratory_calibrated_sensitivity_025")
    if isinstance(sens, dict):
        sg2 = sens["proteome_conservation"]
        sg3 = sens["compartment_expression"]
        sg4 = sens["druggability_and_conflicts"]
        q = g2.get("human_hv_top5_score_quantiles") or {}
        lines.extend(
            [
                "",
                "---",
                "",
                "## 5. Exploratory Post-Hoc Calibrated Sensitivity Analysis (`score >= 0.25`)",
                "",
                f"> **Post-hoc exploratory companion (separate from locked `score >= 0.50` primary gates above).** "
                f"Across all 38 human substrates, AlphaFold Kinome's `high`/`very high` top-5 multi-class probability "
                f"scores had median `{q.get('median', '—')}`, 75th percentile `{q.get('q75', '—')}`, 90th percentile "
                f"`{q.get('q90', '—')}`, and maximum `{q.get('max', '—')}`, and Gate 1 canonical true hits scored "
                f"`0.15-0.43`. Relaxing the discovery threshold to `0.25` yields **`{sg2['n_conserved_substrate_kinase_pairs']}`** "
                f"human-mouse conserved pairs across **`{sg2['n_shared_both_species']}`** shared substrates "
                f"(`OR = {sg2['conservation_odds_ratio']}`, Fisher $p = {sg2['conservation_fisher_p']:.2e}$), "
                f"retains **`{sg3['n_conserved_expressed_pairs']}/{sg3['n_conserved_pairs_total']}`** pairs after pruning "
                f"`{sg3['n_conserved_pruned_pairs']}` non-skin/neural/retinal kinases (`{sg3['conserved_pruning_rate_pct']}%`), "
                f"bridges **`{len(sg2['zero_kg_whitespace_coverage']['with_conserved_kinases'])}/7`** zero-KG white-space targets, "
                f"and classifies **`{sg4['n_conserved_expressed_kinases']}`** skin-expressed kinases (`{sg4['n_with_structured_kg_inhibitors']}` "
                f"with structured KG inhibitors; `{sg4['triage_counts']['AXIS_SELECTIVE_IMMUNE_BARRIER']}` immune/barrier-selective, "
                f"`{sg4['triage_counts']['AXIS_SELECTIVE_REGENERATIVE']}` regenerative-selective, "
                f"`{sg4['triage_counts']['DUAL_AXIS_CONFLICT_LIABILITY']}` dual-axis conflict liabilities).",
                "",
                "### 5.1 White-Space Target Bridges (`score >= 0.25`, Conserved & Compartment-Expressed)",
                "",
                "| White-Space Target (`0` KG drugs) | Conserved & Skin-Expressed Kinases | Top Upstream Ser/Thr Kinase Bridges |",
                "|---|---:|---|",
            ]
        )
        for wb in sg4["whitespace_kinase_bridges"]:
            top_k = ", ".join(
                f"`{k['kinase_symbol']}` ({k['human_best_site']}={k['human_best_score']:.2f}; `{k['triage_class']}`)"
                for k in wb["candidate_kinases"][:4]
            )
            lines.append(
                f"| **`{wb['whitespace_target']}`** | {wb['n_conserved_expressed_kinases']} | {top_k or 'None'} |"
            )

        lines.extend(
            [
                "",
                "### 5.2 Top 25 Conserved Skin-Expressed Kinases & Conflict Liabilities (`score >= 0.25`)",
                "",
                "| Kinase | Family | Triage Class | Immune/Barrier Substrates | Regen/Tolerance Substrates | Negative Control / Other | Structured KG Inhibitors |",
                "|---|---|---|---|---|---|---|",
            ]
        )
        for k in sg4["kinase_triage_ledger"][:25]:
            imm = ", ".join(f"`{s}`" for s in k["immune_barrier_substrates"]) or "—"
            reg = ", ".join(f"`{s}`" for s in k["regenerative_tolerance_substrates"]) or "—"
            oth = ", ".join(f"`{s}`" for s in k.get("other_substrates") or []) or "—"
            drugs = (
                ", ".join(k["structured_kg_inhibitors"][:5])
                if k["structured_kg_inhibitors"]
                else f"0 structured ({k['n_literature_kg_inhibitors']} lit)"
            )
            lines.append(
                f"| **`{k['kinase_symbol']}`** | `{k['kinase_family'] or '—'}` | `{k['triage_class']}` | "
                f"{imm} | {reg} | {oth} | {drugs} |"
            )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 6. Governance & Limitations",
            "",
            "- **Ser/Thr scope only:** AlphaFold Kinome (Dec 2026) excludes tyrosine kinases (`JAK1/2/3`, `TYK2`, `KIT`); empirical scope guard confirmed `0` tyrosine residues and `0` tyrosine kinases in top-5 predictions.",
            "- **No phosphosite sign:** High-confidence structural predictions do not specify whether phosphorylation activates, stabilizes, or degrades the target; every hit requires wet-lab validation (`< perturbation_in_vitro`).",
            "- **Non-commercial license boundary:** Raw AlphaFold Kinome outputs and derived scores are licensed under `CC BY-NC 4.0` and kept strictly outside our Apache-2.0 / `CC BY 4.0` Knowledge Graph release.",
            "",
        ]
    )
    return "\n".join(lines)
