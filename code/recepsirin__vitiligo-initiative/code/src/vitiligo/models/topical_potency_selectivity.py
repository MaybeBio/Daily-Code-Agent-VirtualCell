"""Pre-registered topical permeation, ChEMBL 37 potency, KIT selectivity & skin-target audit (Seal #32).

Implements ``PREREG-TOPICAL-PERMEATION-POTENCY-KIT-SELECTIVITY-2026-V1`` (Apache-2.0 code &
analysis; ``ChEMBL 37`` biochemical data attributed under ``CC BY-SA 3.0``; ``Open Targets 26.09``
under ``CC0 1.0``; ``RDKit`` BSD-3-Clause; ``GEO`` public human skin datasets; strictly zero
``CC BY-NC 4.0`` AlphaFold Kinome and zero ``HAI-DEF`` EmbeddingGemma dependencies):

- **Arm 1 (Gate P1 — Dermatology Calibration & Potts-Guy Transdermal Permeation):** Benchmarks all
  29 Seal #31 ``Zero-Onc`` ``JAK1``-escape drugs against 10 FDA-approved clinical dermatology
  topical reference drugs (8 classic ``<= 500 Da`` creams/ointments + 2 ``> 800 Da`` calcineurin
  macrolide exceptions) using ``RDKit`` desalted descriptors and ``Potts-Guy (1992)`` ``log10 Kp``.
- **Arm 2 (Gate P2 — Quantitative ChEMBL 37 On-Target Human Potency):** Verifies nanomolar
  human single-protein biochemical potency (``median pChEMBL >= 7.0``) across all 19 small-molecule
  escape leads and transparently downgrades weak or unconfirmed leads.
- **Arm 3 (Gates P3a / P3b — Full-Proteome Biochemical KIT/EDNRB/MET/hERG Collision Guard):**
  Screens all 19 small molecules against the complete human single-protein ``ChEMBL 37`` proteome
  to validate MoA-flagged ``KIT`` positive controls, catch hidden biochemical ``KIT`` collisions
  missed by curated MoA tables, and prove ``0`` ``KIT``/``EDNRB``/``MET``/``JAK`` collisions across
  clean non-kinase GPCR/cytokine escape leads.
- **Arm 4 (Gate P4 — Human Lesion Border Target Expression & Melanocyte Direct-Exposure Safety):**
  Audits active-border expression (``GSE311770``, ``n=105``), ambient-purified single-cell
  melanocyte vs. immune localization (``GSE298871``, ``24,634`` QC cells), and ``JAK1``-siRNA
  persistence (``GSE234070``, ``n=28``) across all 6 actionable escape drug targets & partners.
- **Arm 5 (Gate P5 — Unified Apache-2.0 Assay-Ready Portfolio ``VAL-NICHE-2026-V1``):** Synthesizes
  permeation, potency, biochemical selectivity, melanocyte safety, and Seal #31 CT.gov safety into
  deterministic delivery tiers and ``10x`` ``IC50`` preclinical screening recommendations
  (strictly ``< perturbation_in_vitro``).
"""

from __future__ import annotations

import csv
import gzip
import hashlib
import io
import json
import math
import re
import tarfile
import time
import urllib.parse
import urllib.request
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
from scipy import stats
from scipy.io import mmread
from scipy.sparse import csc_array

from vitiligo.models.biopsy_deconvolution import (
    DEFAULT_GSE298871_TAR,
    LINEAGE_MODULE_PANELS,
    SIX_LINEAGES,
    classify_cells_dominant_ambient_purified,
)
from vitiligo.models.human_perturbation import (
    DEFAULT_GSE234070_TAR,
    GSE234070_SAMPLES,
)
from vitiligo.models.spatial_lr_niche import canonical_symbol
from vitiligo.models.trm_deconvolution import (
    GSE298871_SAMPLES,
    MIN_GENES_PER_CELL,
    MIN_UMI_PER_CELL,
)
from vitiligo.models.trm_validation import (
    COHORT_SPECS,
    classify_sample,
    load_cohort_expression,
    normalize_expression_values,
)
from vitiligo.sources.geo_files import DEFAULT_CACHE

PREREG_ID = "PREREG-TOPICAL-PERMEATION-POTENCY-KIT-SELECTIVITY-2026-V1"
ROOT = Path(__file__).resolve().parents[3]
DEFAULT_PREREG_DOC = ROOT / "docs" / "durability" / "topical-potency-selectivity-preregistration.md"
DEFAULT_PREREG_SEAL = ROOT / "forecasts" / "topical-potency-selectivity-preregistration.sha256"
DEFAULT_SEAL31_JSON = (
    ROOT / "docs" / "durability" / "data" / "human-genetics-druggability-validation.json"
)
DEFAULT_OUT_JSON = (
    ROOT / "docs" / "durability" / "data" / "topical-potency-selectivity-validation.json"
)
DEFAULT_OUT_MD = ROOT / "docs" / "durability" / "topical-potency-selectivity-result.md"
DEFAULT_CACHE_DIR = ROOT / "data" / "cache" / "seal32_topical_potency"

CHEMBL_API_BASE = "https://www.ebi.ac.uk/chembl/api/data"

# Locked FDA-approved clinical dermatology topical benchmarks (Section 2.2)
DERM_REFERENCE_SPECS: tuple[tuple[str, tuple[str, ...], str, str], ...] = (
    # (display_name, chembl_pref_name_candidates, ref_group, clinical_note)
    ("RUXOLITINIB", ("RUXOLITINIB",), "CLASSIC_TOPICAL_LE500", "FDA-approved vitiligo 1.5% cream"),
    ("DELGOCITINIB", ("DELGOCITINIB",), "CLASSIC_TOPICAL_LE500", "Topical pan-JAK cream/ointment"),
    (
        "CRISABOROLE",
        ("CRISABOROLE",),
        "CLASSIC_TOPICAL_LE500",
        "FDA-approved topical PDE4 ointment",
    ),
    ("ROFLUMILAST", ("ROFLUMILAST",), "CLASSIC_TOPICAL_LE500", "FDA-approved topical PDE4 cream"),
    (
        "TAPINAROF",
        ("TAPINAROF", "BENVITIMOD"),
        "CLASSIC_TOPICAL_LE500",
        "FDA-approved topical AhR cream",
    ),
    (
        "CLOBETASOL PROPIONATE",
        ("CLOBETASOL PROPIONATE",),
        "CLASSIC_TOPICAL_LE500",
        "High-potency topical steroid",
    ),
    ("TRETINOIN", ("TRETINOIN",), "CLASSIC_TOPICAL_LE500", "Topical retinoid cream/gel"),
    ("MINOXIDIL", ("MINOXIDIL",), "CLASSIC_TOPICAL_LE500", "Follicular topical vasodilator"),
    (
        "TACROLIMUS",
        ("TACROLIMUS",),
        "MACROLIDE_GT800_EXCEPTION",
        "Vitiligo 0.1% ointment (>800 Da)",
    ),
    (
        "PIMECROLIMUS",
        ("PIMECROLIMUS",),
        "MACROLIDE_GT800_EXCEPTION",
        "Topical calcineurin (>800 Da)",
    ),
)

TROPHIC_GUARD_GENES: tuple[str, ...] = ("KIT", "EDNRB", "MET")
SAFETY_COUNTER_GENES: tuple[str, ...] = ("KDR", "KCNH2", "JAK1", "JAK2", "JAK3", "TYK2")
ALL_COUNTER_GENES: tuple[str, ...] = TROPHIC_GUARD_GENES + SAFETY_COUNTER_GENES

ACTIONABLE_ESCAPE_TARGETS: tuple[str, ...] = ("MIF", "CCR5", "CXCR4", "CSF1R", "IFNG", "IL2RG")
ESCAPE_CIRCUIT_GENES: tuple[str, ...] = (
    "MIF",
    "CD74",
    "CCL5",
    "CCR5",
    "CXCL12",
    "CXCR4",
    "CSF1",
    "CSF1R",
    "IFNG",
    "IFNGR1",
    "IL2RG",
    "IL2RA",
)

# Historical non-approved Phase 3 clinical safety terminations documented transparently (Section 3.4)
KNOWN_CLINICAL_SAFETY_HALTS: dict[str, str] = {
    "APLAVIROC HYDROCHLORIDE": "PHASE3_HEPATOTOXICITY_HALT (GSK 2005 idiosyncratic severe hepatotoxicity)",
    "APLAVIROC": "PHASE3_HEPATOTOXICITY_HALT (GSK 2005 idiosyncratic severe hepatotoxicity)",
}

_FILTER_CATALOG_PAINS: Any = None
_FILTER_CATALOG_BRENK: Any = None


def _get_filter_catalogs() -> tuple[Any, Any]:
    from rdkit.Chem import FilterCatalog

    global _FILTER_CATALOG_PAINS, _FILTER_CATALOG_BRENK
    if _FILTER_CATALOG_PAINS is None:
        p_params = FilterCatalog.FilterCatalogParams()
        p_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.PAINS)
        _FILTER_CATALOG_PAINS = FilterCatalog.FilterCatalog(p_params)

        b_params = FilterCatalog.FilterCatalogParams()
        b_params.AddCatalog(FilterCatalog.FilterCatalogParams.FilterCatalogs.BRENK)
        _FILTER_CATALOG_BRENK = FilterCatalog.FilterCatalog(b_params)
    return _FILTER_CATALOG_PAINS, _FILTER_CATALOG_BRENK


def verify_prereg_seal(
    doc_path: Path = DEFAULT_PREREG_DOC,
    seal_path: Path = DEFAULT_PREREG_SEAL,
) -> dict[str, Any]:
    """Verify SHA-256 cryptographic seal of Seal #32 above ``## Amendments``."""
    text = doc_path.read_text(encoding="utf-8")
    parts = seal_path.read_text(encoding="utf-8").strip().split()
    expected = parts[0] if parts else ""
    sealed_at = parts[-1] if len(parts) >= 3 else "unknown"
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    return {
        "prereg_id": PREREG_ID,
        "seal_number": 32,
        "verified": actual == expected,
        "sha256": actual,
        "sha256_prefix": actual[:12],
        "sealed_at_utc": sealed_at,
        "doc_path": str(doc_path.relative_to(ROOT))
        if doc_path.is_relative_to(ROOT)
        else str(doc_path),
    }


def potts_guy_log10_kp_cm_h(mw: float, clogp: float) -> float:
    """Potts & Guy (1992, Pharm Res, PMID 1608900) stratum corneum log10 Kp (cm/h)."""
    return -2.72 + 0.71 * float(clogp) - 0.0061 * float(mw)


def desalt_smiles_largest_organic(smiles: str) -> str:
    """Return canonical SMILES of the largest organic fragment (stripping counter-ions/salts)."""
    from rdkit import Chem

    mol = Chem.MolFromSmiles(smiles)
    if mol is None:
        raise ValueError(f"Invalid SMILES: {smiles}")
    frags = Chem.GetMolFrags(mol, asMols=True, sanitizeFrags=True)
    if len(frags) == 1:
        return str(Chem.MolToSmiles(frags[0], canonical=True))

    def _score(m: Any) -> tuple[int, int]:
        has_c = int(any(a.GetAtomicNum() == 6 for a in m.GetAtoms()))
        return (has_c, int(m.GetNumHeavyAtoms()))

    best = max(frags, key=_score)
    return str(Chem.MolToSmiles(best, canonical=True))


def compute_rdkit_topical_descriptors(smiles: str) -> dict[str, Any]:
    """Compute desalted RDKit physicochemical descriptors, Potts-Guy log10 Kp, and PAINS/Brenk."""
    from rdkit import Chem
    from rdkit.Chem import QED, Crippen, Descriptors, Lipinski, rdMolDescriptors

    parent_smi = desalt_smiles_largest_organic(smiles)
    mol = Chem.MolFromSmiles(parent_smi)
    if mol is None:
        raise ValueError(f"Invalid desalted SMILES: {parent_smi}")

    mw = float(Descriptors.MolWt(mol))  # type: ignore[attr-defined]
    clogp = float(Crippen.MolLogP(mol))  # type: ignore[attr-defined]
    tpsa = float(rdMolDescriptors.CalcTPSA(mol))
    hbd = int(Lipinski.NumHDonors(mol))  # type: ignore[attr-defined]
    hba = int(Lipinski.NumHAcceptors(mol))  # type: ignore[attr-defined]
    rtb = int(rdMolDescriptors.CalcNumRotatableBonds(mol))
    qed_val = float(QED.qed(mol))  # type: ignore[no-untyped-call]
    log10_kp = potts_guy_log10_kp_cm_h(mw, clogp)

    pains_cat, brenk_cat = _get_filter_catalogs()
    pains_hits = sorted({m.GetDescription() for m in pains_cat.GetMatches(mol)})
    brenk_hits = sorted({m.GetDescription() for m in brenk_cat.GetMatches(mol)})

    return {
        "desalted_smiles": parent_smi,
        "mw": round(mw, 2),
        "clogp": round(clogp, 3),
        "tpsa": round(tpsa, 2),
        "hbd": hbd,
        "hba": hba,
        "rotatable_bonds": rtb,
        "qed": round(qed_val, 3),
        "potts_guy_log10_kp_cm_h": round(log10_kp, 3),
        "bos_meinardi_mw_le_500": bool(mw <= 500.0),
        "pains_alerts": pains_hits,
        "brenk_alerts": brenk_hits,
    }


def classify_topical_permeation(
    *,
    drug_type: str,
    descriptors: dict[str, Any] | None,
) -> str:
    """Deterministically classify delivery permeation tier per Section 3.3 of Seal #32."""
    if drug_type != "Small molecule" or descriptors is None:
        return "NON_PASSIVE_OR_MACROMOLECULE"

    mw = float(descriptors["mw"])
    clogp = float(descriptors["clogp"])
    tpsa = float(descriptors["tpsa"])
    hbd = int(descriptors["hbd"])
    log10_kp = float(descriptors["potts_guy_log10_kp_cm_h"])

    if mw <= 500.0 and tpsa <= 100.0 and 0.0 <= clogp <= 5.0 and hbd <= 5 and log10_kp >= -3.5:
        return "PASSIVE_TOPICAL_WINDOW"
    if mw <= 650.0 and tpsa <= 140.0 and log10_kp >= -4.5:
        return "BORDERLINE_ENHANCED_TOPICAL"
    return "NON_PASSIVE_OR_MACROMOLECULE"


def _chembl_get_json(url: str, *, retries: int = 3) -> dict[str, Any]:
    last_err: Exception | None = None
    for attempt in range(retries):
        try:
            req = urllib.request.Request(
                url,
                headers={"Accept": "application/json", "User-Agent": "vitiligo-initiative/1.5"},
            )
            with urllib.request.urlopen(req, timeout=35) as resp:
                return dict(json.loads(resp.read().decode("utf-8")))
        except Exception as exc:  # pragma: no cover - network retry guard
            last_err = exc
            time.sleep(0.6 * (attempt + 1))
    raise RuntimeError(f"ChEMBL REST GET failed after {retries} attempts: {url}: {last_err}")


def fetch_chembl37_molecules(
    leads: list[dict[str, Any]],
    *,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    use_cache: bool = True,
) -> dict[str, Any]:
    """Fetch ChEMBL 37 molecule records (including parent desalted forms) for 29 leads + 10 refs."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / "chembl37_molecules.json"
    if use_cache and cache_file.is_file():
        return dict(json.loads(cache_file.read_text(encoding="utf-8")))

    by_id: dict[str, dict[str, Any]] = {}
    ref_ids: dict[str, str] = {}

    # 1. Resolve 10 FDA-approved dermatology topical reference ChEMBL IDs by exact pref_name
    for disp_name, candidates, _grp, _note in DERM_REFERENCE_SPECS:
        found_obj: dict[str, Any] | None = None
        for cand in candidates:
            qs = urllib.parse.urlencode({"pref_name__iexact": cand, "limit": 5})
            resp = _chembl_get_json(f"{CHEMBL_API_BASE}/molecule.json?{qs}")
            mols = resp.get("molecules") or []
            if mols:
                # Prefer record with smiles and highest max_phase
                mols.sort(
                    key=lambda m: (
                        int(bool((m.get("molecule_structures") or {}).get("canonical_smiles"))),
                        float(m.get("max_phase") or 0.0),
                    ),
                    reverse=True,
                )
                found_obj = mols[0]
                break
            time.sleep(0.08)
        if found_obj is None:
            raise RuntimeError(f"Could not resolve ChEMBL reference molecule for {disp_name}")
        cid = str(found_obj["molecule_chembl_id"])
        ref_ids[disp_name] = cid
        by_id[cid] = found_obj

    # 2. Fetch all 29 Seal #31 leads in batches
    lead_ids = sorted({str(r["drug_id"]) for r in leads})
    for start in range(0, len(lead_ids), 15):
        chunk = lead_ids[start : start + 15]
        qs = urllib.parse.urlencode(
            {"molecule_chembl_id__in": ",".join(chunk), "limit": len(chunk) + 5}
        )
        resp = _chembl_get_json(f"{CHEMBL_API_BASE}/molecule.json?{qs}")
        for m in resp.get("molecules") or []:
            by_id[str(m["molecule_chembl_id"])] = m
        time.sleep(0.1)

    # 3. Fetch any parent molecules not yet present (e.g., APLAVIROC parent of APLAVIROC HYDROCHLORIDE)
    parent_missing = sorted(
        {
            str((m.get("molecule_hierarchy") or {}).get("parent_chembl_id") or "")
            for m in by_id.values()
            if (m.get("molecule_hierarchy") or {}).get("parent_chembl_id")
        }
        - set(by_id)
    )
    if parent_missing:
        qs = urllib.parse.urlencode(
            {"molecule_chembl_id__in": ",".join(parent_missing), "limit": len(parent_missing) + 5}
        )
        resp = _chembl_get_json(f"{CHEMBL_API_BASE}/molecule.json?{qs}")
        for m in resp.get("molecules") or []:
            by_id[str(m["molecule_chembl_id"])] = m

    payload = {"ref_ids": ref_ids, "molecules": by_id}
    cache_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def fetch_chembl37_human_activities_and_targets(
    small_mol_id_pairs: dict[str, list[str]],
    *,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    use_cache: bool = True,
) -> dict[str, Any]:
    """Fetch all Homo sapiens pChEMBL activities & SINGLE PROTEIN target metadata from ChEMBL 37."""
    cache_dir.mkdir(parents=True, exist_ok=True)
    cache_file = cache_dir / "chembl37_activities_and_targets.json"
    if use_cache and cache_file.is_file():
        return dict(json.loads(cache_file.read_text(encoding="utf-8")))

    activities_by_drug: dict[str, list[dict[str, Any]]] = {}
    all_target_ids: set[str] = set()

    for drug_name, cids in sorted(small_mol_id_pairs.items()):
        qs = urllib.parse.urlencode(
            {
                "molecule_chembl_id__in": ",".join(sorted(set(cids))),
                "pchembl_value__isnull": "false",
                "standard_relation": "=",
                "target_organism": "Homo sapiens",
                "limit": 1000,
            }
        )
        url: str | None = f"{CHEMBL_API_BASE}/activity.json?{qs}"
        rows_compact: list[dict[str, Any]] = []
        pages = 0
        while url and pages < 12:
            resp = _chembl_get_json(url)
            for act in resp.get("activities") or []:
                pval = act.get("pchembl_value")
                tcid = act.get("target_chembl_id")
                atype = act.get("assay_type")
                if pval is None or not tcid or atype not in ("B", "F"):
                    continue
                try:
                    pf = float(pval)
                except (TypeError, ValueError):
                    continue
                rows_compact.append(
                    {
                        "target_chembl_id": str(tcid),
                        "target_pref_name": str(act.get("target_pref_name") or ""),
                        "assay_type": str(atype),
                        "standard_type": str(act.get("standard_type") or ""),
                        "pchembl_value": pf,
                        "document_chembl_id": str(act.get("document_chembl_id") or ""),
                    }
                )
                all_target_ids.add(str(tcid))
            nxt = (resp.get("page_meta") or {}).get("next")
            url = f"https://www.ebi.ac.uk{nxt}" if nxt else None
            pages += 1
            time.sleep(0.08)
        activities_by_drug[drug_name] = rows_compact

    # Resolve SINGLE PROTEIN target metadata & HGNC gene symbols
    targets_meta: dict[str, dict[str, Any]] = {}
    tids_sorted = sorted(all_target_ids)
    for start in range(0, len(tids_sorted), 100):
        chunk = tids_sorted[start : start + 100]
        qs = urllib.parse.urlencode({"target_chembl_id__in": ",".join(chunk), "limit": 200})
        resp = _chembl_get_json(f"{CHEMBL_API_BASE}/target.json?{qs}")
        for tobj in resp.get("targets") or []:
            tcid = str(tobj.get("target_chembl_id") or "")
            ttype = str(tobj.get("target_type") or "")
            genes: list[str] = []
            accessions: list[str] = []
            for comp in tobj.get("target_components") or []:
                acc = str(comp.get("accession") or "").strip()
                if acc:
                    accessions.append(acc)
                for syn in comp.get("target_component_synonyms") or []:
                    if str(syn.get("syn_type") or "").upper() == "GENE_SYMBOL":
                        g = str(syn.get("component_synonym") or "").strip().upper()
                        if g and g not in genes:
                            genes.append(g)
            targets_meta[tcid] = {
                "target_chembl_id": tcid,
                "target_type": ttype,
                "pref_name": str(tobj.get("pref_name") or ""),
                "organism": str(tobj.get("organism") or ""),
                "gene_symbols": genes,
                "accessions": accessions,
            }
        time.sleep(0.08)

    payload = {
        "activities_by_drug": activities_by_drug,
        "targets_meta": targets_meta,
    }
    cache_file.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def summarize_chembl_potency_and_selectivity(
    *,
    intended_target: str,
    activities: list[dict[str, Any]],
    targets_meta: dict[str, dict[str, Any]],
) -> dict[str, Any]:
    """Summarize human SINGLE PROTEIN potency on intended target & off-target counter-screen."""
    by_gene_b: dict[str, list[float]] = {}
    by_gene_all: dict[str, list[float]] = {}

    for act in activities:
        tcid = str(act["target_chembl_id"])
        meta = targets_meta.get(tcid)
        if meta is None or meta.get("target_type") != "SINGLE PROTEIN":
            continue
        p = float(act["pchembl_value"])
        atype = str(act["assay_type"])
        for g in meta.get("gene_symbols") or []:
            sym = canonical_symbol(g)
            by_gene_all.setdefault(sym, []).append(p)
            if atype == "B":
                by_gene_b.setdefault(sym, []).append(p)

    # Intended target: prefer binding ('B'); fall back to functional ('F') with explicit flag
    tgt_sym = canonical_symbol(intended_target)
    b_vals = by_gene_b.get(tgt_sym, [])
    all_vals = by_gene_all.get(tgt_sym, [])
    if b_vals:
        on_vals = b_vals
        on_source = "BINDING_B"
    elif all_vals:
        on_vals = all_vals
        on_source = "FUNCTIONAL_F_FALLBACK"
    else:
        on_vals = []
        on_source = "NONE_IN_CHEMBL37"

    med_p = round(float(np.median(on_vals)), 3) if on_vals else None
    max_p = round(float(np.max(on_vals)), 3) if on_vals else None
    med_nm = round(10.0 ** (9.0 - med_p), 2) if med_p is not None else None

    if med_p is not None and med_p >= 7.0:
        potency_tier = "VERIFIED_NANOMOLAR"
    elif med_p is not None and med_p >= 6.0:
        potency_tier = "MODERATE_SUBMICROMOLAR"
    else:
        potency_tier = "WEAK_OR_UNCONFIRMED_DIRECT_POTENCY"

    # Counter-screen across trophic guard + vascular/cardiac/JAK panel (all SINGLE PROTEIN B/F)
    counter_screen: dict[str, dict[str, Any]] = {}
    for cg in ALL_COUNTER_GENES:
        vals = by_gene_all.get(cg, [])
        counter_screen[cg] = {
            "n_assays": len(vals),
            "median_pchembl": round(float(np.median(vals)), 3) if vals else None,
            "max_pchembl": round(float(np.max(vals)), 3) if vals else None,
            "hit_ge_6_0": bool(vals and float(np.max(vals)) >= 6.0),
            "hit_ge_6_5": bool(vals and float(np.max(vals)) >= 6.5),
        }

    # Proteome-wide off-target counts (excluding intended target)
    off_ge_6 = sorted(
        g for g, vals in by_gene_all.items() if g != tgt_sym and float(np.max(vals)) >= 6.0
    )
    off_ge_7 = sorted(
        g for g, vals in by_gene_all.items() if g != tgt_sym and float(np.max(vals)) >= 7.0
    )

    trophic_hits_ge_6_5 = [g for g in TROPHIC_GUARD_GENES if counter_screen[g]["hit_ge_6_5"]]
    trophic_hits_ge_6_0 = [g for g in TROPHIC_GUARD_GENES if counter_screen[g]["hit_ge_6_0"]]
    jak_hits_ge_6_0 = [
        g for g in ("JAK1", "JAK2", "JAK3", "TYK2") if counter_screen[g]["hit_ge_6_0"]
    ]
    herg_hit_ge_6_0 = bool(counter_screen["KCNH2"]["hit_ge_6_0"])
    kdr_hit_ge_6_5 = bool(counter_screen["KDR"]["hit_ge_6_5"])

    kit_med = counter_screen["KIT"]["median_pchembl"]
    kit_fold_selectivity: float | None = None
    if med_p is not None and kit_med is not None:
        kit_fold_selectivity = round(10.0 ** (med_p - float(kit_med)), 2)

    biochemical_trophic_blocked = bool(trophic_hits_ge_6_5)

    return {
        "intended_target": tgt_sym,
        "on_target_source": on_source,
        "on_target_n_assays": len(on_vals),
        "on_target_median_pchembl": med_p,
        "on_target_max_pchembl": max_p,
        "on_target_median_ic50_nm": med_nm,
        "potency_tier": potency_tier,
        "counter_screen": counter_screen,
        "trophic_hits_ge_6_5": trophic_hits_ge_6_5,
        "trophic_hits_ge_6_0": trophic_hits_ge_6_0,
        "jak_hits_ge_6_0": jak_hits_ge_6_0,
        "herg_hit_ge_6_0": herg_hit_ge_6_0,
        "kdr_hit_ge_6_5": kdr_hit_ge_6_5,
        "kit_fold_selectivity": kit_fold_selectivity,
        "biochemical_trophic_blocked": biochemical_trophic_blocked,
        "n_proteome_offtargets_ge_6": len(off_ge_6),
        "n_proteome_offtargets_ge_7": len(off_ge_7),
        "sample_offtargets_ge_7": off_ge_7[:10],
    }


def evaluate_human_skin_target_engagement_arm(
    *,
    gse298871_tar: Path = DEFAULT_GSE298871_TAR,
    gse234070_tar: Path = DEFAULT_GSE234070_TAR,
) -> dict[str, Any]:
    """Arm 4 (Gate P4): GSE311770 border expression, GSE298871 cell-type safety & GSE234070 JAK1 KD."""
    tracked = frozenset(ESCAPE_CIRCUIT_GENES)

    # 1. GSE311770 105 clinical 1 mm vitiligo biopsies (PL & LS border detection)
    spec_311 = next(s for s in COHORT_SPECS if s.series == "GSE311770")
    expr_311 = load_cohort_expression(spec_311, cache=DEFAULT_CACHE)
    cpm_311 = normalize_expression_values(expr_311.values, "counts_cpm")
    idx_311: dict[str, list[int]] = {}
    for row_i, raw_g in enumerate(expr_311.genes):
        idx_311.setdefault(canonical_symbol(raw_g), []).append(row_i)

    grp_map = {"healthy": "HC", "unaffected": "NL", "perilesional": "PL", "lesional": "LS"}
    cpm_by_group: dict[str, dict[str, list[float]]] = {
        g: {sym: [] for sym in ESCAPE_CIRCUIT_GENES} for g in ("HC", "NL", "PL", "LS")
    }
    for col_j, sid in enumerate(expr_311.samples):
        grp = grp_map.get(classify_sample(sid, spec_311))
        if grp is None:
            continue
        for sym in ESCAPE_CIRCUIT_GENES:
            rows = idx_311.get(sym)
            val = float(sum(cpm_311[r, col_j] for r in rows)) if rows else 0.0
            cpm_by_group[grp][sym].append(val)

    # 2. GSE298871 24,634 whole-skin single cells (ambient-purified 6-lineage mean CP10K & % pos)
    if not gse298871_tar.is_file():
        raise FileNotFoundError(f"Missing GSE298871 archive: {gse298871_tar}")
    lin_cell_counts = dict.fromkeys(SIX_LINEAGES, 0)
    lin_pos_counts: dict[str, dict[str, int]] = {
        ln: dict.fromkeys(ESCAPE_CIRCUIT_GENES, 0) for ln in SIX_LINEAGES
    }
    lin_cp10k_sum: dict[str, dict[str, float]] = {
        ln: dict.fromkeys(ESCAPE_CIRCUIT_GENES, 0.0) for ln in SIX_LINEAGES
    }
    assign_markers = {g for ln in SIX_LINEAGES for g in LINEAGE_MODULE_PANELS[ln]}

    with tarfile.open(gse298871_tar, "r") as tar:
        members_by_gsm: dict[str, dict[str, tarfile.TarInfo]] = {}
        for m in tar.getmembers():
            m_gsm = re.search(r"(GSM\d+)", m.name)
            if not m_gsm:
                continue
            gsm = m_gsm.group(1)
            if gsm not in GSE298871_SAMPLES:
                continue
            bucket = members_by_gsm.setdefault(gsm, {})
            if "features.tsv.gz" in m.name:
                bucket["features"] = m
            elif "matrix.mtx.gz" in m.name:
                bucket["matrix"] = m

        for gsm in sorted(GSE298871_SAMPLES):
            bucket = members_by_gsm[gsm]
            f_fh = tar.extractfile(bucket["features"])
            m_fh = tar.extractfile(bucket["matrix"])
            if f_fh is None or m_fh is None:
                continue
            with gzip.GzipFile(fileobj=io.BytesIO(f_fh.read()), mode="rb") as gz:
                gene_syms = [
                    canonical_symbol(parts[1] if len(parts) > 1 else parts[0])
                    for line in gz.read().decode("utf-8").strip().splitlines()
                    for parts in [line.split("\t")]
                ]
            with gzip.GzipFile(fileobj=io.BytesIO(m_fh.read()), mode="rb") as gz:
                mat = csc_array(mmread(gz))
            if mat.shape[0] != len(gene_syms):
                mat = csc_array(mat.T)

            tot_umi = np.asarray(mat.sum(axis=0), dtype=np.float64).ravel()
            n_genes = np.diff(mat.indptr)
            qc = (tot_umi >= MIN_UMI_PER_CELL) & (n_genes >= MIN_GENES_PER_CELL)
            mat_qc = csc_array(mat[:, qc])
            tot_qc = tot_umi[qc]

            assign_rows: dict[str, list[int]] = {}
            track_rows: dict[str, list[int]] = {}
            for ri, sym in enumerate(gene_syms):
                if sym in assign_markers:
                    assign_rows.setdefault(sym, []).append(ri)
                if sym in tracked:
                    track_rows.setdefault(sym, []).append(ri)

            labels = classify_cells_dominant_ambient_purified(mat_qc, assign_rows, tot_qc)

            # Extract sparse rows for our 12 tracked genes
            gene_vec: dict[str, np.ndarray] = {}
            for sym in ESCAPE_CIRCUIT_GENES:
                rlist = track_rows.get(sym, [])
                if rlist:
                    arr = np.asarray(mat_qc[rlist, :].sum(axis=0), dtype=np.float64).ravel()
                    gene_vec[sym] = arr
                else:
                    gene_vec[sym] = np.zeros(mat_qc.shape[1], dtype=np.float64)

            for li, ln in enumerate(SIX_LINEAGES):
                mask = labels == li
                n_c = int(np.sum(mask))
                if n_c == 0:
                    continue
                lin_cell_counts[ln] += n_c
                denom = tot_qc[mask]
                for sym in ESCAPE_CIRCUIT_GENES:
                    vals = gene_vec[sym][mask]
                    lin_pos_counts[ln][sym] += int(np.sum(vals > 0.0))
                    lin_cp10k_sum[ln][sym] += float(np.sum(1e4 * vals / np.maximum(denom, 1.0)))

    # 3. GSE234070 28 human skin explants (JAK1 siRNA retention %)
    explant_arms: dict[str, list[dict[str, float]]] = {}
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
            totals: dict[str, float] = dict.fromkeys(ESCAPE_CIRCUIT_GENES, 0.0)
            with gzip.GzipFile(fileobj=io.BytesIO(fh.read()), mode="rb") as gz:
                reader = csv.DictReader(
                    io.TextIOWrapper(gz, encoding="utf-8", errors="replace"),
                    delimiter="\t",
                )
                for row in reader:
                    sym = canonical_symbol(row.get("gene_id") or "")
                    if sym not in totals:
                        continue
                    try:
                        tpm = float(row.get("TPM") or 0.0)
                    except ValueError:
                        continue
                    if not math.isnan(tpm) and tpm > 0.0:
                        totals[sym] += tpm
            explant_arms.setdefault(arm, []).append(totals)

    per_gene: dict[str, dict[str, Any]] = {}
    for sym in ESCAPE_CIRCUIT_GENES:
        pl_vals = cpm_by_group["PL"][sym]
        ls_vals = cpm_by_group["LS"][sym]
        pl_ls = pl_vals + ls_vals
        pl_med = round(float(np.median(pl_vals)), 2) if pl_vals else 0.0
        ls_med = round(float(np.median(ls_vals)), 2) if ls_vals else 0.0
        pct_det = round(100.0 * sum(1 for v in pl_ls if v >= 1.0) / len(pl_ls), 1) if pl_ls else 0.0

        sc_by_lin: dict[str, dict[str, float]] = {}
        for ln in SIX_LINEAGES:
            nc = max(lin_cell_counts[ln], 1)
            sc_by_lin[ln] = {
                "mean_cp10k": round(lin_cp10k_sum[ln][sym] / nc, 3),
                "pct_positive": round(100.0 * lin_pos_counts[ln][sym] / nc, 2),
            }

        mel_pct = sc_by_lin["Melanocyte"]["pct_positive"]
        mel_cp10k = sc_by_lin["Melanocyte"]["mean_cp10k"]
        imm_cp10k = max(sc_by_lin["T_Cell"]["mean_cp10k"], sc_by_lin["Myeloid"]["mean_cp10k"])
        immune_enriched = bool(imm_cp10k > mel_cp10k)
        mel_watch = bool(mel_pct >= 20.0)

        st_tpms = [d[sym] for d in explant_arms["siNTC_Stimulated"]]
        jk_tpms = [d[sym] for d in explant_arms["si3033_Stimulated"]]
        un_tpms = [d[sym] for d in explant_arms["siNTC_Unstimulated"]]
        mean_st = float(np.mean(st_tpms)) if st_tpms else 0.0
        mean_jk = float(np.mean(jk_tpms)) if jk_tpms else 0.0
        mean_un = float(np.mean(un_tpms)) if un_tpms else 0.0
        retained_pct = round(100.0 * mean_jk / mean_st, 1) if mean_st > 0.05 else 100.0

        per_gene[sym] = {
            "symbol": sym,
            "is_actionable_drug_target": sym in ACTIONABLE_ESCAPE_TARGETS,
            "gse311770_pl_median_cpm": pl_med,
            "gse311770_ls_median_cpm": ls_med,
            "gse311770_pl_ls_pct_ge_1cpm": pct_det,
            "gse298871_by_lineage": sc_by_lin,
            "gse298871_immune_gt_melanocyte": immune_enriched,
            "melanocyte_direct_exposure_watch": mel_watch,
            "gse234070_unstim_mean_tpm": round(mean_un, 2),
            "gse234070_ifng_stim_mean_tpm": round(mean_st, 2),
            "gse234070_si3033_stim_mean_tpm": round(mean_jk, 2),
            "gse234070_jak1_kd_retained_pct": retained_pct,
        }

    p4_passing_targets = [
        sym
        for sym in ACTIONABLE_ESCAPE_TARGETS
        if (
            per_gene[sym]["gse298871_immune_gt_melanocyte"]
            or per_gene[sym]["gse311770_pl_ls_pct_ge_1cpm"] >= 50.0
        )
        and per_gene[sym]["gse234070_jak1_kd_retained_pct"] >= 60.0
    ]
    mel_watch_targets = [
        sym
        for sym in ACTIONABLE_ESCAPE_TARGETS
        if per_gene[sym]["melanocyte_direct_exposure_watch"]
    ]
    p4_pass = bool(len(p4_passing_targets) >= 4)

    return {
        "gse298871_lineage_cell_counts": lin_cell_counts,
        "per_gene": per_gene,
        "gate_p4": {
            "actionable_targets_total": len(ACTIONABLE_ESCAPE_TARGETS),
            "passing_targets": p4_passing_targets,
            "n_passing": len(p4_passing_targets),
            "melanocyte_direct_exposure_watch_targets": mel_watch_targets,
            "pass": p4_pass,
            "verdict": "PASS" if p4_pass else "SKIN_TARGET_ENGAGEMENT_WEAK",
        },
    }


def run_topical_potency_selectivity_audit(
    *,
    seal31_json: Path = DEFAULT_SEAL31_JSON,
    cache_dir: Path = DEFAULT_CACHE_DIR,
    use_cache: bool = True,
    out_json: Path = DEFAULT_OUT_JSON,
    out_md: Path = DEFAULT_OUT_MD,
) -> dict[str, Any]:
    """Execute Seal #32 end-to-end across ChEMBL 37, RDKit, and cached human skin cohorts."""
    seal_info = verify_prereg_seal()
    if not seal_info["verified"]:
        raise RuntimeError(f"Seal #32 SHA-256 verification failed: {seal_info}")

    s31 = json.loads(seal31_json.read_text(encoding="utf-8"))
    leads: list[dict[str, Any]] = list(
        s31["arm3_directional_repurposing"]["ranked_zero_onc_escape_leads"]
    )
    ctgov_by_drug: dict[str, dict[str, Any]] = {
        str(k).upper(): v for k, v in (s31["arm4_ctgov_human_safety"].get("per_drug") or {}).items()
    }

    # Fetch ChEMBL 37 molecules (29 leads + 10 dermatology reference drugs)
    mol_bundle = fetch_chembl37_molecules(leads, cache_dir=cache_dir, use_cache=use_cache)
    molecules = mol_bundle["molecules"]
    ref_ids = mol_bundle["ref_ids"]

    # Arm 1: Dermatology Reference Calibration & RDKit / Potts-Guy descriptors
    ref_rows: list[dict[str, Any]] = []
    for disp_name, _cands, ref_group, note in DERM_REFERENCE_SPECS:
        cid = ref_ids[disp_name]
        mobj = molecules[cid]
        parent_cid = str((mobj.get("molecule_hierarchy") or {}).get("parent_chembl_id") or cid)
        pobj = molecules.get(parent_cid, mobj)
        smi = (pobj.get("molecule_structures") or {}).get("canonical_smiles") or (
            mobj.get("molecule_structures") or {}
        ).get("canonical_smiles")
        desc = compute_rdkit_topical_descriptors(str(smi)) if smi else None
        p_cls = classify_topical_permeation(drug_type="Small molecule", descriptors=desc)
        ref_rows.append(
            {
                "drug_name": disp_name,
                "chembl_id": cid,
                "parent_chembl_id": parent_cid,
                "ref_group": ref_group,
                "clinical_note": note,
                "descriptors": desc,
                "permeation_class": p_cls,
            }
        )

    classic_refs = [r for r in ref_rows if r["ref_group"] == "CLASSIC_TOPICAL_LE500"]
    macrolide_refs = [r for r in ref_rows if r["ref_group"] == "MACROLIDE_GT800_EXCEPTION"]
    n_classic_le500 = sum(
        1 for r in classic_refs if r["descriptors"] and r["descriptors"]["bos_meinardi_mw_le_500"]
    )
    classic_med_kp = round(
        float(np.median([r["descriptors"]["potts_guy_log10_kp_cm_h"] for r in classic_refs])), 3
    )
    macrolide_med_kp = round(
        float(np.median([r["descriptors"]["potts_guy_log10_kp_cm_h"] for r in macrolide_refs])), 3
    )

    # Prepare small-molecule ID pairs for ChEMBL 37 human activity retrieval
    small_mol_id_pairs: dict[str, list[str]] = {}
    lead_parent_map: dict[str, str] = {}
    for lead in leads:
        dname = str(lead["drug_name"])
        cid = str(lead["drug_id"])
        mobj = molecules.get(cid, {})
        parent_cid = str((mobj.get("molecule_hierarchy") or {}).get("parent_chembl_id") or cid)
        lead_parent_map[dname] = parent_cid
        if str(lead["drug_type"]) == "Small molecule":
            small_mol_id_pairs[dname] = sorted({cid, parent_cid})

    act_bundle = fetch_chembl37_human_activities_and_targets(
        small_mol_id_pairs, cache_dir=cache_dir, use_cache=use_cache
    )
    activities_by_drug = act_bundle["activities_by_drug"]
    targets_meta = act_bundle["targets_meta"]

    # Arm 4: Human skin target-engagement & melanocyte direct-exposure safety
    skin_arm = evaluate_human_skin_target_engagement_arm()

    # Assemble complete per-lead records (29 drugs)
    lead_records: list[dict[str, Any]] = []
    for lead in leads:
        dname = str(lead["drug_name"])
        cid = str(lead["drug_id"])
        parent_cid = lead_parent_map[dname]
        dtype = str(lead["drug_type"])
        tgt = str(lead["target"])
        moa_kit = list(lead.get("off_target_melanocyte_hits") or [])
        mobj = molecules.get(cid, {})
        pobj = molecules.get(parent_cid, mobj)

        smi = None
        if dtype == "Small molecule":
            smi = (pobj.get("molecule_structures") or {}).get("canonical_smiles") or (
                mobj.get("molecule_structures") or {}
            ).get("canonical_smiles")
        desc = compute_rdkit_topical_descriptors(str(smi)) if smi else None
        perm_cls = classify_topical_permeation(drug_type=dtype, descriptors=desc)

        chembl_summary: dict[str, Any] | None = None
        if dtype == "Small molecule":
            chembl_summary = summarize_chembl_potency_and_selectivity(
                intended_target=tgt,
                activities=activities_by_drug.get(dname, []),
                targets_meta=targets_meta,
            )

        # Match CT.gov safety entry from Seal #31 (using base name)
        ct_row = ctgov_by_drug.get(dname.upper()) or ctgov_by_drug.get(dname.split()[0].upper())
        halt_flag = KNOWN_CLINICAL_SAFETY_HALTS.get(dname.upper())

        # Determine biochemical KIT / trophic collision status
        biochem_kit_block = bool(chembl_summary and chembl_summary["biochemical_trophic_blocked"])
        is_kit_blocked = bool(moa_kit or biochem_kit_block)
        newly_caught_hidden_kit = bool((not moa_kit) and biochem_kit_block)

        # Assign deterministic Arm 5 assay-readiness tier & 10x screening concentration
        if is_kit_blocked or halt_flag:
            tier = "TIER_D_BLOCKED_KIT_COLLISION_OR_SAFETY_KILL"
            delivery_route = "BLOCKED_DO_NOT_ADVANCE"
            screen_conc = "BLOCKED (positive depigmentation / safety control only)"
        elif dtype != "Small molecule":
            tier = "TIER_C_INTRALESIONAL_BIOLOGIC_CLEAN"
            delivery_route = "INTRALESIONAL_BIOLOGIC"
            screen_conc = "10 ug/mL (or 100 nM peptide) ex-vivo / intralesional"
        elif (
            perm_cls == "PASSIVE_TOPICAL_WINDOW"
            and chembl_summary is not None
            and chembl_summary["potency_tier"] == "VERIFIED_NANOMOLAR"
        ):
            tier = "TIER_A_PASSIVE_TOPICAL_NANOMOLAR_CLEAN"
            delivery_route = "PASSIVE_TOPICAL"
            ic50_nm = float(chembl_summary["on_target_median_ic50_nm"] or 10.0)
            screen_conc = f"{round(10.0 * ic50_nm, 1)} nM (10x ChEMBL median {ic50_nm} nM)"
        else:
            tier = "TIER_B_ENHANCED_TOPICAL_OR_ORAL_CLEAN"
            delivery_route = "ENHANCED_TOPICAL"
            if chembl_summary and chembl_summary["on_target_median_ic50_nm"] is not None:
                ic50_nm = float(chembl_summary["on_target_median_ic50_nm"])
                screen_conc = f"{round(10.0 * ic50_nm, 1)} nM (10x ChEMBL median {ic50_nm} nM)"
            else:
                screen_conc = "1-10 uM exploratory (unconfirmed direct ChEMBL potency)"

        skin_gene_info = skin_arm["per_gene"].get(tgt, {})
        lead_records.append(
            {
                "drug_name": dname,
                "chembl_id": cid,
                "parent_chembl_id": parent_cid,
                "drug_type": dtype,
                "target": tgt,
                "max_clinical_stage": str(lead["max_clinical_stage"]),
                "moa_kit_collision_seal31": moa_kit,
                "newly_caught_hidden_biochem_kit": newly_caught_hidden_kit,
                "is_kit_blocked": is_kit_blocked,
                "clinical_safety_halt": halt_flag,
                "descriptors": desc,
                "permeation_class": perm_cls,
                "chembl_potency_selectivity": chembl_summary,
                "seal31_ctgov_safety": (
                    {
                        "n_trials": ct_row.get("n_trials_matched"),
                        "active_at_risk": ct_row.get("active_at_risk"),
                        "pigment_events": ct_row.get("active_pigment_events"),
                        "sae_rate_pct": ct_row.get("active_sae_rate_pct"),
                    }
                    if ct_row
                    else None
                ),
                "target_melanocyte_direct_exposure_watch": bool(
                    skin_gene_info.get("melanocyte_direct_exposure_watch", False)
                ),
                "assay_tier": tier,
                "assigned_delivery_route": delivery_route,
                "recommended_preclinical_conc": screen_conc,
            }
        )

    # Evaluate Gate P1
    moa_clean_sm = [
        r
        for r in lead_records
        if r["drug_type"] == "Small molecule" and not r["moa_kit_collision_seal31"]
    ]
    passive_clean_sm = [
        r["drug_name"] for r in moa_clean_sm if r["permeation_class"] == "PASSIVE_TOPICAL_WINDOW"
    ]
    non_sm = [r for r in lead_records if r["drug_type"] != "Small molecule"]
    n_non_sm_classified = sum(
        1 for r in non_sm if r["permeation_class"] == "NON_PASSIVE_OR_MACROMOLECULE"
    )
    p1_pass = bool(
        n_classic_le500 >= 7
        and classic_med_kp > macrolide_med_kp
        and len(passive_clean_sm) >= 2
        and n_non_sm_classified == len(non_sm)
    )

    # Evaluate Gate P2
    p2_verified_nm = [
        r["drug_name"]
        for r in moa_clean_sm
        if r["chembl_potency_selectivity"]
        and r["chembl_potency_selectivity"]["potency_tier"] == "VERIFIED_NANOMOLAR"
    ]
    p2_weak_or_unconfirmed = [
        r["drug_name"]
        for r in moa_clean_sm
        if r["chembl_potency_selectivity"]
        and r["chembl_potency_selectivity"]["potency_tier"] == "WEAK_OR_UNCONFIRMED_DIRECT_POTENCY"
    ]
    p2_pass = bool(len(p2_verified_nm) >= 6)

    # Evaluate Gate P3a (KIT positive controls + hidden CSF1R TKI catch)
    moa_kit_controls = [
        r
        for r in lead_records
        if r["drug_type"] == "Small molecule" and bool(r["moa_kit_collision_seal31"])
    ]
    ctrl_kit_confirmed = [
        r["drug_name"]
        for r in moa_kit_controls
        if r["chembl_potency_selectivity"]
        and r["chembl_potency_selectivity"]["counter_screen"]["KIT"]["hit_ge_6_5"]
    ]
    ctrl_kit_med_vals = [
        float(r["chembl_potency_selectivity"]["counter_screen"]["KIT"]["median_pchembl"])
        for r in moa_kit_controls
        if r["chembl_potency_selectivity"]
        and r["chembl_potency_selectivity"]["counter_screen"]["KIT"]["median_pchembl"] is not None
    ]
    ctrl_kit_median = round(float(np.median(ctrl_kit_med_vals)), 3) if ctrl_kit_med_vals else 0.0
    hidden_kit_caught = [
        r["drug_name"] for r in lead_records if r["newly_caught_hidden_biochem_kit"]
    ]
    p3a_pass = bool(len(ctrl_kit_confirmed) >= 4 and ctrl_kit_median >= 7.0)

    # Evaluate Gate P3b (Non-kinase GPCR/cytokine clean selectivity vs CSF1R TKIs)
    csf1r_tkis = [
        r for r in lead_records if r["drug_type"] == "Small molecule" and r["target"] == "CSF1R"
    ]
    non_kinase_sm = [
        r for r in lead_records if r["drug_type"] == "Small molecule" and r["target"] != "CSF1R"
    ]
    non_kinase_forbidden_hits = [
        {
            "drug_name": r["drug_name"],
            "trophic": r["chembl_potency_selectivity"]["trophic_hits_ge_6_0"],
            "jak": r["chembl_potency_selectivity"]["jak_hits_ge_6_0"],
        }
        for r in non_kinase_sm
        if r["chembl_potency_selectivity"]
        and (
            r["chembl_potency_selectivity"]["trophic_hits_ge_6_0"]
            or r["chembl_potency_selectivity"]["jak_hits_ge_6_0"]
        )
    ]
    tki_kit_pos = sum(
        1
        for r in csf1r_tkis
        if r["chembl_potency_selectivity"]
        and r["chembl_potency_selectivity"]["counter_screen"]["KIT"]["hit_ge_6_0"]
    )
    non_kin_kit_pos = sum(
        1
        for r in non_kinase_sm
        if r["chembl_potency_selectivity"]
        and r["chembl_potency_selectivity"]["counter_screen"]["KIT"]["hit_ge_6_0"]
    )
    _, p3b_fisher_p = stats.fisher_exact(
        [
            [tki_kit_pos, len(csf1r_tkis) - tki_kit_pos],
            [non_kin_kit_pos, len(non_kinase_sm) - non_kin_kit_pos],
        ],
        alternative="greater",
    )
    herg_flagged = [
        r["drug_name"]
        for r in lead_records
        if r["chembl_potency_selectivity"] and r["chembl_potency_selectivity"]["herg_hit_ge_6_0"]
    ]
    p3b_pass = bool(len(non_kinase_forbidden_hits) == 0 and float(p3b_fisher_p) < 0.01)

    # Evaluate Gate P5 (Unified assay-ready Apache-2.0 portfolio)
    circuit_map = {
        "MIF": "MIF->CD74",
        "CCR5": "CCL5->CCR5",
        "CXCR4": "CXCL12->CXCR4",
        "CXCL12": "CXCL12->CXCR4",
        "CSF1R": "CSF1->CSF1R",
        "CSF1": "CSF1->CSF1R",
        "IFNG": "IFNG->IFNGR1",
        "IL2RG": "IL2RG (Matrix)",
    }
    qualified_by_circuit: dict[str, list[dict[str, Any]]] = {}
    for r in lead_records:
        if r["assay_tier"] == "TIER_D_BLOCKED_KIT_COLLISION_OR_SAFETY_KILL":
            continue
        is_sm_nm = bool(
            r["drug_type"] == "Small molecule"
            and r["chembl_potency_selectivity"]
            and r["chembl_potency_selectivity"]["potency_tier"] == "VERIFIED_NANOMOLAR"
        )
        is_bio_p3 = bool(
            r["drug_type"] != "Small molecule"
            and r["max_clinical_stage"] in ("APPROVAL", "PHASE_3")
        )
        if is_sm_nm or is_bio_p3:
            cid_label = circuit_map.get(r["target"], r["target"])
            qualified_by_circuit.setdefault(cid_label, []).append(r)

    p5_pass = bool(len(qualified_by_circuit) >= 3)

    tier_counts: dict[str, int] = {}
    for r in lead_records:
        tier_counts[r["assay_tier"]] = tier_counts.get(r["assay_tier"], 0) + 1

    gate_results = {
        "P1": p1_pass,
        "P2": p2_pass,
        "P3a": p3a_pass,
        "P3b": p3b_pass,
        "P4": bool(skin_arm["gate_p4"]["pass"]),
        "P5": p5_pass,
    }
    passed_gates = [k for k, v in gate_results.items() if v]
    failed_gates = [k for k, v in gate_results.items() if not v]

    payload: dict[str, Any] = {
        "protocol_id": PREREG_ID,
        "seal_number": 32,
        "license": "Apache-2.0 (ChEMBL 37 biochemical data attributed under CC BY-SA 3.0; Open Targets 26.09 CC0)",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "seal": seal_info,
        "summary": {
            "gates_passed": len(passed_gates),
            "gates_total": len(gate_results),
            "passed_gates": passed_gates,
            "failed_gates": failed_gates,
            "gate_results": gate_results,
            "n_seal31_leads_audited": len(lead_records),
            "n_small_molecules": len(moa_clean_sm) + len(moa_kit_controls),
            "n_biologics_peptides_aptamers": len(non_sm),
            "n_derm_reference_controls": len(ref_rows),
            "n_passive_topical_clean_leads": len(passive_clean_sm),
            "n_verified_nanomolar_clean_leads": len(p2_verified_nm),
            "n_newly_caught_hidden_kit_collisions": len(hidden_kit_caught),
            "newly_caught_hidden_kit_drugs": hidden_kit_caught,
            "n_herg_flagged_small_molecules": len(herg_flagged),
            "n_qualified_escape_circuits": len(qualified_by_circuit),
            "tier_counts": tier_counts,
        },
        "arm1_topical_permeation": {
            "dermatology_references": ref_rows,
            "gate_p1": {
                "classic_derm_le500_count": n_classic_le500,
                "classic_derm_total": len(classic_refs),
                "classic_derm_median_log10_kp": classic_med_kp,
                "macrolide_median_log10_kp": macrolide_med_kp,
                "passive_topical_moa_clean_leads": passive_clean_sm,
                "non_small_mol_classified_correct": n_non_sm_classified,
                "non_small_mol_total": len(non_sm),
                "pass": p1_pass,
                "verdict": "PASS" if p1_pass else "TOPICAL_CALIBRATION_OR_YIELD_MISS",
            },
        },
        "arm2_chembl37_potency": {
            "gate_p2": {
                "moa_clean_small_molecules_total": len(moa_clean_sm),
                "verified_nanomolar_leads": p2_verified_nm,
                "n_verified_nanomolar": len(p2_verified_nm),
                "weak_or_unconfirmed_leads": p2_weak_or_unconfirmed,
                "pass": p2_pass,
                "verdict": "PASS" if p2_pass else "POTENCY_VERIFICATION_UNDERPOWERED",
            },
        },
        "arm3_biochemical_kit_selectivity": {
            "gate_p3a": {
                "moa_kit_controls_total": len(moa_kit_controls),
                "moa_kit_controls_confirmed_ge_6_5": ctrl_kit_confirmed,
                "moa_kit_controls_median_kit_pchembl": ctrl_kit_median,
                "newly_caught_hidden_kit_drugs": hidden_kit_caught,
                "pass": p3a_pass,
                "verdict": "PASS" if p3a_pass else "KIT_POSITIVE_CONTROL_MISS",
            },
            "gate_p3b": {
                "csf1r_tkis_total": len(csf1r_tkis),
                "csf1r_tkis_kit_hit_ge_6_0": tki_kit_pos,
                "non_kinase_sm_total": len(non_kinase_sm),
                "non_kinase_sm_kit_hit_ge_6_0": non_kin_kit_pos,
                "non_kinase_forbidden_hits": non_kinase_forbidden_hits,
                "fisher_p_greater": float(p3b_fisher_p),
                "herg_flagged_small_molecules": herg_flagged,
                "pass": p3b_pass,
                "verdict": "PASS" if p3b_pass else "NON_KINASE_OFFTARGET_COLLISION",
            },
        },
        "arm4_human_skin_target_engagement": skin_arm,
        "arm5_val_niche_portfolio": {
            "gate_p5": {
                "qualified_circuits": sorted(qualified_by_circuit),
                "n_qualified_circuits": len(qualified_by_circuit),
                "tier_counts": tier_counts,
                "pass": p5_pass,
                "verdict": "PASS" if p5_pass else "INSUFFICIENT_ASSAY_READY_CIRCUITS",
            },
            "per_circuit_leads": {
                cid: [
                    {
                        "drug_name": r["drug_name"],
                        "drug_type": r["drug_type"],
                        "max_clinical_stage": r["max_clinical_stage"],
                        "assay_tier": r["assay_tier"],
                        "delivery_route": r["assigned_delivery_route"],
                        "recommended_preclinical_conc": r["recommended_preclinical_conc"],
                    }
                    for r in rows
                ]
                for cid, rows in sorted(qualified_by_circuit.items())
            },
        },
        "per_lead": lead_records,
    }

    out_json.parent.mkdir(parents=True, exist_ok=True)
    out_json.write_text(json.dumps(payload, indent=2, allow_nan=False) + "\n", encoding="utf-8")
    out_md.write_text(render_markdown_report(payload), encoding="utf-8")
    return payload


def render_markdown_report(payload: dict[str, Any]) -> str:
    """Render human-readable Markdown evidence report for Seal #32."""
    s = payload["summary"]
    p1 = payload["arm1_topical_permeation"]["gate_p1"]
    p2 = payload["arm2_chembl37_potency"]["gate_p2"]
    p3a = payload["arm3_biochemical_kit_selectivity"]["gate_p3a"]
    p3b = payload["arm3_biochemical_kit_selectivity"]["gate_p3b"]
    p4 = payload["arm4_human_skin_target_engagement"]["gate_p4"]
    p5 = payload["arm5_val_niche_portfolio"]["gate_p5"]

    lines: list[str] = [
        "# Seal #32 Result: Topical Permeation (`Potts-Guy` / `Bos-Meinardi`), Quantitative `ChEMBL 37` Potency, Biochemical `KIT` Selectivity, & Human Skin Target-Engagement Audit",
        "",
        f"- **Protocol ID:** `{payload['protocol_id']}` (Seal #32; SHA-256 `{payload['seal']['sha256_prefix']}...`, sealed `{payload['seal']['sealed_at_utc']}`, verified `{payload['seal']['verified']}`)",
        f"- **License:** {payload['license']}",
        f"- **Gates Passed:** **`{s['gates_passed']}/{s['gates_total']}`** (`PASS`: `{', '.join(s['passed_gates']) or 'none'}`; `FAIL`: `{', '.join(s['failed_gates']) or 'none'}`)",
        "- **Causal Ladder Ceiling:** Strictly `< perturbation_in_vitro` (computational medicinal-chemistry, biochemical selectivity, and human-skin expression triage for wet-lab assay design; not clinical efficacy claims).",
        "- **Summary Figure:** [`fig16_topical_potency_kit_selectivity.svg`](../figures/methods/fig16_topical_potency_kit_selectivity.svg)",
        "",
        "---",
        "",
        "## 1. Pre-Registered Gate Ledger",
        "",
        "| Gate | Arm | Result | Key Quantitative Readout |",
        "|---|---|---|---|",
        f"| **P1** | Dermatology Calibration & Topical Permeation | **`{p1['verdict']}`** | `{p1['classic_derm_le500_count']}/{p1['classic_derm_total']}` classic derm refs `<= 500 Da` (med `log10 Kp` `{p1['classic_derm_median_log10_kp']:+.2f}` vs. macrolides `{p1['macrolide_median_log10_kp']:+.2f}`); `{len(p1['passive_topical_moa_clean_leads'])}` passive-topical MoA-clean leads (`{', '.join(p1['passive_topical_moa_clean_leads'])}`); `{p1['non_small_mol_classified_correct']}/{p1['non_small_mol_total']}` biologics/peptides classified non-passive |",
        f"| **P2** | `ChEMBL 37` On-Target Nanomolar Potency | **`{p2['verdict']}`** | `{p2['n_verified_nanomolar']}/{p2['moa_clean_small_molecules_total']}` MoA-clean small molecules verified `median pChEMBL >= 7.0`; weak/unconfirmed downgraded: `{', '.join(p2['weak_or_unconfirmed_leads']) or 'none'}` |",
        f"| **P3a** | Biochemical `KIT` Positive Controls & Hidden Catch | **`{p3a['verdict']}`** | `{len(p3a['moa_kit_controls_confirmed_ge_6_5'])}/{p3a['moa_kit_controls_total']}` MoA `KIT` controls confirmed `max pChEMBL >= 6.5` (med `{p3a['moa_kit_controls_median_kit_pchembl']}`); **newly caught hidden `KIT` collisions missed by Open Targets MoA:** `{', '.join(p3a['newly_caught_hidden_kit_drugs']) or 'none'}` |",
        f"| **P3b** | Non-Kinase Escape Target Selectivity Proof | **`{p3b['verdict']}`** | `CSF1R` TKIs `KIT` hits `{p3b['csf1r_tkis_kit_hit_ge_6_0']}/{p3b['csf1r_tkis_total']}` vs. non-kinase small molecules `{p3b['non_kinase_sm_kit_hit_ge_6_0']}/{p3b['non_kinase_sm_total']}` (Fisher $p = {p3b['fisher_p_greater']:.2e}$); `{len(p3b['non_kinase_forbidden_hits'])}` forbidden `KIT`/`EDNRB`/`MET`/`JAK` hits; `hERG` flagged: `{', '.join(p3b['herg_flagged_small_molecules']) or 'none'}` |",
        f"| **P4** | Human Lesion Border & `JAK1`-Escape Retention | **`{p4['verdict']}`** | `{p4['n_passing']}/{p4['actionable_targets_total']}` targets pass (`{', '.join(p4['passing_targets'])}`); `MELANOCYTE_DIRECT_EXPOSURE_WATCH` (`>= 20%` mel): `{', '.join(p4['melanocyte_direct_exposure_watch_targets']) or 'none'}` |",
        f"| **P5** | Unified Apache-2.0 Portfolio (`VAL-NICHE-2026-V1`) | **`{p5['verdict']}`** | `{p5['n_qualified_circuits']}` qualified clean `JAK1`-escape circuits (`{', '.join(p5['qualified_circuits'])}`) |",
        "",
        "---",
        "",
        "## 2. Dermatology Topical Calibration Benchmarks (`n = 10` FDA-Approved References)",
        "",
        "| Reference Drug | Group | MW (Da) | cLogP | TPSA | HBD | `Potts-Guy log10 Kp` | Window |",
        "|---|---|---:|---:|---:|---:|---:|---|",
    ]
    for r in payload["arm1_topical_permeation"]["dermatology_references"]:
        d = r["descriptors"]
        lines.append(
            f"| `{r['drug_name']}` | `{r['ref_group']}` | `{d['mw']:.1f}` | `{d['clogp']:.2f}` | "
            f"`{d['tpsa']:.1f}` | `{d['hbd']}` | `{d['potts_guy_log10_kp_cm_h']:+.2f}` | `{r['permeation_class']}` |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Complete 19-Small-Molecule Physicochemical, `ChEMBL 37` Potency & Biochemical `KIT`/`hERG` Selectivity Audit",
            "",
            "| Drug | Target | Stage | MW (Da) | cLogP | TPSA | `log10 Kp` | On-Target med `pChEMBL` (`IC50 nM`) | `KIT` max `pChEMBL` | `hERG` | Hidden `KIT`? | Assay Tier |",
            "|---|---|---|---:|---:|---:|---:|---|---:|---|---|---|",
        ]
    )
    for r in payload["per_lead"]:
        if r["drug_type"] != "Small molecule":
            continue
        d = r["descriptors"] or {}
        c = r["chembl_potency_selectivity"] or {}
        cs = c.get("counter_screen", {})
        kit_max = cs.get("KIT", {}).get("max_pchembl")
        kit_str = f"`{kit_max:.2f}`" if kit_max is not None else "—"
        on_med = c.get("on_target_median_pchembl")
        on_nm = c.get("on_target_median_ic50_nm")
        on_str = f"`{on_med:.2f}` (`{on_nm} nM`)" if on_med is not None else "`NONE`"
        herg_str = "FLAG" if c.get("herg_hit_ge_6_0") else "clean"
        hid_str = (
            "**CAUGHT**"
            if r["newly_caught_hidden_biochem_kit"]
            else ("MoA-ctrl" if r["moa_kit_collision_seal31"] else "no")
        )
        lines.append(
            f"| `{r['drug_name']}` | `{r['target']}` | `{r['max_clinical_stage']}` | "
            f"`{d.get('mw', 0.0):.1f}` | `{d.get('clogp', 0.0):.2f}` | `{d.get('tpsa', 0.0):.1f}` | "
            f"`{d.get('potts_guy_log10_kp_cm_h', 0.0):+.2f}` | {on_str} | {kit_str} | `{herg_str}` | {hid_str} | `{r['assay_tier']}` |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 4. Human Lesion Border (`GSE311770`), Single-Cell Melanocyte Safety (`GSE298871`), & `JAK1`-siRNA Persistence (`GSE234070`)",
            "",
            "| Gene | Drug Target? | `GSE311770` PL/LS med CPM (`% >= 1`) | `GSE298871` T-Cell / Myeloid / Mel CP10K (`Mel %+`) | `GSE234070` `JAK1`-KD Retained % | Melanocyte Watch |",
            "|---|---|---|---|---:|---|",
        ]
    )
    for sym in ESCAPE_CIRCUIT_GENES:
        g = payload["arm4_human_skin_target_engagement"]["per_gene"][sym]
        lin = g["gse298871_by_lineage"]
        watch = (
            "**MEL_EXPOSURE_WATCH**" if g["melanocyte_direct_exposure_watch"] else "immune-clean"
        )
        lines.append(
            f"| `{sym}` | `{'YES' if g['is_actionable_drug_target'] else 'partner'}` | "
            f"`{g['gse311770_pl_median_cpm']}` / `{g['gse311770_ls_median_cpm']}` (`{g['gse311770_pl_ls_pct_ge_1cpm']}%`) | "
            f"`{lin['T_Cell']['mean_cp10k']}` / `{lin['Myeloid']['mean_cp10k']}` / `{lin['Melanocyte']['mean_cp10k']}` (`{lin['Melanocyte']['pct_positive']}%`) | "
            f"`{g['gse234070_jak1_kd_retained_pct']}%` | {watch} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 5. Unified Apache-2.0 Preclinical Assay-Ready Portfolio (`VAL-NICHE-2026-V1`, `< perturbation_in_vitro`)",
            "",
            "| Circuit | Qualified Clean Leads (`KIT`-Sparing) | Assigned Delivery Route | Preclinical Screen Concentration |",
            "|---|---|---|---|",
        ]
    )
    for cid, rows in payload["arm5_val_niche_portfolio"]["per_circuit_leads"].items():
        top = rows[0]
        lead_list = ", ".join(f"`{r['drug_name']}` ({r['max_clinical_stage']})" for r in rows[:4])
        lines.append(
            f"| `{cid}` | {lead_list} | `{top['delivery_route']}` | `{top['recommended_preclinical_conc']}` |"
        )

    lines.append("")
    return "\n".join(lines)
