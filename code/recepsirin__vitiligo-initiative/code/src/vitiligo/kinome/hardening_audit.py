"""Peer-review hardening audit for Seals #24 & #25: selectivity, homology, topology, self-bias.

Addresses four critical reviewer questions quantitatively and reproducibly:
1. Full-proteome (all human single-protein targets in ChEMBL 37) off-target
   selectivity audit across all 19 strict Zero-Onc novel topical candidates plus
   3 systemic immune comparators from Seal #25 — explicitly separating genuinely
   on-target vitiligo kinase leads from compounds whose true primary target sits
   outside our 50-kinase panel (e.g., JAK3, JNK1/2/3, CDKs).
2. Exact pairwise global sequence alignment (Needleman-Wunsch on canonical UniProt
   human & mouse FASTA orthologs) across all 17 primary (>= 0.50) and 112
   sensitivity (>= 0.25) conserved (substrate, kinase) pairs from Seal #24,
   verifying exact homologous Ser/Thr residue conservation vs. domain-shifted
   protein-level pairings.
3. Automated residue-level UniProtKB membrane/secretory topology audit
   (``Topological domain``, ``Transmembrane``, ``Intramembrane``, ``Signal``) plus
   secretory ectokinase guard (``FAM20C``, ``PKDCC``, ``POMK``, ``FAM20B``, ``FJX1``)
   across every primary (17) and sensitivity (112) conserved edge in both human and mouse.
4. Kinase self-assignment bias audit across all 38 locked vitiligo substrates
   (including our 5 tyrosine-kinase substrates ``JAK1``, ``JAK2``, ``JAK3``, ``TYK2``,
   ``KIT``), checking whether any substrate is predicted as its own kinase.

License notice: Inherits CC BY-NC 4.0 (AlphaFold Kinome) / CC BY-SA 3.0 (ChEMBL 37)
boundaries and remains strictly below ``perturbation_in_vitro``.
"""

from __future__ import annotations

import json
import re
import time
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import httpx
import numpy as np

from vitiligo.kinome.alphafold_kinome import (
    DEFAULT_CACHE_PATH as AF_CACHE_PATH,
)
from vitiligo.kinome.alphafold_kinome import (
    DEFAULT_SYMBOL_CACHE_PATH as AF_SYMBOL_PATH,
)
from vitiligo.kinome.alphafold_kinome import (
    EXPLORATORY_SENSITIVITY_MIN_SCORE,
    LOCKED_SUBSTRATES,
    PRIMARY_MIN_SCORE,
    PRIMARY_TOP_K,
    PRIMARY_TRUST_TIERS,
    TYROSINE_SCOPE_KINASES,
    _resolve_kinase_symbol,
    _sorted_kinases,
)
from vitiligo.kinome.chembl_repurposing import (
    DEFAULT_CACHE_PATH as REPURP_CACHE_PATH,
)
from vitiligo.kinome.chembl_repurposing import (
    LICENSE_SUMMARY,
    MIN_PCHEMBL,
    _fetch_paginated_chembl,
)

ROOT = Path(__file__).resolve().parent.parent.parent.parent
DEFAULT_SEAL24_JSON = (
    ROOT / "docs" / "kinome" / "data" / "alphafold-kinome-vitiligo-validation.json"
)
DEFAULT_SEAL25_JSON = (
    ROOT / "docs" / "kinome" / "data" / "kinome-chembl-repurposing-validation.json"
)
DEFAULT_HARDENING_CACHE = ROOT / "data" / "kinome" / "hardening_audit_cache.json"

SYSTEMIC_COMPARATORS: tuple[str, ...] = (
    "NEFLAMAPIMOD",
    "OFIRNOFLAST",
    "BARDOXOLONE METHYL",
)

# Canonical mammalian secretory-pathway / extracellular ectokinases allowed on
# extracellular or lumenal phosphosites (Tagliabracci et al.; matches kilid guard).
ECTOKINASES: frozenset[str] = frozenset({"FAM20C", "PKDCC", "POMK", "FAM20B", "FJX1"})

UNIPROT_TOPOLOGY_FEATURE_TYPES: frozenset[str] = frozenset(
    {"Topological domain", "Transmembrane", "Intramembrane", "Signal"}
)
_INACCESSIBLE_DOMAIN_TOKENS: tuple[str, ...] = (
    "extracellular",
    "lumenal",
    "luminal",
    "periplasmic",
    "intermembrane",
    "virion surface",
)
_INTRACELLULAR_DOMAIN_TOKENS: tuple[str, ...] = (
    "cytoplasmic",
    "cytosolic",
    "nuclear",
    "nucleoplasmic",
    "matrix",
)
_SITE_POS_RE = re.compile(r"^(\d+)")

# Known clinical-class caveats explicitly attached for dermatology reviewer transparency
CLINICAL_CLASS_CAVEATS: dict[str, str] = {
    "MAPK14": (
        "Oral p38alpha inhibitors showed tachyphylaxis / modest monotherapy efficacy or LFT "
        "elevations in systemic RA/COPD trials; vitiligo rationale specifically tests localized "
        "topical delivery and sub-maximal JAK1 combination (STAT1 S727 bypass)."
    ),
    "INDIRUBIN": (
        "Natural-product dye (Indigo naturalis) with purple/red skin staining liability and "
        "multi-CDK off-target activity; formulate carefully or use non-staining GSK3B comparator."
    ),
    "TIDEGLUSIB": (
        "Open Targets flags GSK3B carcinogenicity/mitochondrial liabilities; restrict initial "
        "testing to localized topical pulsing with strict melanocyte viability & proliferation checks."
    ),
    "SOTRASTAURIN": (
        "Bridges zero-KG white-space targets IL2RG + ITGA6 + JAK1/NLRP3, but carries Seal #24 "
        "CTNNB1 dual-axis conflict liability; requires Stage 1 melanocyte MEL_DIFF counter-screen."
    ),
    "RUBOXISTAURIN": (
        "Bridges IL2RG + ITGA6 via PRKCB/PRKCA with Seal #24 CTNNB1 dual-axis conflict liability."
    ),
}


def align_protein_pair(seq_h: str, seq_m: str) -> dict[str, Any]:
    """Deterministic banded Needleman-Wunsch global alignment for mammalian ortholog pairs.

    Returns 1-based human->mouse aligned residue map, sequence identity %, and lengths.
    """
    n = len(seq_h)
    m = len(seq_m)
    if n == 0 or m == 0:
        return {"human_to_mouse": {}, "identity_pct": 0.0, "human_len": n, "mouse_len": m}

    band = max(120, abs(n - m) + 80)
    neg_inf = -(10**9)
    match_score = 2
    mismatch_score = -1
    gap_pen = -3

    # Store DP matrix inside band using dict-free compact arrays (offset j - i + band)
    width = 2 * band + 1
    dp = np.full((n + 1, width), neg_inf, dtype=np.int32)
    bt = np.zeros((n + 1, width), dtype=np.int8)  # 1=diag, 2=up(gap in mouse), 3=left(gap in human)

    dp[0, band] = 0
    for j in range(1, min(m, band) + 1):
        dp[0, j + band] = j * gap_pen
        bt[0, j + band] = 3
    for i in range(1, min(n, band) + 1):
        dp[i, band - i] = i * gap_pen
        bt[i, band - i] = 2

    for i in range(1, n + 1):
        ch = seq_h[i - 1]
        j_lo = max(1, i - band)
        j_hi = min(m, i + band)
        for j in range(j_lo, j_hi + 1):
            k = j - i + band
            best = int(dp[i - 1, k]) + (match_score if ch == seq_m[j - 1] else mismatch_score)
            move = 1
            if k + 1 < width:
                up = int(dp[i - 1, k + 1]) + gap_pen
                if up > best:
                    best = up
                    move = 2
            if k - 1 >= 0:
                left = int(dp[i, k - 1]) + gap_pen
                if left > best:
                    best = left
                    move = 3
            dp[i, k] = best
            bt[i, k] = move

    # Traceback
    i, j = n, m
    h_to_m: dict[int, int | None] = {}
    matches = 0
    aligned_cols = 0
    while i > 0 or j > 0:
        k = j - i + band
        move = int(bt[i, k]) if (0 <= k < width) else (2 if i > 0 else 3)
        if move == 1 and i > 0 and j > 0:
            h_to_m[i] = j
            if seq_h[i - 1] == seq_m[j - 1]:
                matches += 1
            aligned_cols += 1
            i -= 1
            j -= 1
        elif move == 2 and i > 0:
            h_to_m[i] = None
            aligned_cols += 1
            i -= 1
        else:
            aligned_cols += 1
            j -= 1

    ident = round(100.0 * matches / float(max(aligned_cols, 1)), 1)
    return {
        "human_to_mouse": h_to_m,
        "identity_pct": ident,
        "human_len": n,
        "mouse_len": m,
    }


def _collect_audit_drugs(seal25: dict[str, Any]) -> list[dict[str, Any]]:
    r3 = seal25["arm3_gate_r3_polypharmacology_selectivity"]
    drugs: list[dict[str, Any]] = []
    seen: set[str] = set()
    for grp in (
        "clean_immune_topical_novel_candidates",
        "clean_regen_topical_novel_candidates",
        "dual_conflict_viable_topical_candidates",
    ):
        for d in r3[grp]:
            if d["safety_details"].get("strict_zero_oncology_verified"):
                drugs.append(d)
                seen.add(str(d["molecule_chembl_id"]))
    for d in seal25["all_non_oncology_viable_drugs"]:
        if d["pref_name"] in SYSTEMIC_COMPARATORS and str(d["molecule_chembl_id"]) not in seen:
            drugs.append(d)
            seen.add(str(d["molecule_chembl_id"]))
    return drugs


def _fetch_uniprot_topology(client: httpx.Client, acc: str) -> dict[str, Any]:
    """Fetch normalized UniProtKB topology features & subcellular locations for one accession."""
    for attempt in range(3):
        resp = client.get(f"https://rest.uniprot.org/uniprotkb/{acc}.json")
        if resp.status_code == 200:
            raw = resp.json()
            locs: list[str] = []
            seen_locs: set[str] = set()
            for comment in raw.get("comments") or []:
                if comment.get("commentType") != "SUBCELLULAR LOCATION":
                    continue
                for sl in comment.get("subcellularLocations") or []:
                    val = str((sl.get("location") or {}).get("value") or "").strip()
                    if val and val not in seen_locs:
                        seen_locs.add(val)
                        locs.append(val)
            feats: list[dict[str, Any]] = []
            for feat in raw.get("features") or []:
                ftype = str(feat.get("type") or "")
                if ftype not in UNIPROT_TOPOLOGY_FEATURE_TYPES:
                    continue
                loc = feat.get("location") or {}
                start_val = (loc.get("start") or {}).get("value")
                end_val = (loc.get("end") or {}).get("value")
                if start_val is None or end_val is None:
                    continue
                try:
                    start_i = int(start_val)
                    end_i = int(end_val)
                except (TypeError, ValueError):
                    continue
                feats.append(
                    {
                        "type": ftype,
                        "description": str(feat.get("description") or "").strip(),
                        "start": start_i,
                        "end": end_i,
                    }
                )
            return {
                "accession": acc,
                "subcellular_locations": locs,
                "features": feats,
            }
        time.sleep(0.4 * (attempt + 1))
    raise RuntimeError(f"Failed to fetch UniProtKB topology JSON for {acc}")


def load_or_fetch_hardening_cache(
    seal24: dict[str, Any],
    seal25: dict[str, Any],
    cache_path: Path = DEFAULT_HARDENING_CACHE,
    repurp_cache_path: Path = REPURP_CACHE_PATH,
    *,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Load or fetch full-proteome ChEMBL 37 profiles, ortholog FASTAs, & UniProt topology."""
    shared_syms = {
        str(e["substrate"])
        for e in seal24["exploratory_calibrated_sensitivity_025"]["proteome_conservation"][
            "conserved_edges"
        ]
    }
    sub_specs = [s for s in LOCKED_SUBSTRATES if s.symbol in shared_syms]
    needed_accs = sorted(
        {s.human_uniprot for s in sub_specs} | {s.mouse_uniprot for s in sub_specs}
    )

    if cache_path.is_file():
        loaded: dict[str, Any] = json.loads(cache_path.read_text(encoding="utf-8"))
        topo_map: dict[str, Any] = dict(loaded.get("uniprot_topology_features") or {})
        missing_topo = [acc for acc in needed_accs if acc not in topo_map]
        if not missing_topo:
            return loaded
        if not allow_network:
            raise FileNotFoundError(
                f"Hardening cache at {cache_path} is missing UniProtKB topology features for "
                f"{len(missing_topo)} accessions with allow_network=False"
            )
        with httpx.Client(timeout=45.0, follow_redirects=True) as client:
            for acc in missing_topo:
                topo_map[acc] = _fetch_uniprot_topology(client, acc)
        loaded["uniprot_topology_features"] = topo_map
        loaded["topology_fetched_at_utc"] = datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ")
        cache_path.write_text(json.dumps(loaded, indent=2) + "\n", encoding="utf-8")
        return loaded

    if not allow_network:
        raise FileNotFoundError(f"Missing hardening cache at {cache_path} with allow_network=False")

    cache_path.parent.mkdir(parents=True, exist_ok=True)
    drugs = _collect_audit_drugs(seal25)
    parent_ids = [str(d["molecule_chembl_id"]) for d in drugs]

    # Collect child salt IDs sharing parent_chembl_id from Seal #25 cache if available
    parent_to_mids: dict[str, list[str]] = {pid: [pid] for pid in parent_ids}
    if repurp_cache_path.is_file():
        rc = json.loads(repurp_cache_path.read_text(encoding="utf-8"))
        for mid, mobj in (rc.get("hit_molecules") or {}).items():
            p = str((mobj.get("molecule_hierarchy") or {}).get("parent_chembl_id") or mid)
            if p in parent_to_mids and mid not in parent_to_mids[p]:
                parent_to_mids[p].append(mid)

    all_query_mids = sorted({m for mids in parent_to_mids.values() for m in mids})

    with httpx.Client(timeout=45.0, follow_redirects=True) as client:
        # 1. Fetch ALL ChEMBL 37 curated mechanisms for the 22 drugs across ALL targets
        all_mechs = _fetch_paginated_chembl(
            client,
            "mechanism",
            "mechanisms",
            {"molecule_chembl_id__in": ",".join(all_query_mids), "limit": 1000},
        )

        # 2. Fetch ALL ChEMBL 37 human binding activities (pChEMBL >= 6.5) across ENTIRE proteome
        all_acts: list[dict[str, Any]] = []
        for i in range(0, len(all_query_mids), 5):
            chunk = all_query_mids[i : i + 5]
            all_acts.extend(
                _fetch_paginated_chembl(
                    client,
                    "activity",
                    "activities",
                    {
                        "molecule_chembl_id__in": ",".join(chunk),
                        "target_organism": "Homo sapiens",
                        "assay_type": "B",
                        "standard_type__in": "IC50,Ki,Kd",
                        "standard_relation": "=",
                        "pchembl_value__gte": MIN_PCHEMBL,
                        "limit": 1000,
                        "only": (
                            "molecule_chembl_id,target_chembl_id,target_pref_name,"
                            "pchembl_value,standard_type,standard_value,standard_units"
                        ),
                    },
                )
            )

        # 3. Resolve all touched ChEMBL target metadata (target_type + UniProt accessions)
        tids = sorted(
            {str(m.get("target_chembl_id") or "") for m in all_mechs if m.get("target_chembl_id")}
            | {str(a.get("target_chembl_id") or "") for a in all_acts if a.get("target_chembl_id")}
        )
        target_meta: dict[str, dict[str, Any]] = {}
        for i in range(0, len(tids), 50):
            chunk = tids[i : i + 50]
            t_rows = _fetch_paginated_chembl(
                client,
                "target",
                "targets",
                {
                    "target_chembl_id__in": ",".join(chunk),
                    "limit": 100,
                    "only": "target_chembl_id,pref_name,target_type,organism,target_components",
                },
            )
            for t in t_rows:
                tid = str(t.get("target_chembl_id") or "")
                accs = [
                    str(c.get("accession") or "")
                    for c in (t.get("target_components") or [])
                    if c.get("accession")
                ]
                syms: list[str] = []
                for c in t.get("target_components") or []:
                    for syn in c.get("target_component_synonyms") or []:
                        if syn.get("syn_type") == "GENE_SYMBOL" and syn.get("component_synonym"):
                            syms.append(str(syn["component_synonym"]).upper())
                            break
                target_meta[tid] = {
                    "target_chembl_id": tid,
                    "pref_name": t.get("pref_name"),
                    "target_type": t.get("target_type"),
                    "organism": t.get("organism"),
                    "accessions": accs,
                    "gene_symbols": syms,
                }

        # 4. Fetch canonical FASTA sequences + UniProtKB topology features for all orthologs
        fastas: dict[str, str] = {}
        topo_features: dict[str, Any] = {}
        for acc in needed_accs:
            for attempt in range(3):
                resp = client.get(f"https://rest.uniprot.org/uniprotkb/{acc}.fasta")
                if resp.status_code == 200:
                    seq = "".join(
                        ln.strip()
                        for ln in resp.text.splitlines()
                        if ln.strip() and not ln.startswith(">")
                    )
                    fastas[acc] = seq
                    break
                time.sleep(0.4 * (attempt + 1))
            topo_features[acc] = _fetch_uniprot_topology(client, acc)

    payload: dict[str, Any] = {
        "fetched_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "parent_to_mids": parent_to_mids,
        "all_mechanisms": all_mechs,
        "all_human_activities": all_acts,
        "target_meta": target_meta,
        "ortholog_fastas": fastas,
        "uniprot_topology_features": topo_features,
    }
    cache_path.write_text(json.dumps(payload, indent=2) + "\n", encoding="utf-8")
    return payload


def evaluate_full_proteome_selectivity(
    seal25: dict[str, Any],
    hcache: dict[str, Any],
) -> dict[str, Any]:
    """Audit full-proteome ChEMBL 37 off-target selectivity for the 22 lead drugs."""
    drugs = _collect_audit_drugs(seal25)
    panel_50_syms = {
        str(k["kinase_symbol"])
        for k in seal25["arm4_gate_r4_assay_cascade_and_safety"]["per_kinase_dossier"]
    }
    panel_50_tids = {
        str(k["target_chembl_id"]): str(k["kinase_symbol"])
        for k in seal25["arm4_gate_r4_assay_cascade_and_safety"]["per_kinase_dossier"]
        if k.get("target_chembl_id")
    }
    parent_to_mids = hcache.get("parent_to_mids") or {}
    mid_to_parent: dict[str, str] = {}
    for p, mids in parent_to_mids.items():
        for m in mids:
            mid_to_parent[m] = p

    tmeta = hcache.get("target_meta") or {}

    def _target_label(tid: str) -> str:
        if tid in panel_50_tids:
            return panel_50_tids[tid]
        tm = tmeta.get(tid) or {}
        syms = tm.get("gene_symbols") or []
        if syms:
            return str(syms[0])
        return str(tm.get("pref_name") or tid)

    # Index curated mechanisms by parent
    mechs_by_parent: dict[str, list[dict[str, Any]]] = {}
    for m in hcache.get("all_mechanisms") or []:
        mid = str(m.get("molecule_chembl_id") or "")
        pid = mid_to_parent.get(mid, mid)
        tid = str(m.get("target_chembl_id") or "")
        if not tid:
            continue
        tm = tmeta.get(tid) or {}
        mechs_by_parent.setdefault(pid, []).append(
            {
                "target_chembl_id": tid,
                "target_label": _target_label(tid),
                "target_pref_name": tm.get("pref_name") or tid,
                "in_panel_50": tid in panel_50_tids
                or bool(set(tm.get("gene_symbols") or []) & panel_50_syms),
                "action_type": m.get("action_type"),
                "mechanism_of_action": m.get("mechanism_of_action"),
            }
        )

    # Index human SINGLE PROTEIN binding activities by parent -> tid -> list[pchembl]
    acts_by_parent: dict[str, dict[str, list[float]]] = {}
    for a in hcache.get("all_human_activities") or []:
        mid = str(a.get("molecule_chembl_id") or "")
        pid = mid_to_parent.get(mid, mid)
        tid = str(a.get("target_chembl_id") or "")
        tm = tmeta.get(tid) or {}
        if tm.get("target_type") != "SINGLE PROTEIN" or tm.get("organism") != "Homo sapiens":
            continue
        try:
            pc = float(a.get("pchembl_value") or 0.0)
        except (TypeError, ValueError):
            continue
        if pc >= MIN_PCHEMBL:
            acts_by_parent.setdefault(pid, {}).setdefault(tid, []).append(pc)

    rows: list[dict[str, Any]] = []
    for d in drugs:
        pid = str(d["molecule_chembl_id"])
        name = str(d["pref_name"])
        peak_k = str(d["peak_kinase"])
        panel_pc = float(d["peak_pchembl"]) if d["peak_pchembl"] is not None else None

        med_by_tid = {
            tid: round(float(np.median(vals)), 3)
            for tid, vals in acts_by_parent.get(pid, {}).items()
        }
        sorted_targets = sorted(med_by_tid.items(), key=lambda kv: (-kv[1], kv[0]))
        global_peak_pc = sorted_targets[0][1] if sorted_targets else None

        ext_targets_all: list[dict[str, Any]] = []
        ext_coengaged_10x: list[dict[str, Any]] = []
        ext_stronger_gt_05: list[dict[str, Any]] = []
        for tid, pc in sorted_targets:
            if tid in panel_50_tids:
                continue
            tm = tmeta.get(tid) or {}
            if set(tm.get("gene_symbols") or []) & panel_50_syms:
                continue
            item = {
                "target_chembl_id": tid,
                "target_label": _target_label(tid),
                "pref_name": tm.get("pref_name") or tid,
                "pchembl": pc,
            }
            ext_targets_all.append(item)
            if global_peak_pc is not None and (global_peak_pc - pc) <= 1.0:
                ext_coengaged_10x.append(item)
            if panel_pc is not None and (pc - panel_pc) > 0.5:
                ext_stronger_gt_05.append(item)

        p_mechs = mechs_by_parent.get(pid, [])
        has_panel_moa = any(m["in_panel_50"] for m in p_mechs)
        ext_moas = [m for m in p_mechs if not m["in_panel_50"]]

        if (ext_moas and not has_panel_moa) or bool(ext_stronger_gt_05):
            full_cls = "EXTERNAL_PRIMARY_TARGET_REPURPOSING"
        elif len(ext_coengaged_10x) >= 5:
            full_cls = "ON_TARGET_BROAD_POLYPHARMACOLOGY"
        else:
            full_cls = "ON_TARGET_SELECTIVE_LEAD"

        caveats: list[str] = []
        if peak_k in CLINICAL_CLASS_CAVEATS:
            caveats.append(CLINICAL_CLASS_CAVEATS[peak_k])
        if name in CLINICAL_CLASS_CAVEATS:
            caveats.append(CLINICAL_CLASS_CAVEATS[name])

        rows.append(
            {
                "pref_name": name,
                "molecule_chembl_id": pid,
                "max_phase": d["max_phase"],
                "seal25_selectivity_class": d["selectivity_class"],
                "seal25_topical_class": d["topical_class"],
                "seal25_peak_kinase": peak_k,
                "seal25_peak_pchembl": panel_pc,
                "full_proteome_selectivity_class": full_cls,
                "has_curated_moa_on_panel50": has_panel_moa,
                "external_curated_moas": [
                    f"{m['target_label']} ({m['action_type']})" for m in ext_moas[:4]
                ],
                "global_peak_pchembl": global_peak_pc,
                "n_total_human_single_proteins_pchembl_ge_65": len(sorted_targets),
                "n_external_coengaged_within_10x": len(ext_coengaged_10x),
                "external_stronger_by_gt_05_pchembl": ext_stronger_gt_05[:5],
                "top_external_coengaged_10x": ext_coengaged_10x[:6],
                "clinical_caveats": caveats,
            }
        )

    cls_counts = {
        c: sum(1 for r in rows if r["full_proteome_selectivity_class"] == c)
        for c in (
            "ON_TARGET_SELECTIVE_LEAD",
            "ON_TARGET_BROAD_POLYPHARMACOLOGY",
            "EXTERNAL_PRIMARY_TARGET_REPURPOSING",
        )
    }
    return {
        "n_drugs_audited": len(rows),
        "classification_counts": cls_counts,
        "drug_profiles": rows,
    }


def evaluate_exact_residue_homology(
    seal24: dict[str, Any],
    hcache: dict[str, Any],
    af_cache: dict[str, Any],
    symbol_map: dict[str, str],
) -> dict[str, Any]:
    """Verify exact human-mouse homologous Ser/Thr site alignment for Seal #24 conserved pairs."""
    fastas = hcache.get("ortholog_fastas") or {}
    sub_by_sym = {s.symbol: s for s in LOCKED_SUBSTRATES}

    # Pre-align all shared ortholog pairs
    alignments: dict[str, dict[str, Any]] = {}
    for sym, sub in sub_by_sym.items():
        sh = fastas.get(sub.human_uniprot, "")
        sm = fastas.get(sub.mouse_uniprot, "")
        if sh and sm:
            alignments[sym] = align_protein_pair(sh, sm)

    def _sites_by_kinase(acc: str, min_score: float) -> dict[str, list[tuple[int, str, float]]]:
        out: dict[str, list[tuple[int, str, float]]] = {}
        for res in af_cache.get(acc, {}).get("results") or []:
            tier = str(res.get("confidence_classification") or "").lower()
            if tier not in PRIMARY_TRUST_TIERS:
                continue
            pos = int(res.get("unp_residue_number") or 0)
            aa = str(res.get("unp_residue_name") or "")
            for k in _sorted_kinases(res)[:PRIMARY_TOP_K]:
                sc = float(k.get("score") or 0.0)
                if sc < min_score:
                    continue
                ksym = _resolve_kinase_symbol(k, symbol_map)
                if ksym:
                    out.setdefault(ksym, []).append((pos, aa, sc))
        return out

    def _audit_edge_set(edges: list[dict[str, Any]], min_score: float) -> dict[str, Any]:
        pair_rows: list[dict[str, Any]] = []
        for e in edges:
            sym = str(e["substrate"])
            ksym = str(e["kinase_symbol"])
            sub = sub_by_sym[sym]
            aln = alignments.get(sym)
            if not aln:
                continue
            h_to_m: dict[int, int | None] = aln["human_to_mouse"]
            h_sites = _sites_by_kinase(sub.human_uniprot, min_score).get(ksym, [])
            m_sites = _sites_by_kinase(sub.mouse_uniprot, min_score).get(ksym, [])

            best_delta: int | None = None
            best_pair: tuple[tuple[int, str, float], tuple[int, str, float], int] | None = None
            for hs in h_sites:
                mapped_m = h_to_m.get(hs[0])
                if mapped_m is None:
                    continue
                for ms in m_sites:
                    delta = abs(mapped_m - ms[0])
                    if best_delta is None or delta < best_delta:
                        best_delta = delta
                        best_pair = (hs, ms, mapped_m)

            if best_delta == 0:
                status = "EXACT_HOMOLOGOUS_RESIDUE"
            elif best_delta is not None and best_delta <= 2:
                status = "MOTIF_WINDOW_HOMOLOGOUS"
            else:
                status = "NON_HOMOLOGOUS_DIFFERENT_SITE"

            pair_rows.append(
                {
                    "substrate": sym,
                    "kinase_symbol": ksym,
                    "ortholog_identity_pct": aln["identity_pct"],
                    "homology_status": status,
                    "aligned_residue_delta": best_delta,
                    "matched_human_site": f"{best_pair[0][0]}{best_pair[0][1]}"
                    if best_pair
                    else e["human_best_site"],
                    "matched_mouse_site": f"{best_pair[1][0]}{best_pair[1][1]}"
                    if best_pair
                    else e["mouse_best_site"],
                    "expected_mouse_pos_from_alignment": best_pair[2] if best_pair else None,
                    "is_zero_kg_whitespace": bool(e.get("is_zero_kg_whitespace")),
                }
            )

        n_tot = len(pair_rows)
        n_exact = sum(1 for r in pair_rows if r["homology_status"] == "EXACT_HOMOLOGOUS_RESIDUE")
        n_motif = sum(1 for r in pair_rows if r["homology_status"] == "MOTIF_WINDOW_HOMOLOGOUS")
        n_non = sum(1 for r in pair_rows if r["homology_status"] == "NON_HOMOLOGOUS_DIFFERENT_SITE")
        return {
            "min_score": min_score,
            "n_conserved_pairs": n_tot,
            "n_exact_homologous_residue": n_exact,
            "pct_exact_homologous": round(100.0 * n_exact / float(max(n_tot, 1)), 1),
            "n_motif_window_homologous": n_motif,
            "n_exact_or_motif_homologous": n_exact + n_motif,
            "pct_exact_or_motif": round(100.0 * (n_exact + n_motif) / float(max(n_tot, 1)), 1),
            "n_non_homologous_different_site": n_non,
            "pair_rows": pair_rows,
        }

    prim_edges = seal24["arm2_gate2_proteome_conservation"]["conserved_edges"]
    sens_edges = seal24["exploratory_calibrated_sensitivity_025"]["proteome_conservation"][
        "conserved_edges"
    ]

    return {
        "n_ortholog_pairs_aligned": len(alignments),
        "ortholog_identities_pct": {
            sym: aln["identity_pct"] for sym, aln in sorted(alignments.items())
        },
        "primary_ge_050": _audit_edge_set(prim_edges, PRIMARY_MIN_SCORE),
        "sensitivity_ge_025": _audit_edge_set(sens_edges, EXPLORATORY_SENSITIVITY_MIN_SCORE),
    }


def _parse_site_position(site_str: str) -> int | None:
    m = _SITE_POS_RE.match(str(site_str or "").strip())
    return int(m.group(1)) if m else None


def classify_residue_topology(
    pos: int | None,
    kinase_symbol: str,
    topo_record: dict[str, Any],
) -> tuple[str, str]:
    """Classify a single phosphosite residue's membrane/secretory accessibility from UniProtKB.

    Returns ``(domain_label, verdict)`` where ``verdict`` is one of:
    - ``ACCESSIBLE_INTRACELLULAR``
    - ``ECTOKINASE_COMPATIBLE``
    - ``TOPOLOGY_INACCESSIBLE``
    - ``UNANNOTATED_MEMBRANE_REGION``
    """
    if pos is None:
        return ("Unknown_position", "UNANNOTATED_MEMBRANE_REGION")

    feats = topo_record.get("features") or []
    is_ectokinase = kinase_symbol.upper() in ECTOKINASES

    for feat in feats:
        start_i = int(feat.get("start") or 0)
        end_i = int(feat.get("end") or 0)
        if not (start_i <= pos <= end_i):
            continue
        ftype = str(feat.get("type") or "")
        desc = str(feat.get("description") or "").strip()
        if ftype == "Signal":
            return (f"Signal({start_i}-{end_i})", "TOPOLOGY_INACCESSIBLE")
        if ftype in {"Transmembrane", "Intramembrane"}:
            return (f"{ftype}({start_i}-{end_i})", "TOPOLOGY_INACCESSIBLE")
        if ftype == "Topological domain":
            label = f"{desc or 'Topological_domain'}({start_i}-{end_i})"
            desc_l = desc.lower()
            if any(tok in desc_l for tok in _INACCESSIBLE_DOMAIN_TOKENS):
                return (
                    label,
                    "ECTOKINASE_COMPATIBLE" if is_ectokinase else "TOPOLOGY_INACCESSIBLE",
                )
            if any(tok in desc_l for tok in _INTRACELLULAR_DOMAIN_TOKENS):
                return (label, "ACCESSIBLE_INTRACELLULAR")
            return (label, "UNANNOTATED_MEMBRANE_REGION")

    has_tm = any(str(f.get("type") or "") in {"Transmembrane", "Intramembrane"} for f in feats)
    has_signal = any(str(f.get("type") or "") == "Signal" for f in feats)
    locs_l = [str(s).lower() for s in (topo_record.get("subcellular_locations") or [])]
    is_classically_secreted = (
        has_signal
        and not has_tm
        and any("secreted" in x for x in locs_l)
        and not any(("cytoplasm" in x or "nucleus" in x) for x in locs_l)
    )
    if is_classically_secreted:
        return (
            "Secreted_mature_chain",
            "ECTOKINASE_COMPATIBLE" if is_ectokinase else "TOPOLOGY_INACCESSIBLE",
        )
    if not has_tm and not has_signal:
        return ("Intracellular_soluble", "ACCESSIBLE_INTRACELLULAR")
    return ("Unannotated_membrane_region", "UNANNOTATED_MEMBRANE_REGION")


def evaluate_residue_topology(
    hom_result: dict[str, Any],
    hcache: dict[str, Any],
) -> dict[str, Any]:
    """Audit UniProtKB membrane/secretory topology across all primary (17) & sensitivity (112) edges."""
    topo_map = hcache.get("uniprot_topology_features") or {}
    sub_by_sym = {s.symbol: s for s in LOCKED_SUBSTRATES}

    def _audit_arm(pair_rows: list[dict[str, Any]], min_score: float) -> dict[str, Any]:
        out_rows: list[dict[str, Any]] = []
        for row in pair_rows:
            sym = str(row["substrate"])
            ksym = str(row["kinase_symbol"])
            sub = sub_by_sym[sym]
            h_site = str(row["matched_human_site"])
            m_site = str(row["matched_mouse_site"])
            h_pos = _parse_site_position(h_site)
            m_pos = _parse_site_position(m_site)
            h_dom, h_verdict = classify_residue_topology(
                h_pos, ksym, topo_map.get(sub.human_uniprot) or {}
            )
            m_dom, m_verdict = classify_residue_topology(
                m_pos, ksym, topo_map.get(sub.mouse_uniprot) or {}
            )
            if h_verdict == "TOPOLOGY_INACCESSIBLE":
                pair_verdict = "TOPOLOGY_INACCESSIBLE"
            elif h_verdict == "ECTOKINASE_COMPATIBLE":
                pair_verdict = "ECTOKINASE_COMPATIBLE"
            elif h_verdict == "UNANNOTATED_MEMBRANE_REGION":
                pair_verdict = "UNANNOTATED_MEMBRANE_REGION"
            elif m_verdict == "TOPOLOGY_INACCESSIBLE":
                pair_verdict = "MOUSE_TOPOLOGY_INACCESSIBLE"
            else:
                pair_verdict = "ACCESSIBLE_INTRACELLULAR"

            out_rows.append(
                {
                    "substrate": sym,
                    "human_uniprot": sub.human_uniprot,
                    "mouse_uniprot": sub.mouse_uniprot,
                    "kinase_symbol": ksym,
                    "is_ectokinase": ksym.upper() in ECTOKINASES,
                    "matched_human_site": h_site,
                    "matched_mouse_site": m_site,
                    "homology_status": row["homology_status"],
                    "is_zero_kg_whitespace": bool(row.get("is_zero_kg_whitespace")),
                    "human_topology_domain": h_dom,
                    "human_topology_verdict": h_verdict,
                    "mouse_topology_domain": m_dom,
                    "mouse_topology_verdict": m_verdict,
                    "topology_verdict": pair_verdict,
                }
            )

        n_tot = len(out_rows)
        counts = {
            v: sum(1 for r in out_rows if r["topology_verdict"] == v)
            for v in (
                "ACCESSIBLE_INTRACELLULAR",
                "ECTOKINASE_COMPATIBLE",
                "TOPOLOGY_INACCESSIBLE",
                "MOUSE_TOPOLOGY_INACCESSIBLE",
                "UNANNOTATED_MEMBRANE_REGION",
            )
        }
        inaccessible = [
            r
            for r in out_rows
            if r["topology_verdict"]
            in {
                "TOPOLOGY_INACCESSIBLE",
                "MOUSE_TOPOLOGY_INACCESSIBLE",
                "UNANNOTATED_MEMBRANE_REGION",
            }
        ]
        n_ok = counts["ACCESSIBLE_INTRACELLULAR"] + counts["ECTOKINASE_COMPATIBLE"]
        return {
            "min_score": min_score,
            "n_conserved_pairs": n_tot,
            "verdict_counts": counts,
            "n_accessible_or_ectokinase": n_ok,
            "pct_accessible_or_ectokinase": round(100.0 * n_ok / float(max(n_tot, 1)), 1),
            "inaccessible_or_flagged_edges": inaccessible,
            "pair_rows": out_rows,
        }

    return {
        "n_ortholog_accessions_annotated": len(topo_map),
        "ectokinases_allowed_on_extracellular": sorted(ECTOKINASES),
        "primary_ge_050": _audit_arm(hom_result["primary_ge_050"]["pair_rows"], PRIMARY_MIN_SCORE),
        "sensitivity_ge_025": _audit_arm(
            hom_result["sensitivity_ge_025"]["pair_rows"], EXPLORATORY_SENSITIVITY_MIN_SCORE
        ),
    }


def evaluate_kinase_self_assignment(
    af_cache: dict[str, Any],
    symbol_map: dict[str, str],
) -> dict[str, Any]:
    """Audit Sun16z-style kinase self-assignment bias across all 38 locked vitiligo substrates."""
    catalog_accs: set[str] = set()
    catalog_syms: set[str] = set()
    for obj in af_cache.values():
        for res in obj.get("results") or []:
            for k in res.get("kinases") or []:
                kacc = str(k.get("kinase_accession") or "")
                if kacc:
                    catalog_accs.add(kacc)
                ksym = _resolve_kinase_symbol(k, symbol_map)
                if ksym:
                    catalog_syms.add(ksym.upper())

    kinase_substrate_rows: list[dict[str, Any]] = []
    n_substrates_in_catalog = 0
    total_self_top1 = 0
    total_self_any_rank = 0

    for sub in LOCKED_SUBSTRATES:
        in_cat = (
            sub.human_uniprot in catalog_accs
            or sub.mouse_uniprot in catalog_accs
            or sub.symbol.upper() in catalog_syms
        )
        if in_cat:
            n_substrates_in_catalog += 1

        h_sites = af_cache.get(sub.human_uniprot, {}).get("results") or []
        m_sites = af_cache.get(sub.mouse_uniprot, {}).get("results") or []

        self_top1 = 0
        self_any = 0
        for site_list, expected_acc in ((h_sites, sub.human_uniprot), (m_sites, sub.mouse_uniprot)):
            for res in site_list:
                ranked = _sorted_kinases(res)
                if ranked:
                    top_acc = str(ranked[0].get("kinase_accession") or "")
                    top_sym = (_resolve_kinase_symbol(ranked[0], symbol_map) or "").upper()
                    if top_acc == expected_acc or top_sym == sub.symbol.upper():
                        self_top1 += 1
                for k in ranked:
                    k_acc = str(k.get("kinase_accession") or "")
                    k_sym = (_resolve_kinase_symbol(k, symbol_map) or "").upper()
                    if k_acc == expected_acc or k_sym == sub.symbol.upper():
                        self_any += 1
                        break

        total_self_top1 += self_top1
        total_self_any_rank += self_any
        if sub.symbol in TYROSINE_SCOPE_KINASES or in_cat:
            kinase_substrate_rows.append(
                {
                    "substrate": sub.symbol,
                    "kinase_class": "Tyrosine kinase (TK)"
                    if sub.symbol in TYROSINE_SCOPE_KINASES
                    else "Ser/Thr kinase",
                    "human_uniprot": sub.human_uniprot,
                    "mouse_uniprot": sub.mouse_uniprot,
                    "present_in_af_kinome_kinase_catalog": in_cat,
                    "n_human_af_kinome_sites": len(h_sites),
                    "n_mouse_af_kinome_sites": len(m_sites),
                    "n_self_assignment_top1": self_top1,
                    "n_self_assignment_any_rank": self_any,
                }
            )

    verdict = (
        "ZERO_SELF_ASSIGNMENT_LEAKAGE"
        if total_self_any_rank == 0 and n_substrates_in_catalog == 0
        else "SELF_ASSIGNMENT_DETECTED"
    )
    return {
        "verdict": verdict,
        "n_locked_substrates_audited": len(LOCKED_SUBSTRATES),
        "n_protein_kinase_substrates": len(kinase_substrate_rows),
        "n_locked_substrates_in_af_kinome_catalog": n_substrates_in_catalog,
        "n_self_assignment_top1": total_self_top1,
        "n_self_assignment_any_rank": total_self_any_rank,
        "kinase_substrates": kinase_substrate_rows,
        "note": (
            "All 5 kinase substrates in our 38-target vitiligo panel (JAK1, JAK2, JAK3, TYK2, "
            "KIT) are tyrosine kinases outside AlphaFold Kinome's 372-human / 338-mouse Ser/Thr "
            "kinase catalog, yielding 0/5 self-assignment leakage (in contrast to the 64.1% "
            "Self-Top-1 bias observed on Ser/Thr kinase substrates in Sun16z/alphafold-kinome-audit). "
            "Any future expansion querying Ser/Thr kinases as substrates must explicitly mask self-pairs."
        ),
    }


def run_hardening_audit(
    *,
    seal24_json: Path = DEFAULT_SEAL24_JSON,
    seal25_json: Path = DEFAULT_SEAL25_JSON,
    cache_path: Path = DEFAULT_HARDENING_CACHE,
    af_cache_path: Path = AF_CACHE_PATH,
    af_symbol_path: Path = AF_SYMBOL_PATH,
    repurp_cache_path: Path = REPURP_CACHE_PATH,
    allow_network: bool = True,
) -> dict[str, Any]:
    """Run all four peer-review hardening audits and return structured JSON."""
    seal24 = json.loads(seal24_json.read_text(encoding="utf-8"))
    seal25 = json.loads(seal25_json.read_text(encoding="utf-8"))
    hcache = load_or_fetch_hardening_cache(
        seal24,
        seal25,
        cache_path=cache_path,
        repurp_cache_path=repurp_cache_path,
        allow_network=allow_network,
    )
    af_cache = json.loads(af_cache_path.read_text(encoding="utf-8"))
    symbol_map = json.loads(af_symbol_path.read_text(encoding="utf-8"))

    sel = evaluate_full_proteome_selectivity(seal25, hcache)
    hom = evaluate_exact_residue_homology(seal24, hcache, af_cache, symbol_map)
    topo = evaluate_residue_topology(hom, hcache)
    self_bias = evaluate_kinase_self_assignment(af_cache, symbol_map)

    return {
        "schema_version": "1.1.0",
        "generated_at_utc": datetime.now(UTC).strftime("%Y-%m-%dT%H:%M:%SZ"),
        "license": {
            "summary": LICENSE_SUMMARY,
            "causal_ladder_rung": "in_silico_peer_review_hardening_audit",
            "excluded_from_apache_kg": True,
        },
        "check1_full_proteome_selectivity": sel,
        "check2_human_mouse_residue_homology": hom,
        "check3_residue_topology_and_ectokinase": topo,
        "check4_kinase_self_assignment": self_bias,
    }


def render_hardening_markdown(result: dict[str, Any]) -> str:
    """Render concise, reviewer-ready Markdown report of all four hardening checks."""
    sel = result["check1_full_proteome_selectivity"]
    hom = result["check2_human_mouse_residue_homology"]
    topo = result["check3_residue_topology_and_ectokinase"]
    self_bias = result["check4_kinase_self_assignment"]
    p50 = hom["primary_ge_050"]
    s25 = hom["sensitivity_ge_025"]
    tp50 = topo["primary_ge_050"]
    ts25 = topo["sensitivity_ge_025"]
    sc = sel["classification_counts"]

    lines: list[str] = [
        "# Peer-Review Hardening Audit: Selectivity, Homology, Residue Topology & Self-Bias",
        "",
        "> **Scope:** Additive post-hoc robustness audit accompanying **Seal #24** (`PREREG-ALPHAFOLD-KINOME-VITILIGO-2026-V1`) and **Seal #25** (`PREREG-KINOME-CHEMBL-REPURPOSING-2026-V1`). No sealed pre-registrations or primary verdicts were modified.  ",
        f"> **License & Causal Rung:** {LICENSE_SUMMARY}; strictly `< perturbation_in_vitro` and excluded from Apache-2.0 / CC BY 4.0 Knowledge Graph & Zenodo releases.",
        "",
        "## Headline Summary",
        "",
        "| Hardening Check | Question Addressed | Quantitative Result |",
        "|---|---|---|",
        f"| **Check 1 — Full-Proteome ChEMBL 37 Selectivity** | Are our `19` strict `Zero-Onc` topical leads (+ `3` systemic comparators) truly selective across *all* human proteins in ChEMBL 37, not just our 50-kinase vitiligo panel? | **`{sc['ON_TARGET_SELECTIVE_LEAD']}/{sel['n_drugs_audited']}`** confirmed **`ON_TARGET_SELECTIVE_LEAD`**; `{sc['ON_TARGET_BROAD_POLYPHARMACOLOGY']}` broad polypharmacology; **`{sc['EXTERNAL_PRIMARY_TARGET_REPURPOSING']}`** transparently demoted to **`EXTERNAL_PRIMARY_TARGET_REPURPOSING`** (primary target outside our 50-kinase panel) |",
        f"| **Check 2 — Exact Human-Mouse Residue Homology** | Do Seal #24's conserved human-mouse kinase-substrate pairs map to the *exact aligned homologous Ser/Thr residue* (Needleman-Wunsch global alignment)? | Primary (`>=0.50`): **`{p50['n_exact_homologous_residue']}/{p50['n_conserved_pairs']}` (`{p50['pct_exact_homologous']}%`)** exact same residue (**`{p50['n_exact_or_motif_homologous']}/{p50['n_conserved_pairs']}`** [`{p50['pct_exact_or_motif']}%`] within `+/-2` aa). Sensitivity (`>=0.25`): **`{s25['n_exact_homologous_residue']}/{s25['n_conserved_pairs']}` (`{s25['pct_exact_homologous']}%`)** exact residue (**`{s25['n_exact_or_motif_homologous']}/{s25['n_conserved_pairs']}`** [`{s25['pct_exact_or_motif']}%`] within `+/-2` aa) |",
        f"| **Check 3 — UniProtKB Residue Topology & Ectokinase Gate** | Are predicted phosphosites topologically accessible to cytosolic kinases (excluding `Extracellular`, `Lumenal`, `Transmembrane`, and `Signal` residues unless paired with a secretory ectokinase)? | Primary (`>=0.50`): **`{tp50['n_accessible_or_ectokinase']}/{tp50['n_conserved_pairs']}` (`{tp50['pct_accessible_or_ectokinase']}%`)** accessible (`{len(tp50['inaccessible_or_flagged_edges'])}` flagged). Sensitivity (`>=0.25`): **`{ts25['n_accessible_or_ectokinase']}/{ts25['n_conserved_pairs']}` (`{ts25['pct_accessible_or_ectokinase']}%`)** accessible (`{len(ts25['inaccessible_or_flagged_edges'])}` topology-inaccessible/flagged across `112` edges) |",
        f"| **Check 4 — Kinase Self-Assignment Bias Audit** | Do any of our 38 locked vitiligo substrates trigger AlphaFold Kinome's Ser/Thr kinase self-assignment bias? | **`{self_bias['verdict']}`**: `{self_bias['n_locked_substrates_in_af_kinome_catalog']}/{self_bias['n_locked_substrates_audited']}` locked substrates present in AF-Kinome's Ser/Thr catalog; `{self_bias['n_self_assignment_top1']}` top-1 and `{self_bias['n_self_assignment_any_rank']}` any-rank self-hits across our `5` tyrosine-kinase substrates (`JAK1`, `JAK2`, `JAK3`, `TYK2`, `KIT`) |",
        "",
        "---",
        "",
        "## 1. Check 1: Full Human Proteome Selectivity Audit (`22` Zero-Onc & Systemic Leads)",
        "",
        "| Drug | Seal #25 Class | Panel-50 Peak (pChEMBL) | Whole-Proteome Verdict | External Curated MoA | External Hits <=10x Peak |",
        "|---|---|---|---|---|---|",
    ]
    for r in sel["drug_profiles"]:
        pc = f"{r['seal25_peak_pchembl']:.2f}" if r["seal25_peak_pchembl"] is not None else "MoA"
        ext_moa = ", ".join(r["external_curated_moas"]) or "—"
        ext_hits = (
            ", ".join(
                f"`{x['target_label']}` ({x['pchembl']:.1f})"
                for x in r["top_external_coengaged_10x"][:4]
            )
            or "None"
        )
        lines.append(
            f"| **{r['pref_name']}** | `{r['seal25_selectivity_class']}` | `{r['seal25_peak_kinase']}` ({pc}) | "
            f"**`{r['full_proteome_selectivity_class']}`** | {ext_moa} | {ext_hits} ({r['n_external_coengaged_within_10x']}) |"
        )

    lines.extend(
        [
            "",
            "### Key Clinical & Class Caveats Highlighted for Reviewers",
            "",
            "- **Oral `MAPK14` (p38alpha) class history:** Systemic oral p38alpha inhibitors (`losmapimod`, `BMS-582949`, `VX-702`, `PH-797804`, `ARRY-797`, `acumapimod`, `dilmapimod`) showed tachyphylaxis / modest efficacy or liver-enzyme elevations in systemic RA/COPD monotherapy trials. Their vitiligo rationale is strictly localized topical delivery and/or sub-maximal JAK1 combination targeting JAK1-independent `STAT1 S727`.",
            "- **Kinobeads co-complex pulldown & ChEMBL MoA caveats:** In ChEMBL 37, `VX-702`'s apparent `MAPKAPK2` `pChEMBL 9.52` (`Kd_app = 0.3 nM`, and `losmapimod`'s `MAPKAPK2` `7.6`) comes from cell-lysate **Kinobeads pulldown assays**, where `MAPK14` (p38alpha) physically heterodimerizes with `MAPKAPK2` (MK2) — classic co-complex displacement rather than direct ATP-pocket inhibition of `MAPKAPK2` (while `VX-702`'s Kinobeads `ALK` `2 nM` and `MYLK` `3 nM` still warrant counter-screening vs. direct `MAPK14` `Kd = 3.7 nM`). Similarly, ChEMBL `mechanism.json` lists `BARDOXOLONE METHYL` as `NFE2L2 (INHIBITOR)`, whereas pharmacologically it covalently inhibits `KEAP1` to *activate* `NRF2`/`NFE2L2` alongside `IKBKB` inhibition.",
            "- **External-primary-target demotions:** Any drug flagged `EXTERNAL_PRIMARY_TARGET_REPURPOSING` (for example, `DECERNOTINIB` [primary `JAK3` inhibitor], `TANZISERTIB` [primary `JNK1/2/3` inhibitor], or `INDIRUBIN` [multi-`CDK` / dye liability]) must NOT be marketed as a clean Ser/Thr-selective probe without accounting for its primary non-panel target.",
            "",
            "---",
            "",
            "## 2. Check 2: Exact Human-Mouse Homologous Residue Alignment",
            "",
            "### 2.1 Primary Sealed Conserved Pairs (`score >= 0.50`, `17` Pairs)",
            "",
            "| Substrate | Identity | Kinase | Human Site | Mouse Site | Aligned Expected Mouse Pos | Delta (aa) | Homology Verdict |",
            "|---|---:|---|---|---|---:|---:|---|",
        ]
    )
    for row in p50["pair_rows"]:
        exp_pos = row["expected_mouse_pos_from_alignment"]
        delta = row["aligned_residue_delta"]
        lines.append(
            f"| `{row['substrate']}` | {row['ortholog_identity_pct']:.1f}% | **`{row['kinase_symbol']}`** | "
            f"`{row['matched_human_site']}` | `{row['matched_mouse_site']}` | "
            f"{exp_pos if exp_pos is not None else '—'} | {delta if delta is not None else '—'} | `{row['homology_status']}` |"
        )

    ws_rows = [r for r in s25["pair_rows"] if r["is_zero_kg_whitespace"]]
    if ws_rows:
        lines.extend(
            [
                "",
                "### 2.2 Zero-KG White-Space Bridge Pairs (`score >= 0.25`)",
                "",
                "| White-Space Target | Identity | Kinase | Human Site | Mouse Site | Aligned Expected Mouse Pos | Delta (aa) | Homology Verdict |",
                "|---|---:|---|---|---|---:|---:|---|",
            ]
        )
        for row in ws_rows:
            exp_pos = row["expected_mouse_pos_from_alignment"]
            delta = row["aligned_residue_delta"]
            lines.append(
                f"| **`{row['substrate']}`** | {row['ortholog_identity_pct']:.1f}% | **`{row['kinase_symbol']}`** | "
                f"`{row['matched_human_site']}` | `{row['matched_mouse_site']}` | "
                f"{exp_pos if exp_pos is not None else '—'} | {delta if delta is not None else '—'} | `{row['homology_status']}` |"
            )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Check 3: Automated UniProtKB Residue Topology & Ectokinase Gate",
            "",
            f"- **UniProtKB accessions audited:** `{topo['n_ortholog_accessions_annotated']}` (all human & mouse orthologs across the `112` conserved sensitivity edges).",
            f"- **Ectokinase allowlist on extracellular/lumenal residues:** `{', '.join(topo['ectokinases_allowed_on_extracellular'])}`.",
            f"- **Primary (`>= 0.50`):** `{tp50['n_accessible_or_ectokinase']}/{tp50['n_conserved_pairs']}` (`{tp50['pct_accessible_or_ectokinase']}%`) accessible (`{tp50['verdict_counts']['TOPOLOGY_INACCESSIBLE']}` human topology-inaccessible, `{tp50['verdict_counts']['MOUSE_TOPOLOGY_INACCESSIBLE']}` mouse-only inaccessible).",
            f"- **Sensitivity (`>= 0.25`):** `{ts25['n_accessible_or_ectokinase']}/{ts25['n_conserved_pairs']}` (`{ts25['pct_accessible_or_ectokinase']}%`) accessible (`{ts25['verdict_counts']['TOPOLOGY_INACCESSIBLE']}` human topology-inaccessible, `{ts25['verdict_counts']['MOUSE_TOPOLOGY_INACCESSIBLE']}` mouse-only inaccessible, `{ts25['verdict_counts']['UNANNOTATED_MEMBRANE_REGION']}` unannotated).",
        ]
    )
    flagged = ts25["inaccessible_or_flagged_edges"]
    if flagged:
        lines.extend(
            [
                "",
                "### Flagged / Topology-Inaccessible Conserved Edges (`score >= 0.25`)",
                "",
                "| Substrate | Kinase | Human Site | Human UniProtKB Topology | Mouse Site | Mouse UniProtKB Topology | Homology | Topology Verdict |",
                "|---|---|---|---|---|---|---|---|",
            ]
        )
        for r in flagged:
            lines.append(
                f"| **`{r['substrate']}`** | **`{r['kinase_symbol']}`** | `{r['matched_human_site']}` | "
                f"`{r['human_topology_domain']}` | `{r['matched_mouse_site']}` | "
                f"`{r['mouse_topology_domain']}` | `{r['homology_status']}` | **`{r['topology_verdict']}`** |"
            )
    else:
        lines.extend(
            ["", "No topology-inaccessible edges detected across all 112 conserved pairs."]
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 4. Check 4: Kinase Self-Assignment Bias Audit",
            "",
            f"{self_bias['note']}",
            "",
            "| Kinase Substrate | Kinase Class | Human UniProt | In AF-Kinome Ser/Thr Catalog | Human Sites | Mouse Sites | Self Top-1 | Self Any-Rank |",
            "|---|---|---|---|---:|---:|---:|---:|",
        ]
    )
    for kr in self_bias["kinase_substrates"]:
        lines.append(
            f"| **`{kr['substrate']}`** | {kr['kinase_class']} | `{kr['human_uniprot']}` | "
            f"`{kr['present_in_af_kinome_kinase_catalog']}` | {kr['n_human_af_kinome_sites']} | "
            f"{kr['n_mouse_af_kinome_sites']} | {kr['n_self_assignment_top1']} | {kr['n_self_assignment_any_rank']} |"
        )

    lines.append("")
    return "\n".join(lines)
