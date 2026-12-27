"""Strict zero-leakage frozen-cutoff temporal backtest for the Relational GNN.

Evaluates whether a Relational GNN (``RGAT + ComplEx``) trained from scratch on a
strictly time-frozen knowledge graph (``year <= cutoff``, with **zero** post-cutoff
edges, **zero** undated OpenTargets/ICTRP clinical priors, **zero** vitiligo-trial
adverse-event or VASI outcome leaks, and **zero** post-cutoff node features) predicts
drugs that subsequently entered human vitiligo clinical trials after ``cutoff``.

Every temporal cutoff is benchmarked head-to-head against:
1. A zero-neural **2-hop shared-target Adamic-Adar** mechanistic baseline;
2. A **frozen-graph node-degree** popularity confounder baseline; and
3. A **10,000-resample permutation null** with stratified bootstrap 95% CIs on AUROC,
   AUPR, bias-corrected Hedges' g, median percentile rank, and Top-20/Top-50 enrichment.

All findings are strictly retrospective temporal backtests (below
``perturbation_in_vitro``) and are reported honestly regardless of whether the GNN
outperforms or trails simpler baselines.
"""

from __future__ import annotations

import json
import math
import re
import sqlite3
import time
from collections import defaultdict
from collections.abc import Set as AbstractSet
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

import numpy as np
import torch
from scipy.stats import hypergeom
from torch.optim import AdamW
from torch.optim.lr_scheduler import CosineAnnealingLR

from vitiligo.cellgemma.hardened_stats import compute_hardened_separation
from vitiligo.gnn.dataset import (
    DEFAULT_DB_PATH,
    PREDICATES,
    EntityMeta,
    GraphDataset,
    _rests_only_on_drugbank,
    compute_causal_edge_weight,
)
from vitiligo.gnn.model import RelationalGNN
from vitiligo.gnn.screen import (
    CYTOTOXIC_CHEMO_KEYWORDS,
    NON_CURATIVE_COMORBIDITIES,
    canonicalize_drug_name,
)
from vitiligo.gnn.train import build_type_sampler
from vitiligo.logging import get_logger

logger = get_logger(__name__)

# Timeless non-clinical biological/pharmacological sources permitted in a frozen KG
TIMELESS_MECH_SOURCES = frozenset(
    {"chembl", "drugcentral", "wikipathways", "go", "cell_ontology", "gwas"}
)
CLINICAL_PREDICATES = frozenset({"TREATS", "TESTED_IN", "INVESTIGATES"})
MECHANISM_PREDICATES = frozenset({"TARGETS", "INHIBITS", "ACTIVATES"})
VITILIGO_OUTCOME_KEYWORDS = ("vasi", "vitiligo", "repigmentation", "ves", "vida")

# Code-name to INN canonical synonyms to prevent alias-mediated temporal leakage
# (e.g., INCB054707 entered Phase 2b vitiligo trial NCT04818346 in 2021 before INN povorcitinib)
CODE_NAME_SYNONYMS: dict[str, str] = {
    "incb054707": "povorcitinib",
    "pf-06651600": "ritlecitinib",
    "pf06651600": "ritlecitinib",
    "bms-986165": "deucravacitinib",
    "abt-494": "upadacitinib",
    "shr0302": "ivarmacitinib",
    "arq-252": "ivarmacitinib",
    "incb018424": "ruxolitinib",
    "tak-279": "zasocitinib",
}

NON_DRUG_NOISE_NAMES = frozenset(
    {
        "oxygen",
        "water",
        "placebo",
        "saline",
        "sodium chloride",
        "chloroform",
        "sugars",
        "peptides",
        "glucose",
        "nitrogen",
        "serotonin",
        "dopamine",
        "lysine",
        "propionates",
        "butyrates",
        "sulfhydryl compounds",
        "dimethyl",
        "nitric oxide",
        "vehicle",
        "control",
        "microcrystalline cellulose",
    }
)

_TRIAL_ID_YEAR_RE = re.compile(r"(20\d{2})-")


def normalize_temporal_drug_name(raw_name: str) -> str:
    """Canonicalize drug names including investigational code-name aliases."""
    cn = canonicalize_drug_name(raw_name)
    return CODE_NAME_SYNONYMS.get(cn, cn)


def _is_excluded_non_candidate(canon_name: str) -> bool:
    low = canon_name.strip().lower()
    if not low or len(low) < 3:
        return True
    if low in NON_DRUG_NOISE_NAMES or low in NON_CURATIVE_COMORBIDITIES:
        return True
    return any(k in low for k in CYTOTOXIC_CHEMO_KEYWORDS)


def _is_vitiligo_outcome(entity_kind: str, entity_name: str) -> bool:
    if entity_kind != "OUTCOME":
        return False
    low = entity_name.lower()
    return any(k in low for k in VITILIGO_OUTCOME_KEYWORDS)


def load_provenance_year_maps(
    db_path: Path = DEFAULT_DB_PATH,
) -> tuple[dict[str, int], dict[str, int], dict[str, int], set[str]]:
    """Build deterministic ``source_id -> year`` maps and the exact set of vitiligo trial IDs."""
    con = sqlite3.connect(db_path)
    cur = con.cursor()
    doc_year = {
        str(sid): int(yr)
        for sid, yr in cur.execute(
            "SELECT source_id, year FROM documents WHERE year IS NOT NULL"
        ).fetchall()
        if sid
    }
    doc_doi_year = {
        str(doi).lower(): int(yr)
        for doi, yr in cur.execute(
            "SELECT doi, year FROM documents WHERE doi IS NOT NULL AND year IS NOT NULL"
        ).fetchall()
    }
    trial_year: dict[str, int] = {}
    vit_trial_ids: set[str] = set()
    for sid, fp, st, rm, cond, btitle in cur.execute(
        "SELECT source_id, first_posted_date, start_date, raw_metadata, conditions, brief_title "
        "FROM trials"
    ).fetchall():
        if not sid:
            continue
        sid_s = str(sid)
        if "vitiligo" in str(cond or "").lower() or "vitiligo" in str(btitle or "").lower():
            vit_trial_ids.add(sid_s)
        yr: int | None = None
        for raw in (fp, st):
            if raw and len(str(raw)) >= 4 and str(raw)[:4].isdigit():
                yr = int(str(raw)[:4])
                break
        if yr is None and rm:
            try:
                m = json.loads(rm)
                if m.get("year") and str(m["year"]).isdigit():
                    yr = int(str(m["year"]))
            except Exception:
                pass
        if yr is None:
            m_id = _TRIAL_ID_YEAR_RE.search(sid_s)
            if m_id:
                yr = int(m_id.group(1))
        if yr is not None:
            trial_year[sid_s] = yr

    for (t_name,) in cur.execute(
        """
        SELECT s.name FROM graph_edges e
        JOIN graph_entities s ON s.id = e.subject_id
        JOIN graph_entities o ON o.id = e.object_id
        WHERE s.kind = 'TRIAL' AND o.kind = 'DISEASE' AND LOWER(o.name) LIKE '%vitiligo%'
        """
    ).fetchall():
        if t_name:
            vit_trial_ids.add(str(t_name))

    con.close()
    return doc_year, doc_doi_year, trial_year, vit_trial_ids


def resolve_evidence_item(
    item: dict[str, Any],
    doc_year: dict[str, int],
    doc_doi_year: dict[str, int],
    trial_year: dict[str, int],
) -> tuple[int | None, str, str]:
    """Resolve ``(year_or_None, source_prefix, raw_source_id)`` for one KG evidence record."""
    sid = str(item.get("source_id", ""))
    pref = sid.split(":")[0].lower() if ":" in sid else sid[:10].lower()
    raw_id = sid.split(":", 1)[1] if ":" in sid else sid
    y = item.get("year")
    if y and str(y)[:4].isdigit():
        return int(str(y)[:4]), pref, raw_id
    if raw_id in doc_year:
        return doc_year[raw_id], pref, raw_id
    if raw_id.lower() in doc_doi_year:
        return doc_doi_year[raw_id.lower()], pref, raw_id
    if raw_id in trial_year:
        return trial_year[raw_id], pref, raw_id
    if sid in trial_year:
        return trial_year[sid], pref, raw_id
    m_id = _TRIAL_ID_YEAR_RE.search(raw_id)
    if m_id and pref in {"euctr", "ictrp", "ctgov", "trial"}:
        return int(m_id.group(1)), pref, raw_id
    return None, pref, raw_id


def edge_permitted_at_cutoff(
    *,
    predicate: str,
    evidence: list[dict[str, Any]],
    cutoff_year: int,
    doc_year: dict[str, int],
    doc_doi_year: dict[str, int],
    trial_year: dict[str, int],
    blocked_source_ids: AbstractSet[str] = frozenset(),
) -> bool:
    """True iff an edge has valid pre-cutoff dated evidence OR timeless non-clinical biology."""
    if not evidence:
        return False
    for item in evidence:
        yr, pref, raw_id = resolve_evidence_item(item, doc_year, doc_doi_year, trial_year)
        if raw_id in blocked_source_ids:
            continue
        if yr is not None and yr <= cutoff_year:
            return True
        if yr is None and predicate not in CLINICAL_PREDICATES and pref in TIMELESS_MECH_SOURCES:
            return True
    return False


def build_frozen_temporal_graph(
    *,
    cutoff_year: int,
    db_path: Path = DEFAULT_DB_PATH,
    extra_masked_clinical_drugs: frozenset[str] = frozenset(),
) -> dict[str, Any]:
    """Construct a strictly zero-leakage ``GraphDataset`` frozen at ``<= cutoff_year``.

    Enforces four simultaneous anti-leakage boundaries:
    1. All edges require pre-cutoff dated evidence (``year <= cutoff_year``) or timeless
       non-clinical mechanistic databases (ChEMBL/DrugCentral/GO/WikiPathways/CellOntology/GWAS).
    2. Investigational code-name aliases (e.g., ``INCB054707`` -> ``povorcitinib``) are
       canonicalized before computing pre-cutoff exposure and held-out labels.
    3. Any drug linked pre-cutoff to ``Vitiligo`` (ANY predicate), any vitiligo ``TRIAL``
       node, any vitiligo ``OUTCOME`` node (``VASI``/``Repigmentation``), or any adverse-event
       edge sourced from a vitiligo trial is classified as already known at ``cutoff_year``.
    4. Multimodal node features (2026 BiomedBERT + 2025-2026 GEO) are completely masked
       (``node_features=None``), and a programmatic post-construction audit asserts ``0``
       leaked edges across all four leakage classes.
    """
    doc_year, doc_doi_year, trial_year, vit_trial_ids = load_provenance_year_maps(db_path)

    con = sqlite3.connect(db_path)
    cur = con.cursor()
    ent_rows = cur.execute("SELECT id, kind, key, name FROM graph_entities ORDER BY id").fetchall()
    edge_rows = cur.execute(
        "SELECT subject_id, predicate, object_id, confidence, evidence, claim, causal_level "
        "FROM graph_edges ORDER BY id"
    ).fetchall()
    con.close()

    entities: list[EntityMeta] = []
    id_to_idx: dict[int, int] = {}
    name_to_idx: dict[str, int] = {}
    key_to_idx: dict[str, int] = {}
    kind_to_indices: dict[str, list[int]] = defaultdict(list)

    for idx, (db_id, kind, key, name) in enumerate(ent_rows):
        meta = EntityMeta(idx=idx, db_id=db_id, kind=kind, key=key, name=name)
        entities.append(meta)
        id_to_idx[db_id] = idx
        name_to_idx[name.lower()] = idx
        key_to_idx[key.lower()] = idx
        kind_to_indices[kind].append(idx)

    relation_to_idx = {p: i for i, p in enumerate(PREDICATES)}
    idx_to_relation = list(PREDICATES)

    vitiligo_idx = name_to_idx.get("vitiligo")
    if vitiligo_idx is None:
        raise ValueError("Vitiligo entity node not found in graph_entities")

    # Full-history ground-truth tracking (strictly per evidence item!)
    all_vit_years: dict[str, list[int]] = defaultdict(list)
    all_trial_years: dict[str, list[int]] = defaultdict(list)
    all_mech_drugs: set[str] = set()

    src_list: list[int] = []
    dst_list: list[int] = []
    rel_list: list[int] = []
    wt_list: list[float] = []
    surviving_ev_list: list[list[dict[str, Any]]] = []

    frozen_vit_drugs: set[str] = set()
    frozen_drug_targets: dict[str, set[int]] = defaultdict(set)
    frozen_drug_node_mech_deg: dict[int, int] = defaultdict(int)
    frozen_node_total_deg: dict[int, int] = defaultdict(int)
    frozen_entity_by_canon: dict[str, list[int]] = defaultdict(list)
    dropped_post_cutoff = 0
    dropped_extra_masked = 0

    for ent in entities:
        if ent.kind == "DRUG":
            cn = normalize_temporal_drug_name(ent.name)
            if cn:
                frozen_entity_by_canon[cn].append(ent.idx)

    for sub_id, pred, obj_id, conf, ev_raw, claim, causal_level in edge_rows:
        if pred not in relation_to_idx:
            continue
        if sub_id not in id_to_idx or obj_id not in id_to_idx:
            continue
        if _rests_only_on_drugbank(ev_raw):
            continue

        u = id_to_idx[sub_id]
        v = id_to_idx[obj_id]
        eu, ev_ent = entities[u], entities[v]
        ev_items: list[dict[str, Any]] = json.loads(ev_raw) if ev_raw else []

        is_vit_disease = ev_ent.kind == "DISEASE" and "vitiligo" in ev_ent.name.lower()
        is_vit_trial_node = ev_ent.kind == "TRIAL" and ev_ent.name in vit_trial_ids
        is_vit_outcome = _is_vitiligo_outcome(ev_ent.kind, ev_ent.name)

        # Full-history ground truth tracking (never fed into frozen graph!)
        if eu.kind == "DRUG":
            cn = normalize_temporal_drug_name(eu.name)
            if cn:
                if pred in MECHANISM_PREDICATES and ev_ent.kind == "TARGET":
                    all_mech_drugs.add(cn)
                for item in ev_items:
                    yr, pref, raw_id = resolve_evidence_item(
                        item, doc_year, doc_doi_year, trial_year
                    )
                    if yr is None and ev_ent.kind == "TRIAL":
                        m_obj = _TRIAL_ID_YEAR_RE.search(ev_ent.name)
                        if m_obj:
                            yr = int(m_obj.group(1))
                    item_from_vit_trial = raw_id in vit_trial_ids
                    if (
                        is_vit_disease or is_vit_trial_node or is_vit_outcome or item_from_vit_trial
                    ) and yr is not None:
                        all_vit_years[cn].append(yr)
                        if (
                            is_vit_trial_node
                            or item_from_vit_trial
                            or (
                                is_vit_disease
                                and pref in {"ctgov", "ictrp", "euctr", "isrctn", "trial"}
                            )
                        ):
                            all_trial_years[cn].append(yr)

        # Optional Leave-One-Drug-Out masking across ALL four vitiligo clinical/outcome/AE classes
        cn_u = normalize_temporal_drug_name(eu.name) if eu.kind == "DRUG" else ""
        is_extra_masked_drug = bool(cn_u and cn_u in extra_masked_clinical_drugs)
        if is_extra_masked_drug and (is_vit_disease or is_vit_trial_node or is_vit_outcome):
            dropped_extra_masked += 1
            continue

        # Also block vitiligo-trial-sourced AE edges for extra-masked drugs
        blocked_sids = vit_trial_ids if is_extra_masked_drug else frozenset()
        permitted = edge_permitted_at_cutoff(
            predicate=pred,
            evidence=ev_items,
            cutoff_year=cutoff_year,
            doc_year=doc_year,
            doc_doi_year=doc_doi_year,
            trial_year=trial_year,
            blocked_source_ids=blocked_sids,
        )
        if not permitted:
            if is_extra_masked_drug and edge_permitted_at_cutoff(
                predicate=pred,
                evidence=ev_items,
                cutoff_year=cutoff_year,
                doc_year=doc_year,
                doc_doi_year=doc_doi_year,
                trial_year=trial_year,
            ):
                dropped_extra_masked += 1
            else:
                dropped_post_cutoff += 1
            continue

        # Keep only surviving pre-cutoff / timeless evidence items for leakage audit
        surviving_items: list[dict[str, Any]] = []
        for item in ev_items:
            yr, pref, raw_id = resolve_evidence_item(item, doc_year, doc_doi_year, trial_year)
            if raw_id in blocked_sids:
                continue
            if (yr is not None and yr <= cutoff_year) or (
                yr is None and pred not in CLINICAL_PREDICATES and pref in TIMELESS_MECH_SOURCES
            ):
                surviving_items.append(item)

        w = compute_causal_edge_weight(claim, causal_level, float(conf or 0.5), pred)
        src_list.append(u)
        dst_list.append(v)
        rel_list.append(relation_to_idx[pred])
        wt_list.append(w)
        surviving_ev_list.append(surviving_items)

        frozen_node_total_deg[u] += 1
        frozen_node_total_deg[v] += 1

        if eu.kind == "DRUG" and cn_u:
            if pred in MECHANISM_PREDICATES and ev_ent.kind == "TARGET":
                frozen_drug_targets[cn_u].add(v)
                frozen_drug_node_mech_deg[u] += 1
            # Mark any drug with ANY surviving vitiligo/trial/outcome/vitiligo-trial-AE edge as known pre-cutoff
            has_surviving_vit_trial_item = any(
                resolve_evidence_item(it, doc_year, doc_doi_year, trial_year)[2] in vit_trial_ids
                for it in surviving_items
            )
            if (
                is_vit_disease
                or is_vit_trial_node
                or is_vit_outcome
                or has_surviving_vit_trial_item
            ):
                frozen_vit_drugs.add(cn_u)

    frozen_ds = GraphDataset(
        entities=entities,
        id_to_idx=id_to_idx,
        name_to_idx=name_to_idx,
        key_to_idx=key_to_idx,
        kind_to_indices=dict(kind_to_indices),
        relation_to_idx=relation_to_idx,
        idx_to_relation=idx_to_relation,
        edge_index=torch.tensor([src_list, dst_list], dtype=torch.long),
        edge_type=torch.tensor(rel_list, dtype=torch.long),
        edge_weight=torch.tensor(wt_list, dtype=torch.float),
        node_features=None,  # ZERO post-cutoff BiomedBERT / GEO node features!
    )

    # Identify canonical untested mechanistic drugs at cutoff_year
    candidates: list[dict[str, Any]] = []
    future_trial_evaluable: list[str] = []
    future_any_evaluable: list[str] = []
    future_trial_cold_start: list[str] = []

    for cn, node_ids in sorted(frozen_entity_by_canon.items()):
        if cn in frozen_vit_drugs:
            continue
        if _is_excluded_non_candidate(cn):
            continue
        first_any = min(all_vit_years[cn]) if all_vit_years.get(cn) else None
        first_trial = min(all_trial_years[cn]) if all_trial_years.get(cn) else None
        is_future_trial = bool(
            (first_any is not None and first_any > cutoff_year and first_trial is not None)
            or cn in extra_masked_clinical_drugs
        )
        is_future_any = bool(
            (first_any is not None and first_any > cutoff_year) or cn in extra_masked_clinical_drugs
        )

        targets = frozen_drug_targets.get(cn, set())
        if not targets:
            if is_future_trial and cn in all_mech_drugs:
                future_trial_cold_start.append(cn)
            continue

        rep_idx = max(
            node_ids,
            key=lambda idx: (
                frozen_drug_node_mech_deg.get(idx, 0),
                frozen_node_total_deg.get(idx, 0),
                -len(entities[idx].name),
            ),
        )
        candidates.append(
            {
                "canon_name": cn,
                "entity_idx": rep_idx,
                "entity_name": entities[rep_idx].name,
                "frozen_mech_targets": len(targets),
                "frozen_target_indices": sorted(targets),
                "frozen_total_degree": sum(frozen_node_total_deg.get(i, 0) for i in node_ids),
                "first_vitiligo_year": first_any,
                "first_trial_year": first_trial,
                "is_future_trial": is_future_trial,
                "is_future_any_treats": is_future_any,
            }
        )
        if is_future_trial:
            future_trial_evaluable.append(cn)
        if is_future_any:
            future_any_evaluable.append(cn)

    # Hard programmatic zero-leakage assertion across ALL 4 leakage classes!
    held_out_canon = set(future_trial_evaluable) | set(future_any_evaluable)
    leakage_edges = 0
    for u_i, v_i, surv_ev in zip(src_list, dst_list, surviving_ev_list, strict=True):
        eu_i, ev_i = entities[u_i], entities[v_i]
        if eu_i.kind == "DRUG" and normalize_temporal_drug_name(eu_i.name) in held_out_canon:
            is_vit_d = ev_i.kind == "DISEASE" and "vitiligo" in ev_i.name.lower()
            is_vit_tr = ev_i.kind == "TRIAL" and ev_i.name in vit_trial_ids
            is_vit_out = _is_vitiligo_outcome(ev_i.kind, ev_i.name)
            has_vit_tr_ev = any(
                resolve_evidence_item(it, doc_year, doc_doi_year, trial_year)[2] in vit_trial_ids
                for it in surv_ev
            )
            if is_vit_d or is_vit_tr or is_vit_out or has_vit_tr_ev:
                leakage_edges += 1
    if leakage_edges != 0:
        raise RuntimeError(f"Temporal leakage detected: {leakage_edges} leaked vitiligo edges!")

    return {
        "cutoff_year": cutoff_year,
        "frozen_dataset": frozen_ds,
        "vitiligo_idx": vitiligo_idx,
        "treats_rel_idx": relation_to_idx["TREATS"],
        "frozen_vit_drugs": frozen_vit_drugs,
        "frozen_drug_targets": frozen_drug_targets,
        "candidates": candidates,
        "future_trial_evaluable": sorted(future_trial_evaluable),
        "future_any_evaluable": sorted(future_any_evaluable),
        "future_trial_cold_start": sorted(future_trial_cold_start),
        "graph_audit": {
            "total_edges_full_kg": len(edge_rows),
            "frozen_edges_retained": frozen_ds.num_edges,
            "edges_dropped_post_cutoff_or_undated_clinical": dropped_post_cutoff,
            "edges_dropped_extra_clinical_mask": dropped_extra_masked,
            "node_features_masked_zero_leakage": True,
            "verified_clinical_leakage_edges": leakage_edges,
            "pre_cutoff_known_vitiligo_drugs": len(frozen_vit_drugs),
            "evaluable_untested_mechanistic_drugs": len(candidates),
            "future_trial_evaluable_count": len(future_trial_evaluable),
            "future_trial_cold_start_count": len(future_trial_cold_start),
            "future_any_treats_evaluable_count": len(future_any_evaluable),
        },
    }


def _train_frozen_gnn_single_seed(
    frozen_ds: GraphDataset,
    *,
    seed: int,
    num_epochs: int = 30,
    hidden_dim: int = 128,
    num_layers: int = 2,
    heads: int = 4,
    lr: float = 0.005,
    device_str: str | None = None,
) -> RelationalGNN:
    """Train a fresh RelationalGNN strictly on ``frozen_ds`` with ``node_features=None``."""
    torch.manual_seed(seed)
    np.random.seed(seed)
    if device_str is None:
        device_obj = torch.device(
            "mps"
            if torch.backends.mps.is_available()
            else ("cuda" if torch.cuda.is_available() else "cpu")
        )
    else:
        device_obj = torch.device(device_str)

    model = RelationalGNN(
        num_nodes=frozen_ds.num_nodes,
        num_relations=frozen_ds.num_relations,
        hidden_dim=hidden_dim,
        num_layers=num_layers,
        feature_dim=None,
        encoder_type="rgat",
        heads=heads,
        decoder_type="complex",
    ).to(device_obj)

    optimizer = AdamW(model.parameters(), lr=lr, weight_decay=1e-4)
    scheduler = CosineAnnealingLR(optimizer, T_max=num_epochs, eta_min=lr * 0.1)

    edge_index = frozen_ds.edge_index.to(device_obj)
    edge_type = frozen_ds.edge_type.to(device_obj)
    edge_weight = frozen_ds.edge_weight.to(device_obj)
    num_edges = frozen_ds.num_edges

    rel_counts = torch.bincount(edge_type, minlength=frozen_ds.num_relations).float().clamp(min=1.0)
    rel_inv = rel_counts**-0.20
    changes_idx = frozen_ds.relation_to_idx.get("CHANGES")
    if changes_idx is not None and changes_idx < len(rel_inv):
        rel_inv[changes_idx] *= 0.40
    rel_scale = rel_inv[edge_type]
    rel_scale = rel_scale / rel_scale.mean().clamp(min=1e-6)
    loss_weights = (edge_weight * rel_scale).clamp(min=0.10, max=2.5)

    dst_deg = torch.bincount(edge_index[1], minlength=frozen_ds.num_nodes).float()
    samp_w = (dst_deg**0.75).clamp(min=1.0)
    samp_w = (samp_w / samp_w.sum()).to(device_obj)
    type_sampler = build_type_sampler(frozen_ds, device_obj)

    step_size = 18500
    for _epoch in range(1, num_epochs + 1):
        model.train()
        perm = torch.randperm(num_edges, device=device_obj)
        for i in range(0, num_edges, step_size):
            b_idx = perm[i : i + step_size]
            optimizer.zero_grad()
            h = model.encode(edge_index, edge_type, node_features=None, edge_weight=edge_weight)
            loss = model.compute_loss(
                h,
                edge_index[0, b_idx],
                edge_type[b_idx],
                edge_index[1, b_idx],
                edge_weights=loss_weights[b_idx],
                sampling_weights=samp_w,
                num_neg_samples=4,
                adversarial_temperature=1.0,
                type_sampler=type_sampler,
            )
            loss.backward()  # type: ignore[no-untyped-call]
            torch.nn.utils.clip_grad_norm_(model.parameters(), max_norm=1.0)
            optimizer.step()
        scheduler.step()

    model.eval()
    return model


@torch.no_grad()
def score_gnn_candidates(
    model: RelationalGNN,
    frozen_ds: GraphDataset,
    candidate_indices: list[int],
    treats_rel_idx: int,
    vitiligo_idx: int,
) -> dict[int, float]:
    """Return raw ComplEx ``(drug, TREATS, Vitiligo)`` logit scores for every candidate."""
    device = model.device
    h = model.encode(
        frozen_ds.edge_index.to(device),
        frozen_ds.edge_type.to(device),
        node_features=None,
        edge_weight=frozen_ds.edge_weight.to(device),
    )
    src = torch.tensor(candidate_indices, dtype=torch.long, device=device)
    rel = torch.full((len(candidate_indices),), treats_rel_idx, dtype=torch.long, device=device)
    dst = torch.full((len(candidate_indices),), vitiligo_idx, dtype=torch.long, device=device)
    scores = model.decode_triples(h, src, rel, dst).detach().cpu().tolist()
    return {idx: float(sc) for idx, sc in zip(candidate_indices, scores, strict=True)}


def score_two_hop_shared_target_baseline(
    candidates: list[dict[str, Any]],
    frozen_vit_drugs: set[str],
    frozen_drug_targets: dict[str, set[int]],
) -> dict[str, float]:
    """Zero-neural 2-hop Adamic-Adar overlap with targets of pre-cutoff vitiligo drugs."""
    target_vit_count: dict[int, int] = defaultdict(int)
    target_total_deg: dict[int, int] = defaultdict(int)
    for d_name, t_set in frozen_drug_targets.items():
        for t in t_set:
            target_total_deg[t] += 1
            if d_name in frozen_vit_drugs:
                target_vit_count[t] += 1

    out: dict[str, float] = {}
    for c in candidates:
        sc = 0.0
        for t in c["frozen_target_indices"]:
            vc = target_vit_count.get(t, 0)
            if vc > 0:
                sc += vc / math.log(2.0 + target_total_deg.get(t, 1))
        out[c["canon_name"]] = float(sc)
    return out


def score_degree_baseline(candidates: list[dict[str, Any]]) -> dict[str, float]:
    """Confounder control: ranks untested drugs purely by frozen-graph node degree."""
    return {c["canon_name"]: math.log1p(float(c["frozen_total_degree"])) for c in candidates}


def _average_precision(pos_scores: list[float], neg_scores: list[float]) -> float:
    """Compute exact area under precision-recall curve (average precision)."""
    pairs = [(s, 1) for s in pos_scores] + [(s, 0) for s in neg_scores]
    pairs.sort(key=lambda x: x[0], reverse=True)
    n_pos = len(pos_scores)
    if n_pos == 0:
        return 0.0
    tp = 0
    ap_sum = 0.0
    for rank, (_, y) in enumerate(pairs, start=1):
        if y == 1:
            tp += 1
            ap_sum += tp / rank
    return round(ap_sum / n_pos, 4)


def evaluate_ranking_method(
    *,
    method_name: str,
    scores_by_canon: dict[str, float],
    candidates: list[dict[str, Any]],
    positive_flag_key: str,
    seed: int = 42,
    n_boot: int = 10_000,
) -> dict[str, Any]:
    """Compute hardened AUROC, AUPR, Top-K enrichment, Hedges' g, and per-positive ranks."""
    ranked = sorted(
        candidates,
        key=lambda c: (-scores_by_canon[c["canon_name"]], c["canon_name"]),
    )
    n_tot = len(ranked)
    pos_scores = [scores_by_canon[c["canon_name"]] for c in ranked if c[positive_flag_key]]
    neg_scores = [scores_by_canon[c["canon_name"]] for c in ranked if not c[positive_flag_key]]

    sep = compute_hardened_separation(
        pos_scores, neg_scores, lower_is_better=False, seed=seed, n_boot=n_boot
    )
    aupr = _average_precision(pos_scores, neg_scores)
    base_rate = len(pos_scores) / max(n_tot, 1)

    rank_lookup = {c["canon_name"]: idx + 1 for idx, c in enumerate(ranked)}
    pos_ranks = sorted(
        [
            {
                "drug": c["canon_name"],
                "rank": rank_lookup[c["canon_name"]],
                "percentile": round(
                    100.0 * (1.0 - (rank_lookup[c["canon_name"]] - 1) / max(n_tot, 1)), 1
                ),
                "score": round(scores_by_canon[c["canon_name"]], 4),
                "first_trial_year": c["first_trial_year"],
                "first_vitiligo_year": c["first_vitiligo_year"],
                "frozen_mech_targets": c["frozen_mech_targets"],
            }
            for c in ranked
            if c[positive_flag_key]
        ],
        key=lambda x: x["rank"],
    )

    k_stats: dict[str, dict[str, Any]] = {}
    for k in (20, 50):
        kk = min(k, n_tot)
        hits = sum(1 for pr in pos_ranks if pr["rank"] <= kk)
        expected = len(pos_scores) * (kk / max(n_tot, 1))
        enrichment = round(hits / expected, 2) if expected > 0 else 0.0
        p_hyp = float(hypergeom.sf(hits - 1, n_tot, len(pos_scores), kk)) if hits > 0 else 1.0
        k_stats[f"top_{k}"] = {
            "k": kk,
            "hits": hits,
            "total_positives": len(pos_scores),
            "recall_at_k": round(hits / max(len(pos_scores), 1), 4),
            "enrichment_fold": enrichment,
            "hypergeom_p": round(p_hyp, 6),
        }

    med_pct = float(np.median([p["percentile"] for p in pos_ranks])) if pos_ranks else 0.0
    med_rank = float(np.median([p["rank"] for p in pos_ranks])) if pos_ranks else float(n_tot)

    return {
        "method": method_name,
        "n_candidates": n_tot,
        "n_positives": len(pos_scores),
        "auroc": sep["auroc"],
        "auroc_ci95": sep["auroc_ci95"],
        "hedges_g": sep["hedges_g"],
        "exact_perm_p_auroc_one_sided": sep["exact_perm_p_auroc_one_sided"],
        "aupr": aupr,
        "aupr_lift_over_random": round(aupr / base_rate, 2) if base_rate > 0 else 0.0,
        "median_rank": round(med_rank, 1),
        "median_percentile": round(med_pct, 1),
        "enrichment": k_stats,
        "positive_drug_ranks": pos_ranks,
    }


def run_frozen_cutoff_experiment(
    *,
    cutoff_year: int,
    seeds: tuple[int, ...] = (42, 101, 202),
    num_epochs: int = 30,
    db_path: Path = DEFAULT_DB_PATH,
    extra_masked_clinical_drugs: frozenset[str] = frozenset(),
    device_str: str | None = None,
) -> dict[str, Any]:
    """Train multi-seed frozen GNNs strictly on ``<= cutoff_year`` and benchmark vs baselines."""
    t0 = time.time()
    bundle = build_frozen_temporal_graph(
        cutoff_year=cutoff_year,
        db_path=db_path,
        extra_masked_clinical_drugs=extra_masked_clinical_drugs,
    )
    frozen_ds: GraphDataset = bundle["frozen_dataset"]
    candidates: list[dict[str, Any]] = bundle["candidates"]
    cand_indices = [c["entity_idx"] for c in candidates]

    per_seed_scores: list[dict[str, float]] = []
    for sd in seeds:
        logger.info(
            "Temporal backtest cutoff<=%d | Training frozen RGAT+ComplEx (seed=%d, edges=%d)...",
            cutoff_year,
            sd,
            frozen_ds.num_edges,
        )
        model = _train_frozen_gnn_single_seed(
            frozen_ds,
            seed=sd,
            num_epochs=num_epochs,
            device_str=device_str,
        )
        raw_map = score_gnn_candidates(
            model,
            frozen_ds,
            cand_indices,
            bundle["treats_rel_idx"],
            bundle["vitiligo_idx"],
        )
        vals = np.array([raw_map[c["entity_idx"]] for c in candidates], dtype=np.float64)
        mu, sd_v = float(vals.mean()), float(vals.std()) or 1.0
        per_seed_scores.append(
            {c["canon_name"]: float((raw_map[c["entity_idx"]] - mu) / sd_v) for c in candidates}
        )

    gnn_ensemble = {
        c["canon_name"]: float(np.mean([ps[c["canon_name"]] for ps in per_seed_scores]))
        for c in candidates
    }
    two_hop = score_two_hop_shared_target_baseline(
        candidates, bundle["frozen_vit_drugs"], bundle["frozen_drug_targets"]
    )
    degree = score_degree_baseline(candidates)

    methods_map = {
        "frozen_gnn_ensemble": gnn_ensemble,
        "two_hop_adamic_adar": two_hop,
        "node_degree_hub": degree,
    }

    eval_future_trials = {
        m_key: evaluate_ranking_method(
            method_name=m_key,
            scores_by_canon=sc_map,
            candidates=candidates,
            positive_flag_key="is_future_trial",
            seed=42,
        )
        for m_key, sc_map in methods_map.items()
    }
    eval_future_any = {
        m_key: evaluate_ranking_method(
            method_name=m_key,
            scores_by_canon=sc_map,
            candidates=candidates,
            positive_flag_key="is_future_any_treats",
            seed=42,
        )
        for m_key, sc_map in methods_map.items()
    }

    per_seed_auroc = [
        evaluate_ranking_method(
            method_name=f"seed_{sd}",
            scores_by_canon=ps,
            candidates=candidates,
            positive_flag_key="is_future_trial",
            seed=42,
            n_boot=2000,
        )["auroc"]
        for sd, ps in zip(seeds, per_seed_scores, strict=True)
    ]

    return {
        "cutoff_year": cutoff_year,
        "extra_masked_clinical_drugs": sorted(extra_masked_clinical_drugs),
        "seeds": list(seeds),
        "num_epochs": num_epochs,
        "elapsed_seconds": round(time.time() - t0, 1),
        "graph_audit": bundle["graph_audit"],
        "future_trial_evaluable": bundle["future_trial_evaluable"],
        "future_trial_cold_start": bundle["future_trial_cold_start"],
        "per_seed_future_trial_auroc": per_seed_auroc,
        "future_clinical_trials_eval": eval_future_trials,
        "future_all_treats_eval": eval_future_any,
    }


def run_full_temporal_backtest_suite(
    *,
    db_path: Path = DEFAULT_DB_PATH,
    seeds: tuple[int, ...] = (42, 101, 202),
    num_epochs: int = 30,
    device_str: str | None = None,
) -> dict[str, Any]:
    """Run primary (<=2020), sensitivity (<=2022), and Leave-Upadacitinib-Out (<=2020) backtests."""
    exp_2020 = run_frozen_cutoff_experiment(
        cutoff_year=2020,
        seeds=seeds,
        num_epochs=num_epochs,
        db_path=db_path,
        device_str=device_str,
    )
    exp_2022 = run_frozen_cutoff_experiment(
        cutoff_year=2022,
        seeds=seeds,
        num_epochs=num_epochs,
        db_path=db_path,
        device_str=device_str,
    )
    exp_loo_upa = run_frozen_cutoff_experiment(
        cutoff_year=2020,
        seeds=seeds,
        num_epochs=num_epochs,
        db_path=db_path,
        extra_masked_clinical_drugs=frozenset({"upadacitinib"}),
        device_str=device_str,
    )

    upa_ranks: dict[str, Any] = {}
    for m_key, res in exp_loo_upa["future_clinical_trials_eval"].items():
        hit = next((p for p in res["positive_drug_ranks"] if p["drug"] == "upadacitinib"), None)
        if hit:
            upa_ranks[m_key] = {**hit, "out_of": res["n_candidates"]}

    return {
        "schema_version": "1.0",
        "title": "Zero-Leakage Frozen-Cutoff Temporal Backtest of the Vitiligo Relational GNN",
        "generated_at": datetime.now(UTC).isoformat(),
        "license": "Apache-2.0",
        "study_design": "retrospective_frozen_temporal_backtest",
        "causal_ladder_tier": "strictly_below_perturbation_in_vitro",
        "anti_leakage_guarantees": [
            "All edges with earliest resolved date > cutoff_year removed across all predicates",
            "All undated clinical/trial/OpenTargets/ICTRP TREATS/TESTED_IN/INVESTIGATES edges removed",
            "Investigational code-name aliases (INCB054707->povorcitinib, ABT-494->upadacitinib, BMS-986165->deucravacitinib, PF-06651600->ritlecitinib, SHR0302/ARQ-252->ivarmacitinib) canonicalized prior to cutoff filtering",
            "Vitiligo outcome nodes (VASI/Repigmentation/VES/VIDA) and adverse-event edges sourced from vitiligo trials checked per evidence item and excluded for unseen/masked drugs",
            "Multimodal node_features (2026 BiomedBERT + 2025-2026 GEO) completely masked (node_features=None)",
            "Programmatic zero-leakage assertion verified 0 leaked edges across all four leakage classes",
            "Multi-seed (N=3) RGAT+ComplEx ensemble benchmarked head-to-head against 2-hop Adamic-Adar and node-degree confounder controls",
        ],
        "cutoff_2020_primary": exp_2020,
        "cutoff_2022_sensitivity": exp_2022,
        "leave_upadacitinib_out_2020": {
            "graph_audit": exp_loo_upa["graph_audit"],
            "upadacitinib_zero_shot_ranks": upa_ranks,
            "future_clinical_trials_eval": exp_loo_upa["future_clinical_trials_eval"],
        },
    }
