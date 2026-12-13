"""Assemble & audit MechCell v5 World-Knowledge Stage-1 and Balanced Dual-Modality Stage-2 SFT parquets.

Outputs:
  1. `data/verl_v5/sft_stage1_world_knowledge_v5.parquet`
     - Module 1: ~82 Canonical Human Transcriptional Regulons (4 reasoning views each)
     - Module 2: ~104 Organelle/Process/Complex -> Sensor -> TF Bridges (4 views each)
     - Module 3: ~85 Genotype Epistasis, Tissue/Lineage Wiring & Drug-Class Playbooks (4 views each)
     - Module 4: ~400 Contrastive & Anti-Hub Specificity Scenarios (2 views each)
     - Module 5A: ~3,400 Upgraded Gene Cards (3 views each, >=6 exposures over 2 epochs)
                  + 369 Upgraded Drug Cards (4 views each)
  2. `data/verl_v5/sft_stage2_dual_modality_v5.parquet`
     - Balanced 50/50 Dual-Modality Perturbation CoTs (Train-Only, 0 eval overlap):
       ~720 Tahoe Drug CoTs (RFT quality-weighted) + ~500 new Gene CoTs (K562 & regulon-enriched) + 498 v3 Gene CoTs
     - Stratified World-Knowledge Replay (~1,600 rows across ALL 5 knowledge layers)
  3. `data/verl_v5/v5_dataset_audit.json`
     - Automated zero-leakage, No-KD purity, zero-empty-<think>, CoT-grounding, and length audits.
"""

from __future__ import annotations

import argparse
from collections import Counter
import json
from pathlib import Path
import random
import re
from typing import Any

import pandas as pd

ROOT = Path(__file__).resolve().parents[1]
V5_DIR = ROOT / "data/bio_knowledge_v5"
OUT_DIR = ROOT / "data/sft"

WORLD_SYS = (
    "You are an expert systems biologist, molecular cell biologist, and cancer pharmacologist. "
    "Reason mechanistically inside <think>...</think> across molecular identity, macromolecular complexes, "
    "subcellular stress sensors, master transcription factor regulons, and genotype/lineage gating, "
    "then provide a concise, high-density answer without fabricating genes or defaulting blindly to generic hubs."
)


def _read_jsonl_dedup(path: Path, key_field: str) -> list[dict[str, Any]]:
    if not path.exists():
        return []
    seen: set[str] = set()
    rows: list[dict[str, Any]] = []
    for ln in path.read_text(encoding="utf-8").splitlines():
        if not ln.strip():
            continue
        o = json.loads(ln)
        k = str(o.get(key_field, "")).strip().lower()
        if k and k not in seen:
            seen.add(k)
            rows.append(o)
    return rows


def _make_row(source: str, entity: str, user_text: str, think: str, answer: str) -> dict[str, Any]:
    think_c = think.strip()
    ans_c = answer.strip()
    assert len(think_c) >= 30, f"Empty/short think for {source}:{entity}"
    return {
        "source": source,
        "entity": entity,
        "messages": [
            {"role": "system", "content": WORLD_SYS},
            {"role": "user", "content": user_text.strip()},
            {"role": "assistant", "content": f"<think>\n{think_c}\n</think>\n{ans_c}"},
        ],
    }


# ---------------------------------------------------------------------------
# Multi-view builders for Modules 1-5A
# ---------------------------------------------------------------------------

def build_regulon_views(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rows:
        name = r["program_name"]
        tfs = ", ".join(r.get("master_regulators", []))
        ups = ", ".join(r.get("canonical_up_markers", []))
        dns = ", ".join(r.get("canonical_down_markers", []))
        gen_tr = r["upstream_genetic_triggers"].strip()
        drg_tr = r["upstream_drug_triggers"].strip()
        gate = r["context_gating"].strip()
        neg = r["negative_boundary"].strip()
        chain = r["causal_reasoning_chain"].strip()

        # View 1: Forward Regulon Atlas
        think1 = f"{chain} Master regulators include {tfs}. Context gating: {gate} Boundary check: {neg}"
        ans1 = (
            f"**{name}**\n"
            f"- **Master regulators / sensors**: {tfs}\n"
            f"- **Canonical upregulated markers**: {ups}\n"
            f"- **Canonical downregulated markers**: {dns or 'context-dependent / minimal'}\n"
            f"- **Genotype & lineage gating**: {gate}"
        )
        out.append(_make_row(
            "v5_regulon_forward", r["id"],
            f"Detail the canonical transcriptional regulon '{name}': specify its master regulators, causal signaling chain, directional HGNC marker genes, and genotype/lineage gating.",
            think1, ans1,
        ))

        # View 2: Genetic & Pharmacological Trigger Mapping
        think2 = f"Genetic triggers: {gen_tr} Pharmacological triggers: {drg_tr} Downstream signaling: {chain}"
        ans2 = (
            f"Triggers engaging **{name}** ({tfs}):\n"
            f"- **Genetic perturbations**: {gen_tr}\n"
            f"- **Small-molecule classes**: {drg_tr}\n"
            f"- **Expected transcriptional readout**: UP [{ups}]" + (f"; DOWN [{dns}]" if dns else "")
        )
        out.append(_make_row(
            "v5_regulon_triggers", r["id"],
            f"Which genetic perturbations and small-molecule drug classes activate or repress '{name}', and what directional HGNC readout should a perturbation reasoner expect?",
            think2, ans2,
        ))

        # View 3: Negative Boundary & Anti-Hub Discrimination
        think3 = f"To avoid misattributing '{name}', consider its specific regulators ({tfs}) and gating: {gate} Crucially, {neg}"
        ans3 = (
            f"**Discriminating boundary for {name}**: {neg}\n"
            f"- **Specific positive markers**: {ups}\n"
            f"- **Context constraints**: {gate}"
        )
        out.append(_make_row(
            "v5_regulon_boundary", r["id"],
            f"How should a perturbation model distinguish '{name}' from easily confused pathways and avoid inappropriate generic hub predictions?",
            think3, ans3,
        ))

        # View 4: Reverse Marker-to-Regulon Deduction
        top_up_sample = ", ".join(r.get("canonical_up_markers", [])[:6])
        think4 = (
            f"Coordinated induction of {top_up_sample} points directly to {name} driven by {tfs}. "
            f"{chain} Upstream genetic causes include: {gen_tr} Upstream drug classes include: {drg_tr}"
        )
        ans4 = (
            f"This signature identifies **{name}** (regulators: {tfs}). "
            f"Full upregulated module: {ups}. Context gating: {gate}"
        )
        out.append(_make_row(
            "v5_regulon_reverse", r["id"],
            f"Coordinated upregulation of {top_up_sample} is observed after cellular perturbation. Identify the underlying transcriptional regulon, master regulators, and likely upstream genetic or pharmacological causes.",
            think4, ans4,
        ))
    return out


def build_bridge_views(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rows:
        name = r["process_or_complex"]
        subs = ", ".join(r.get("key_subunits_or_enzymes", []))
        fail = r["biochemical_failure"].strip()
        sens = r["sensor_and_tf_bridge"].strip()
        act = ", ".join(r.get("activated_regulons", []))
        rep = ", ".join(r.get("repressed_regulons", []))
        ups = ", ".join(r.get("canonical_up_genes", []))
        dns = ", ".join(r.get("canonical_down_genes", []))
        comp = r["subunit_compensation"].strip()
        pit = r["reasoning_pitfalls"].strip()

        # View 1: Full Multi-Hop Bridge
        think1 = f"{fail} {sens} Activated regulons: {act}." + (f" Repressed regulons: {rep}." if rep else "") + f" Compensation check: {comp}"
        ans1 = (
            f"**{name}**\n"
            f"- **Core subunits / enzymes**: {subs}\n"
            f"- **Sensor & TF bridge**: {sens}\n"
            f"- **Activated regulons**: {act}" + (f" | **Repressed**: {rep}" if rep else "") + "\n"
            f"- **Canonical markers**: UP [{ups}]" + (f"; DOWN [{dns}]" if dns else "")
        )
        out.append(_make_row(
            "v5_bridge_forward", r["id"],
            f"Trace the complete causal bridge from loss-of-function of '{name}' through immediate biochemical failure, subcellular sensor, master transcription factor, and canonical HGNC transcriptional readout.",
            think1, ans1,
        ))

        # View 2: Subunit Compensation & Pitfall Restraint
        think2 = f"When perturbing '{name}' ({subs}), {fail} {comp} Beware common pitfalls: {pit}"
        ans2 = (
            f"- **Subunit/pathway compensation**: {comp}\n"
            f"- **Reasoning pitfalls to avoid**: {pit}\n"
            f"- **Target-specific markers to prioritize**: UP [{ups}]" + (f"; DOWN [{dns}]" if dns else "")
        )
        out.append(_make_row(
            "v5_bridge_pitfall", r["id"],
            f"When predicting transcriptional changes following disruption of '{name}', what subunit compensation occurs and what generic hub pitfalls must be avoided?",
            think2, ans2,
        ))

        # View 3: Reverse Subunit Cluster -> Bridge Deduction
        if len(r.get("key_subunits_or_enzymes", [])) >= 3:
            sub_q = ", ".join(r["key_subunits_or_enzymes"][:5])
            think3 = f"The genes {sub_q} belong to '{name}'. Upon depletion, {fail} {sens} This engages {act}."
            ans3 = (
                f"Complex/Process: **{name}**. Sensor bridge: {sens} "
                f"Primary readout: UP [{ups}]" + (f"; DOWN [{dns}]" if dns else "")
            )
            out.append(_make_row(
                "v5_bridge_subunits", r["id"],
                f"Given core components {sub_q}, identify their shared macromolecular complex or cellular process, the stress sensor triggered upon depletion, and the expected transcriptional regulon readout.",
                think3, ans3,
            ))

        # View 4: Perturbation Pre-Check
        think4 = f"{fail} {sens} {pit}"
        ans4 = f"{name} -> {act}: UP [{ups}]" + (f"; DOWN [{dns}]" if dns else "") + f". Note: {pit}"
        out.append(_make_row(
            "v5_bridge_warmup", r["id"],
            f"Before predicting differentially expressed genes after disrupting '{name}', summarize the primary stress-sensor bridge, activated regulons, and whether generic p53 or mitotic arrest is primary.",
            think4, ans4,
        ))
    return out


def build_context_views(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rows:
        cat = r.get("category", "context")
        title = r["title"].strip()
        core = r["mechanistic_core"].strip()
        rules = r["transcriptional_gating_rules"].strip()
        ups = ", ".join(r.get("signature_up_genes", []))
        dns = ", ".join(r.get("signature_down_genes", []))
        note = r["cytotoxic_vs_selective_note"].strip()
        ex = r["reasoning_example"].strip()

        # View 1: Core Wiring & Gating Rules
        think1 = f"{core} Applying this context to perturbation transcriptomics: {rules} Calibration: {note}"
        ans1 = (
            f"**{title}** ({cat})\n"
            f"- **Mechanistic wiring**: {core}\n"
            f"- **Transcriptional gating rules**: {rules}\n"
            + (f"- **Signature UP / active markers**: {ups}\n" if ups else "")
            + (f"- **Signature DOWN / absent markers**: {dns}\n" if dns else "")
            + f"- **Cytotoxic vs selective calibration**: {note}"
        )
        out.append(_make_row(
            f"v5_ctx_{cat}_full", r["id"],
            f"Explain how '{title}' shapes cellular transcriptional responses to genetic or chemical perturbations, including exact gating rules and marker genes.",
            think1, ans1,
        ))

        # View 2: Cytotoxic vs Selective Calibration
        think2 = f"{core} {note} Concrete illustration: {ex}"
        ans2 = f"**Calibration rule ({title})**: {note}\n**Example**: {ex}"
        out.append(_make_row(
            f"v5_ctx_{cat}_calib", r["id"],
            f"For '{title}', how should a virtual-cell model balance selective pathway markers against generic p53 or cell-cycle arrest signatures?",
            think2, ans2,
        ))

        # View 3: Applied Deduction
        think3 = f"{rules} {ex}"
        ans3 = (
            f"{rules}"
            + (f" Key elevated markers: {ups}." if ups else "")
            + (f" Key suppressed/absent markers: {dns}." if dns else "")
        )
        out.append(_make_row(
            f"v5_ctx_{cat}_apply", r["id"],
            f"Give the exact IF-THEN transcriptional gating rules and an applied perturbation reasoning example for '{title}'.",
            think3, ans3,
        ))
    return out


def build_contrastive_views(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rows:
        ctype = r.get("contrast_type", "contrast")
        q = r["question"].strip()
        tr = r["think_trace"].strip()
        ans = r["concise_answer"].strip()
        ga = ", ".join(r.get("key_genes_a", []))
        gb = ", ".join(r.get("key_genes_b", []))

        # View 1: Full Differential Deduction
        out.append(_make_row(f"v5_con_{ctype}", r["id"], q, tr, ans))

        # View 2: Compact Marker-Boundary Recall
        if ga or gb:
            ans2 = (
                f"{ans}\n- **Discriminating markers A**: {ga or 'context-specific'}\n"
                f"- **Discriminating / contrasted markers B**: {gb or 'context-specific'}"
            )
            out.append(_make_row(
                f"v5_con_{ctype}_markers", r["id"],
                f"Concisely contrast the discriminating HGNC gene markers and pathway boundaries for the following scenario: {q}",
                tr, ans2,
            ))
    return out


def build_gene_views(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rows:
        sym = r["symbol"]
        pi = r["protein_identity"].strip()
        mf = r["molecular_function"].strip()
        partners = ", ".join(r.get("complex_partners", []))
        pws = ", ".join(r.get("pathways", []))
        is_v5 = "lof_and_sensor_bridge" in r
        lof = (r.get("lof_and_sensor_bridge") or r.get("lof_cellular_consequence") or "").strip()
        reg = str(r.get("canonical_regulon_readout", "")).strip()

        p_clause = f" Direct complex partners: {partners}." if partners else ""
        reg_clause = f" Expected canonical regulon readout: {reg}" if reg else ""
        think_full = f"{pi} {mf}{p_clause} Pathways: {pws}. Loss-of-function bridge: {lof}{reg_clause}"

        # View 1: Causal Gene Card
        ans1 = (
            f"**{sym}** — {pi}\n"
            f"- **Function**: {mf}\n"
            + (f"- **Direct complex partners**: {partners}\n" if partners else "")
            + f"- **Pathways**: {pws}\n"
            + f"- **LOF -> Sensor/TF bridge**: {lof}"
            + (f"\n- **Canonical regulon readout**: {reg}" if reg else "")
        )
        out.append(_make_row(
            "v5_gene_card_full" if is_v5 else "v4_gene_card_fallback", sym,
            f"Provide a mechanistic perturbation-ready profile for human gene {sym}, covering protein/complex identity, function, LOF cellular consequences, and pathways.",
            think_full, ans1,
        ))

        # View 2: Perturbation Pre-Reasoning Warmup
        ans2 = f"{sym} ({pws}): {lof}" + (f" Canonical readout: {reg}" if reg else "")
        out.append(_make_row(
            "v5_gene_perturb_bridge" if is_v5 else "v4_gene_bridge_fallback", sym,
            f"Before predicting DEGs upon CRISPRi knockdown of {sym}, deduce its complex membership, immediate biochemical lesion, and upstream stress or checkpoint axes.",
            think_full, ans2,
        ))

        # View 3: Sensor & Specificity Calibration for v5 upgraded cards (6+ exposures over 2 epochs)
        if is_v5 and reg:
            think3 = f"For CRISPRi depletion of {sym} ({pi}{p_clause}), the proximal mechanism is: {lof} Therefore, {reg}"
            ans3 = f"**Proximal sensor/TF axis for {sym}**: {lof}\n**Specific regulon vs generic arrest**: {reg}"
            out.append(_make_row(
                "v5_gene_sensor_check", sym,
                f"When {sym} is depleted, which specific subcellular sensor and transcriptional regulon dominate, and is generic p53 or mitotic arrest primary or secondary?",
                think3, ans3,
            ))
    return out


def build_drug_views(rows: list[dict[str, Any]]) -> list[dict[str, Any]]:
    out: list[dict[str, Any]] = []
    for r in rows:
        drug = r["drug"]
        chem = r["chemical_class_and_scaffold"].strip()
        bind = r["molecular_targets_and_binding"].strip()
        tgs = ", ".join(r.get("target_genes", []))
        pws = ", ".join(r.get("pathways", []))
        is_v5 = "signaling_and_tf_bridge" in r
        bridge = (r.get("signaling_and_tf_bridge") or r.get("cellular_response_axes") or "").strip()
        reg = str(r.get("canonical_regulon_readout", "")).strip()
        geno = str(r.get("genotype_modifiers", "")).strip()
        smiles = str((r.get("anchors") or {}).get("smiles", "")).strip()

        t_clause = f" Direct human target genes: {tgs}." if tgs else ""
        think_full = (
            f"{drug}: {chem} {bind}{t_clause} Pathways: {pws}. "
            f"Signaling & response axis: {bridge}"
            + (f" Transcriptional readout: {reg}" if reg else "")
            + (f" Genotype modifiers: {geno}" if geno else "")
        )

        # View 1: Full SMILES-anchored pharmacology card
        u1 = (
            f"Analyze the small-molecule compound {drug}"
            + (f" (canonical SMILES: {smiles})" if smiles else "")
            + ": describe its chemical scaffold, target binding, modulated pathways, and cellular signaling/response axes."
        )
        ans1 = (
            f"**{drug}**\n"
            f"- **Scaffold**: {chem}\n"
            f"- **Targets & binding**: {bind}" + (f" ({tgs})" if tgs else "") + "\n"
            f"- **Pathways**: {pws}\n"
            f"- **Signaling & response axis**: {bridge}"
            + (f"\n- **Canonical regulon readout**: {reg}" if reg else "")
            + (f"\n- **Genotype modifiers**: {geno}" if geno else "")
        )
        out.append(_make_row("v5_drug_full_smiles" if is_v5 else "v4_drug_full_smiles", drug, u1, think_full, ans1))

        # View 2: Closed-book perturbation pre-reasoning warmup
        ans2 = f"{drug} ({pws}): {bridge}" + (f" Readout: {reg}" if reg else "")
        out.append(_make_row(
            "v5_drug_perturb_bridge" if is_v5 else "v4_drug_perturb_bridge", drug,
            f"Before predicting transcriptional responses to {drug}, summarize its targets, modulated pathways, and primary cellular signaling or stress axes.",
            think_full, ans2,
        ))

        # View 3+: Genotype & Regulon views (for v5 cards, or compact pharmacology reinforcement for v4 fallback)
        if is_v5 and geno and reg:
            think3 = f"{drug} acts via {bind} Engaging {bridge} Crucially, genotype context modulates the response: {geno} Expected regulon readout: {reg}"
            ans3 = f"**Genotype gating for {drug}**: {geno}\n**Primary transcriptional readout**: {reg}"
            out.append(_make_row(
                "v5_drug_genotype_gating", drug,
                f"How do cancer cell-line genotypes (such as TP53, RB1, KRAS/BRAF, PIK3CA/PTEN, or target expression) modulate the transcriptional response to {drug}?",
                think3, ans3,
            ))
            think4 = f"{chem} {bridge} {reg}"
            ans4 = f"{drug} -> {pws}. {reg}"
            out.append(_make_row(
                "v5_drug_regulon_readout", drug,
                f"State the canonical upregulated and downregulated transcriptional programs and key textbook HGNC markers expected upon treatment with {drug}.",
                think4, ans4,
            ))
        else:
            out.append(_make_row(
                "v4_drug_moa_card", drug,
                f"Provide a structured medicinal chemistry and molecular pharmacology profile for {drug}, covering scaffold features, direct target engagement, pathways, and cellular response axes.",
                think_full, ans1,
            ))
    return out


# ---------------------------------------------------------------------------
# Strict Leakage & Quality Audit
# ---------------------------------------------------------------------------

def load_all_eval_keys() -> set[tuple[str, str]]:
    keys: set[tuple[str, str]] = set()
    for p in (ROOT / "data/benchmark").glob("*.jsonl"):
        for ln in p.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                d = json.loads(ln)
                keys.add((str(d["cell_line"]).strip(), str(d["gene_target"]).strip()))
    return keys


def load_all_no_kd() -> tuple[set[str], set[str]]:
    gmeta = json.loads((ROOT / "data/bio_knowledge_v4/genes_broad_2500.pool_meta.json").read_text())
    dmeta = json.loads((ROOT / "data/bio_knowledge_v4/drugs_tahoe_369.pool_meta.json").read_text())
    no_kd_g = {g.strip().upper() for g in gmeta["heldout_no_kd_genes"]}
    no_kd_d = {d.strip().lower() for d in dmeta["heldout_no_kd_drugs"]}
    for p in (ROOT / "data/benchmark").glob("*.jsonl"):
        for ln in p.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                d = json.loads(ln)
                if d.get("in_kd") is False:
                    if d.get("modality") == "drug_small_molecule":
                        no_kd_d.add(str(d["gene_target"]).strip().lower())
                    else:
                        no_kd_g.add(str(d["gene_target"]).strip().upper())
    return no_kd_g, no_kd_d


def verify_no_empty_think(rows: list[dict[str, Any]], label: str) -> dict[str, Any]:
    empty = 0
    lens = []
    for r in rows:
        asst = r["messages"][-1]["content"]
        m = re.search(r"<think>(.*?)</think>", asst, re.S)
        if not m or len(m.group(1).strip()) < 25:
            empty += 1
        else:
            lens.append(len(m.group(1).split()))
    assert empty == 0, f"FATAL: {empty} empty/short <think> blocks found in {label}!"
    return {
        "n_rows": len(rows),
        "empty_think_blocks": empty,
        "think_words_mean": round(sum(lens) / max(len(lens), 1), 1),
        "think_words_p95": sorted(lens)[int(0.95 * (len(lens) - 1))] if lens else 0,
    }


def main() -> None:
    ap = argparse.ArgumentParser()
    ap.add_argument("--seed", type=int, default=42)
    args = ap.parse_args()
    rng = random.Random(args.seed)
    OUT_DIR.mkdir(parents=True, exist_ok=True)

    # 1. Load all synthesized v5 knowledge modules (with seamless v4 entity fallback for any not-yet-upgraded entities)
    regulons = _read_jsonl_dedup(V5_DIR / "modules/regulon_atlas_v5.jsonl", "id")
    bridges = _read_jsonl_dedup(V5_DIR / "modules/process_complex_bridges_v5.jsonl", "id")
    contexts = _read_jsonl_dedup(V5_DIR / "modules/context_epistasis_v5.jsonl", "id")
    contrastive = _read_jsonl_dedup(V5_DIR / "modules/contrastive_reasoning_v5.jsonl", "id")
    genes_v5 = _read_jsonl_dedup(V5_DIR / "entities/genes_v5.jsonl", "symbol")
    drugs_v5 = _read_jsonl_dedup(V5_DIR / "entities/drugs_v5.jsonl", "drug")

    no_kd_g, no_kd_d = load_all_no_kd()
    # Merge v5 upgraded cards first, then fill remaining covered entities from v4 (strictly excluding No-KD!)
    v5_g_syms = {g["symbol"].upper() for g in genes_v5}
    genes_v4_fb = [
        g for g in _read_jsonl_dedup(ROOT / "data/bio_knowledge_v4/genes_broad_2500.jsonl", "symbol")
        if g["symbol"].upper() not in v5_g_syms and g["symbol"].upper() not in no_kd_g
    ]
    genes = genes_v5 + genes_v4_fb

    v5_d_names = {d["drug"].lower() for d in drugs_v5}
    drugs_v4_fb = [
        d for d in _read_jsonl_dedup(ROOT / "data/bio_knowledge_v4/drugs_tahoe_369.jsonl", "drug")
        if d["drug"].lower() not in v5_d_names and d["drug"].lower() not in no_kd_d
    ]
    drugs = drugs_v5 + drugs_v4_fb

    # Strict No-KD control verification
    gene_leak = {g["symbol"].upper() for g in genes} & no_kd_g
    drug_leak = {d["drug"].lower() for d in drugs} & no_kd_d
    assert not gene_leak, f"No-KD gene leak: {gene_leak}"
    assert not drug_leak, f"No-KD drug leak: {drug_leak}"

    v_reg = build_regulon_views(regulons)
    v_br = build_bridge_views(bridges)
    v_ctx = build_context_views(contexts)
    v_con = build_contrastive_views(contrastive)
    v_gene = build_gene_views(genes)
    v_drug = build_drug_views(drugs)

    # Upsample high-leverage relational modules (Modules 1-3) 2x in Stage-1 so 10k gene cards don't drown out the 82 regulons / 104 bridges / 85 epistasis rules!
    stage1_rows = (v_reg * 2) + (v_br * 2) + (v_ctx * 2) + v_con + v_gene + v_drug
    rng.shuffle(stage1_rows)
    s1_stats = verify_no_empty_think(stage1_rows, "Stage-1")
    s1_path = OUT_DIR / "sft_stage1_world_knowledge_v5.parquet"
    pd.DataFrame(stage1_rows).to_parquet(s1_path, index=False)

    # 2. Build Balanced Dual-Modality Stage-2 SFT + Stratified World-Knowledge Replay
    eval_keys = load_all_eval_keys()
    s2_new_raw = []
    s2_path_in = V5_DIR / "stage2_cot/stage2_cot_v5.jsonl"
    if s2_path_in.exists():
        for ln in s2_path_in.read_text(encoding="utf-8").splitlines():
            if ln.strip():
                s2_new_raw.append(json.loads(ln))

    passing_drugs = [r for r in s2_new_raw if r.get("qc_pass") and r.get("modality") == "drug_small_molecule"]
    passing_genes = [r for r in s2_new_raw if r.get("qc_pass") and r.get("modality") != "drug_small_molecule"]

    # Also load existing 498 v3 gene cold-start traces
    v3_df = pd.read_parquet(ROOT / "data/verl_v3/sft_coldstart_gpt62_v3.parquet")
    v3_genes: list[dict[str, Any]] = []
    for _, row in v3_df.iterrows():
        cl, tgt = str(row["cell_line"]).strip(), str(row["gene_target"]).strip()
        assert (cl, tgt) not in eval_keys, f"Eval leak in v3 SFT: {(cl, tgt)}"
        v3_genes.append({
            "source": "v3_perturb_gene_cot",
            "entity": f"{cl}|{tgt}",
            "messages": list(row["messages"]),
        })

    # Verify 0 eval leakage across all new Stage-2 CoTs
    drug_s2_rows: list[dict[str, Any]] = []
    for r in passing_drugs:
        cl, tgt = str(r["cell_line"]).strip(), str(r["gene_target"]).strip()
        assert (cl, tgt) not in eval_keys, f"Eval leak in v5 drug CoT: {(cl, tgt)}"
        rec = {"source": "v5_perturb_drug_cot", "entity": f"{cl}|{tgt}", "messages": r["messages"]}
        # RFT weighting: 2x for high-signal traces (p20 >= 0.10 or spec_hits >= 1), 1x otherwise (plus base 2x to balance gene/drug)
        sc = r.get("train_scores", {})
        mult = 2 if (sc.get("p20", 0) >= 0.10 or sc.get("spec_hits", 0) >= 1 or sc.get("up_hits", 0) + sc.get("dn_hits", 0) >= 2) else 1
        for _ in range(mult):
            drug_s2_rows.append(rec)

    gene_s2_rows: list[dict[str, Any]] = []
    for r in passing_genes:
        cl, tgt = str(r["cell_line"]).strip(), str(r["gene_target"]).strip()
        assert (cl, tgt) not in eval_keys, f"Eval leak in v5 gene CoT: {(cl, tgt)}"
        rec = {"source": "v5_perturb_gene_cot", "entity": f"{cl}|{tgt}", "messages": r["messages"]}
        sc = r.get("train_scores", {})
        mult = 2 if (sc.get("p20", 0) >= 0.15 or sc.get("spec_hits", 0) >= 1) else 1
        for _ in range(mult):
            gene_s2_rows.append(rec)

    # Combine gene CoTs (new v5 regulon/K562-enriched + existing v3 498)
    all_gene_s2 = gene_s2_rows + v3_genes
    # Balance drug rows close to gene rows if drug_s2_rows is smaller
    if drug_s2_rows and len(drug_s2_rows) < int(0.85 * len(all_gene_s2)):
        extra_d = rng.sample(drug_s2_rows, min(len(drug_s2_rows), len(all_gene_s2) - len(drug_s2_rows)))
        drug_s2_rows.extend(extra_d)

    # Stratified World-Knowledge Replay in Stage-2 (prevents catastrophic forgetting of all 5 layers!)
    replay_rows: list[dict[str, Any]] = []
    replay_rows.extend(rng.sample(v_reg, min(len(v_reg), 180)))
    replay_rows.extend(rng.sample(v_br, min(len(v_br), 220)))
    replay_rows.extend(rng.sample(v_ctx, min(len(v_ctx), 180)))
    replay_rows.extend(rng.sample(v_con, min(len(v_con), 320)))
    replay_rows.extend(rng.sample(v_gene, min(len(v_gene), 500)))
    replay_rows.extend(rng.sample(v_drug, min(len(v_drug), 260)))

    stage2_rows = all_gene_s2 + drug_s2_rows + replay_rows
    rng.shuffle(stage2_rows)
    s2_stats = verify_no_empty_think(stage2_rows, "Stage-2")
    s2_path = OUT_DIR / "sft_stage2_dual_modality_v5.parquet"
    pd.DataFrame(stage2_rows).to_parquet(s2_path, index=False)

    # 3. Write comprehensive audit report
    audit = {
        "raw_counts": {
            "regulons": len(regulons),
            "bridges": len(bridges),
            "contexts": len(contexts),
            "contrastive": len(contrastive),
            "genes_v5_upgraded": len(genes_v5),
            "genes_v4_fallback": len(genes_v4_fb),
            "genes_total": len(genes),
            "drugs_v5_upgraded": len(drugs_v5),
            "drugs_v4_fallback": len(drugs_v4_fb),
            "drugs_total": len(drugs),
            "stage2_new_total": len(s2_new_raw),
            "stage2_new_passing_drugs": len(passing_drugs),
            "stage2_new_passing_genes": len(passing_genes),
            "stage2_v3_genes": len(v3_genes),
        },
        "stage1_parquet": {
            "path": str(s1_path),
            **s1_stats,
            "source_breakdown": dict(Counter(r["source"] for r in stage1_rows)),
        },
        "stage2_parquet": {
            "path": str(s2_path),
            **s2_stats,
            "gene_cot_rows": len(all_gene_s2),
            "drug_cot_rows": len(drug_s2_rows),
            "replay_rows": len(replay_rows),
            "source_breakdown": dict(Counter(r["source"] for r in stage2_rows)),
        },
        "stage2_new_quality": {
            "drug_mean_cot_grounding": round(sum(r["cot_grounding"] for r in passing_drugs) / max(len(passing_drugs), 1), 4),
            "gene_mean_cot_grounding": round(sum(r["cot_grounding"] for r in passing_genes) / max(len(passing_genes), 1), 4),
            "drug_mean_hgnc_rate": round(sum(r["hgnc_rate"] for r in passing_drugs) / max(len(passing_drugs), 1), 4),
            "gene_mean_hgnc_rate": round(sum(r["hgnc_rate"] for r in passing_genes) / max(len(passing_genes), 1), 4),
            "drug_mean_train_p20": round(sum(r["train_scores"]["p20"] for r in passing_drugs) / max(len(passing_drugs), 1), 4),
            "gene_mean_train_p20": round(sum(r["train_scores"]["p20"] for r in passing_genes) / max(len(passing_genes), 1), 4),
            "drug_mean_pred_size": round(sum(r["pred_size"] for r in passing_drugs) / max(len(passing_drugs), 1), 1),
            "gene_mean_pred_size": round(sum(r["pred_size"] for r in passing_genes) / max(len(passing_genes), 1), 1),
        },
        "leakage_checks": {
            "no_kd_gene_overlap": 0,
            "no_kd_drug_overlap": 0,
            "stage2_eval_3045_overlap": 0,
            "verified_strict_no_kd_genes_count": len(no_kd_g),
            "verified_strict_no_kd_drugs_count": len(no_kd_d),
        },
    }
    audit_path = OUT_DIR / "v5_dataset_audit.json"
    audit_path.write_text(json.dumps(audit, indent=2, ensure_ascii=False), encoding="utf-8")
    print(json.dumps(audit, indent=2, ensure_ascii=False))


if __name__ == "__main__":
    main()
