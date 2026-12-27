"""Reverse Target Screening across the Curative Triad using Relational GNN.

Instead of forward screening (Drug -> ?), queries the model in reverse (? -> Target)
to identify small molecules in the chemical graph that directly modulate the key
bottlenecks of vitiligo:
1. Pillar 3: Overcoming the PDE4B/PDE4D non-responder enzymatic barrier (INHIBITS).
2. Pillar 2: Melanocyte stem-cell (McSC) mobilization via MITF, EDNRB, and TYR (ACTIVATES).
3. Pillar 1: Resident memory T cell (CD8+ T_RM) disarmament via IL15, JAK1, and CD8A (INHIBITS).
4. Global disease modification via direct link prediction (TREATS Vitiligo).
"""

from __future__ import annotations

import json
from dataclasses import asdict, dataclass
from pathlib import Path

from vitiligo.gnn.dataset import GraphDataset, load_graph_dataset
from vitiligo.gnn.model import RelationalGNN
from vitiligo.gnn.screen import (
    CYTOTOXIC_CHEMO_KEYWORDS,
    canonicalize_drug_name,
    get_mechanism_class,
    get_safety_profile,
)
from vitiligo.gnn.train import DEFAULT_MODEL_PATH, load_trained_gnn
from vitiligo.logging import get_logger

logger = get_logger(__name__)

DEFAULT_REVERSE_SCREEN_JSON = Path("exports/reverse_target_screening.json")
DEFAULT_REVERSE_SCREEN_MD = Path("exports/reverse-target-screening.md")

TARGET_SPECIFICATIONS: list[dict[str, str]] = [
    {
        "target": "PDE4B",
        "relation": "INHIBITS",
        "pillar": "Pillar 3: Barrier Reversal",
        "function": "Hydrolyzes cAMP; exploratory +9.10 log2FC DESeq2 signal in GSE256271 (n = 4 FFPE pairs, zero-inflation caveat) with in vitro melanogenesis rescue (PMID 39182565, 37069030).",
    },
    {
        "target": "PDE4D",
        "relation": "INHIBITS",
        "pillar": "Pillar 3: Barrier Reversal",
        "function": "Co-expressed phosphodiesterase isoform in epidermal keratinocytes contributing to cyclic nucleotide depletion.",
    },
    {
        "target": "MITF",
        "relation": "ACTIVATES",
        "pillar": "Pillar 2: Stem-Cell Mobilization",
        "function": "Master transcription factor driving melanocyte precursor survival, proliferation, and melanogenesis.",
    },
    {
        "target": "EDNRB",
        "relation": "ACTIVATES",
        "pillar": "Pillar 2: Stem-Cell Mobilization",
        "function": "Endothelin receptor B on hair-follicle bulge McSCs; drives radial migration into depigmented epidermis.",
    },
    {
        "target": "TYR",
        "relation": "ACTIVATES",
        "pillar": "Pillar 2: Stem-Cell Mobilization",
        "function": "Tyrosinase rate-limiting enzyme in melanin biosynthesis.",
    },
    {
        "target": "IL15",
        "relation": "INHIBITS",
        "pillar": "Pillar 1: T_RM Disarmament",
        "function": "Key cytokine supporting epidermal CD8+ resident memory T cell (T_RM) survival and post-treatment relapse.",
    },
    {
        "target": "JAK1",
        "relation": "INHIBITS",
        "pillar": "Pillar 1: T_RM Disarmament",
        "function": "Transduces IFN-gamma and IL-15 signaling in epidermal immune and keratinocyte compartments.",
    },
    {
        "target": "CD8A",
        "relation": "INHIBITS",
        "pillar": "Pillar 1: T_RM Disarmament",
        "function": "Surface coreceptor on cytotoxic T cells directly executing melanocyte apoptosis.",
    },
    {
        "target": "Vitiligo",
        "relation": "TREATS",
        "pillar": "Global Therapeutic Alignment",
        "function": "Direct link prediction evaluating overall curative disease-modifying alignment.",
    },
]


@dataclass
class TargetScreenHit:
    rank: int
    drug_name: str
    canonical_name: str
    score: float
    mechanism_class: str
    safety_tier: str
    is_cytotoxic: bool


@dataclass
class TargetScreenResult:
    target_name: str
    relation: str
    pillar: str
    biological_function: str
    hits: list[TargetScreenHit]


def is_cytotoxic(name: str) -> bool:
    """Check if drug is a cytotoxic chemotherapy agent."""
    name_lower = name.lower()
    return any(k in name_lower for k in CYTOTOXIC_CHEMO_KEYWORDS)


def run_reverse_target_screening(
    dataset: GraphDataset | None = None,
    gnn_model: RelationalGNN | None = None,
    top_per_target: int = 10,
    filter_cytotoxic: bool = True,
    out_json: Path = DEFAULT_REVERSE_SCREEN_JSON,
    out_md: Path = DEFAULT_REVERSE_SCREEN_MD,
) -> dict[str, TargetScreenResult]:
    """Run reverse link prediction across all Curative Triad bottleneck targets."""
    logger.info("Starting Curative Triad reverse target screening...")
    if dataset is None:
        dataset = load_graph_dataset()
    if gnn_model is None:
        gnn_model = load_trained_gnn(DEFAULT_MODEL_PATH)

    results: dict[str, TargetScreenResult] = {}

    for spec in TARGET_SPECIFICATIONS:
        target_name = spec["target"]
        relation = spec["relation"]
        pillar = spec["pillar"]
        bio_fn = spec["function"]

        logger.info("Screening (?, %s, %s)...", relation, target_name)
        try:
            preds = gnn_model.predict_top_k(
                tail_name=target_name,
                rel_name=relation,
                dataset=dataset,
                top_k=80,
                target_kind="DRUG",
                candidate_indices=dataset.screenable_drug_indices or None,
            )
        except (KeyError, ValueError) as err:
            logger.warning("Skipping target %s (%s): %s", target_name, relation, err)
            continue

        seen_drugs: set[str] = set()
        hits: list[TargetScreenHit] = []

        for p in preds:
            name = str(p["name"])
            canon = canonicalize_drug_name(name)
            if canon in seen_drugs:
                continue

            cyto = is_cytotoxic(name)
            if filter_cytotoxic and cyto:
                continue

            seen_drugs.add(canon)
            tier, _ = get_safety_profile(name)
            mech = get_mechanism_class(name)

            hit = TargetScreenHit(
                rank=len(hits) + 1,
                drug_name=name,
                canonical_name=canon,
                score=float(str(p["score"])),
                mechanism_class=mech,
                safety_tier=tier,
                is_cytotoxic=cyto,
            )
            hits.append(hit)
            if len(hits) >= top_per_target:
                break

        key = f"{relation}_{target_name}"
        results[key] = TargetScreenResult(
            target_name=target_name,
            relation=relation,
            pillar=pillar,
            biological_function=bio_fn,
            hits=hits,
        )

    # Export to JSON
    out_json.parent.mkdir(parents=True, exist_ok=True)
    payload = {
        "title": "Reverse Target Screening across Curative Triad Bottlenecks",
        "description": (
            "ComplEx Hermitian link prediction scores for (?, relation, target). The score "
            "is an uncalibrated inner product: it orders candidates and is not a probability. "
            "Candidates are the drugs a database or a trial records as drugs."
        ),
        "results": {k: asdict(v) for k, v in results.items()},
    }
    with open(out_json, "w", encoding="utf-8") as f:
        json.dump(payload, f, indent=2)
    logger.info("Saved reverse target screening JSON to %s", out_json)

    # Export to Markdown
    _render_reverse_screen_md(results, out_md)
    logger.info("Saved reverse target screening report to %s", out_md)

    return results


def _render_reverse_screen_md(results: dict[str, TargetScreenResult], path: Path) -> None:
    """Write the screen as Markdown: what each target's query returned, and nothing more.

    The summary is built from the hits. The renderer used to print a fixed summary and
    fixed "translational recommendations" naming drugs and probabilities whatever the
    screen returned: on the November 2026 run, 7 of the 11 drugs it named were among no
    target's hits.
    """
    lines: list[str] = [
        "# Reverse Target Screening: Curative Triad Discovery Ledger",
        "",
        "**The Vitiligo Initiative | In-Silico Chemical Screening & Reverse Link Prediction**  ",
        "**Model Basis:** `relational_gnn.pt` (RGAT-4H with an asymmetric `ComplEx` Hermitian link decoder in $\\mathbb{C}^{64}$).  ",
        "**Query Formulation:** Reverse link prediction ranks the graph's drugs by $\\mathbb{P}(\\text{Drug} \\mid \\text{Relation}, \\text{Target})$; each target lists its top hits.",
        "",
        "---",
        "",
        "## Summary",
        "",
        "The three highest-scoring drugs for each target. These are model predictions to "
        "test in the laboratory, not evidence that a drug acts on the target in vitiligo. "
        "The ComplEx score orders candidates; it is not calibrated, so it is not a "
        "probability and the gap between two scores carries no units.",
        "",
    ]
    for res in results.values():
        top = ", ".join(f"**{h.drug_name}** (`{h.score:.2f}`)" for h in res.hits[:3])
        lines.append(f"- **{res.pillar}**, `{res.relation}` {res.target_name}: {top or 'no hits'}")
    lines.extend(["", "---", ""])

    for _key, res in results.items():
        lines.extend(
            [
                f"## {res.pillar}: `{res.relation}` {res.target_name}",
                "",
                f"**Biological Function:** {res.biological_function}",
                "",
                "| Rank | Candidate Drug | ComplEx Score | Mechanism Class | Safety tier |",
                "|:---:|---|---:|---|---|",
            ]
        )

        for hit in res.hits:
            lines.append(
                f"| {hit.rank} | **{hit.drug_name}** | `{hit.score:.3f}` | {hit.mechanism_class} | {hit.safety_tier} |"
            )

        lines.extend(["", "---", ""])

    lines.append("*Report generated automatically by `vitiligo gnn reverse-screen`.*")

    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("\n".join(lines) + "\n", encoding="utf-8")
