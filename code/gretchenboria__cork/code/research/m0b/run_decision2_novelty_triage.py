"""Live EuropePMC + Gemini Decision 2 (0 output tokens) novelty & evidence triage.

For every Steroid-Sparing Cytokine-Storm Uncoupler candidate and control across:
- Compartment A: Primary Human CD14+ Monocytes under CAR-T CRS Storm (IFN-gamma + TNF-alpha + IL-1beta)
- Compartment B: Zero-Shot Primary Human CD4+ T / Treg Cells under Autoimmune Th17 Storm (IL-6 + IL-23)

1. Queries live EuropePMC REST API for top published biomedical abstracts matching the exact
   (intervention + storm trigger + human cell compartment + steroid-sparing/antiviral/Treg preservation) axis.
2. Batches all classification questions into `gemini-decision-2` (`v1beta`, `0` output tokens,
   zero citation-hallucination surface) using `GEMINI_API_KEY` from the environment.
3. Saves structured PMIDs, calibrated probability distributions, and Known-vs-Novel discovery labels
   to `research/m0b/decision2_novelty_triage.json`.
"""
from __future__ import annotations

import json
import os
import pathlib
import time
from typing import Any

from google import genai
import requests

REPO_ROOT = pathlib.Path(__file__).resolve().parents[2]
DECISION_MODEL_ID = os.environ.get("GEMINI_DECISION_MODEL", "gemini-decision-2")

CANDIDATE_HYPOTHESES: list[dict[str, str]] = [
    {
        "run_key": "crs_storm_untreated_mono",
        "compartment": "monocytes",
        "target": "IFN-gamma + TNF-alpha + IL-1beta (Untreated CRS Storm)",
        "query": '("IFN-gamma" OR "IFNG") AND ("TNF" OR "TNF-alpha") AND ("IL-1beta" OR "cytokine release syndrome") AND monocyte',
        "hypothesis": "Synergistic IFN-gamma + TNF-alpha + IL-1beta stimulation drives acute pyrogenic cytokine release syndrome (IL1B, IL6, CXCL8, CCL2) in human monocytes.",
    },
    {
        "run_key": "crs_dexamethasone_mono",
        "compartment": "monocytes",
        "target": "Dexamethasone (1 uM) + CRS Storm",
        "query": 'Dexamethasone AND ("cytokine release syndrome" OR monocyte) AND ("interferon" OR "ISG15" OR "antiviral")',
        "hypothesis": "Dexamethasone suppresses monocyte cytokine release syndrome chemokines/IL-1beta/IL-6 while also broadly suppressing protective Type-I interferon antiviral ISGs.",
    },
    {
        "run_key": "crs_ruxolitinib_mono",
        "compartment": "monocytes",
        "target": "Ruxolitinib (1 uM JAK1/2i) + CRS Storm",
        "query": 'Ruxolitinib AND ("cytokine release syndrome" OR "macrophage activation") AND ("interferon" OR monocyte)',
        "hypothesis": "JAK1/2 inhibition with Ruxolitinib blunts CAR-T cytokine release syndrome inflammation in human myeloid cells but concurrently blocks JAK-STAT antiviral interferon signaling.",
    },
    {
        "run_key": "crs_irak4_kd_mono",
        "compartment": "monocytes",
        "target": "IRAK4 Knockdown + CRS Storm",
        "query": 'IRAK4 AND (monocyte OR macrophage) AND ("IFN-gamma" OR "cytokine release syndrome") AND ("ISG" OR "antiviral" OR "sparing")',
        "hypothesis": "Selective IRAK4 blockade under combined IFN-gamma + TNF-alpha + IL-1beta CRS storm silences MyD88/IL-1R pyrogenic cytokines while sparing STAT1 antiviral ISGs and MHC-I antigen presentation in primary human monocytes.",
    },
    {
        "run_key": "crs_deucravacitinib_mono",
        "compartment": "monocytes",
        "target": "Deucravacitinib (1 uM Allosteric TYK2i) + CRS Storm",
        "query": '(Deucravacitinib OR "BMS-986165") AND ("cytokine release syndrome" OR ("IFN-gamma" AND "TNF" AND monocyte))',
        "hypothesis": "Allosteric TYK2 pseudokinase inhibition with Deucravacitinib during human monocyte IFN-gamma + TNF-alpha + IL-1beta CRS storm selectively uncouples pyrogenic chemokines from basal/protective antigen-presenting competence.",
    },
    {
        "run_key": "crs_pde4b_kd_mono",
        "compartment": "monocytes",
        "target": "PDE4B Knockdown + CRS Storm",
        "query": 'PDE4B AND ("cytokine release syndrome" OR ("IFN-gamma" AND "TNF")) AND "human monocyte" AND ("ISG15" OR "MX1" OR "antiviral")',
        "hypothesis": "Selective PDE4B knockdown in primary human CD14+ monocytes exposed to triple IFN-gamma + TNF-alpha + IL-1beta CRS storm suppresses pyrogenic TNF/IL1B/CCL2 while preserving protective antiviral ISGs and HLA class I.",
    },
    {
        "run_key": "crs_ripk1_kd_mono",
        "compartment": "monocytes",
        "target": "RIPK1 Knockdown + CRS Storm",
        "query": 'RIPK1 AND ("IFN-gamma" OR "IFNG") AND "TNF" AND (PANoptosis OR "cytokine storm") AND (monocyte OR macrophage)',
        "hypothesis": "RIPK1 inhibition/knockdown blocks synergistic TNF-alpha + IFN-gamma inflammatory PANoptosis and pyrogenic cytokine amplification while sparing interferon antiviral gene transcription.",
    },
    {
        "run_key": "crs_hdac6_kd_mono",
        "compartment": "monocytes",
        "target": "HDAC6 Knockdown + CRS Storm",
        "query": 'HDAC6 AND ("cytokine release syndrome" OR ("IFN-gamma" AND "TNF" AND "IL-1beta")) AND "human monocyte" AND "antiviral"',
        "hypothesis": "Isoform-selective HDAC6 knockdown in primary human monocytes under triple IFN-gamma + TNF-alpha + IL-1beta CRS storm dampens pyrogenic inflammasome/chemokine output without steroid-like antiviral ISG collapse.",
    },
    {
        "run_key": "crs_acod1_act_mono",
        "compartment": "monocytes",
        "target": "ACOD1 Activation (Endogenous Itaconate) + CRS Storm",
        "query": '(ACOD1 OR IRG1) AND ("CRISPRa" OR activation) AND ("cytokine release syndrome" OR ("IFN-gamma" AND "TNF" AND "IL-1beta")) AND "human monocyte"',
        "hypothesis": "Transcriptional activation of endogenous ACOD1 (aconitate decarboxylase / itaconate synthesis) in primary human CD14+ monocytes under triple CRS storm uncouples pyrogenic IL-1beta/chemokine storm from antiviral ISG defense.",
    },
    {
        "run_key": "treg_il6_il23_storm",
        "compartment": "cd4_treg",
        "target": "IL-6 + IL-23 Pathogenic Th17 Storm (Zero-Shot CD4/Treg)",
        "query": '"IL-6" AND "IL-23" AND ("Treg" OR "FOXP3") AND ("Th17" OR "destabilization" OR "plasticity") AND human',
        "hypothesis": "Combined IL-6 + IL-23 stimulation destabilizes human FOXP3+ regulatory/CD4 T cells toward pathogenic Th17/inflammatory transcription.",
    },
    {
        "run_key": "treg_il2_pos_ctrl",
        "compartment": "cd4_treg",
        "target": "IL-2 Treg Maintenance (Positive Control)",
        "query": '"IL-2" AND "FOXP3" AND "IL2RA" AND "CTLA4" AND "human Treg" AND stability',
        "hypothesis": "Low-dose/direct IL-2 signaling maintains FOXP3, IL2RA (CD25), and CTLA4 lineage stability and suppressive identity in human regulatory CD4+ T cells.",
    },
    {
        "run_key": "treg_dexamethasone_storm",
        "compartment": "cd4_treg",
        "target": "Dexamethasone (1 uM) + IL-6/IL-23 Storm",
        "query": 'Dexamethasone AND ("CD4" OR "Treg") AND ("IL-6" OR "IL-23") AND ("apoptosis" OR "immunosuppression")',
        "hypothesis": "Dexamethasone broadly suppresses T-cell cytokine and proliferation programs under IL-6 + IL-23 exposure at the cost of global T-cell effector/antiviral competence.",
    },
    {
        "run_key": "treg_tyk2_kd_storm",
        "compartment": "cd4_treg",
        "target": "TYK2 Knockdown + IL-6/IL-23 Storm",
        "query": 'TYK2 AND "IL-23" AND ("Treg" OR "CD4") AND ("Th17" OR "FOXP3") AND human',
        "hypothesis": "TYK2 knockdown blocks IL-23-driven pathogenic Th17 conversion in human CD4+/Treg cells while sparing IL-2/STAT5 FOXP3 regulatory maintenance.",
    },
    {
        "run_key": "treg_stat3_kd_storm",
        "compartment": "cd4_treg",
        "target": "STAT3 Knockdown + IL-6/IL-23 Storm",
        "query": 'STAT3 AND "IL-6" AND "IL-23" AND "FOXP3" AND "human Treg"',
        "hypothesis": "STAT3 knockdown directly blocks dual IL-6 + IL-23 STAT3 signaling in human regulatory T cells, preventing FOXP3 loss and inflammatory Th17 skewing.",
    },
    {
        "run_key": "treg_ptpn2_kd_storm",
        "compartment": "cd4_treg",
        "target": "PTPN2 Knockdown + IL-6/IL-23 Storm",
        "query": 'PTPN2 AND "IL-6" AND "IL-23" AND "human Treg" AND "single-cell"',
        "hypothesis": "PTPN2 knockdown in primary human Treg/CD4 T cells under combined IL-6 + IL-23 storm modulates STAT5 vs STAT1/3 balance to test whether FOXP3 stability is preserved or subverted.",
    },
    {
        "run_key": "treg_prdm1_act_storm",
        "compartment": "cd4_treg",
        "target": "PRDM1 (Blimp-1) Activation + IL-6/IL-23 Storm",
        "query": '(PRDM1 OR "Blimp-1") AND ("CRISPRa" OR overexpression) AND "IL-6" AND "IL-23" AND "human Treg"',
        "hypothesis": "Transcriptional activation of PRDM1 (Blimp-1) in primary human CD4+/Treg cells under dual IL-6 + IL-23 storm locks effector-Treg identity (IL10, CTLA4, ICOS) against Th17 conversion.",
    },
]


def resolve_api_key() -> str:
    env_key = os.environ.get("GEMINI_API_KEY") or os.environ.get("GOOGLE_API_KEY")
    if env_key and env_key.strip():
        return env_key.strip()
    raise RuntimeError("Set GEMINI_API_KEY (or GOOGLE_API_KEY) in your environment before running Decision 2 triage.")


def fetch_europepmc(query: str, page_size: int = 4) -> tuple[int, list[dict[str, str]]]:
    last_exc: Exception | None = None
    data: dict[str, Any] = {}
    for attempt in range(1, 5):
        try:
            resp = requests.get(
                "https://www.ebi.ac.uk/europepmc/webservices/rest/search",
                params={
                    "query": f"({query}) AND SRC:MED",
                    "format": "json",
                    "resultType": "core",
                    "synonym": "false",
                    "pageSize": str(page_size),
                },
                headers={"User-Agent": "cork-decision2-triage/0.2"},
                timeout=45,
            )
            resp.raise_for_status()
            data = resp.json()
            break
        except Exception as exc:
            last_exc = exc
            wait_s = 2.0 * attempt
            print(f"  [EuropePMC retry {attempt}/4] {exc}; sleeping {wait_s:.1f}s...", flush=True)
            time.sleep(wait_s)
    else:
        raise RuntimeError(f"EuropePMC failed after 4 retries: {last_exc}")
    hit_count = int(data.get("hitCount", 0))
    papers: list[dict[str, str]] = []
    for item in data.get("resultList", {}).get("result", []):
        pmid = str(item.get("pmid") or item.get("id") or "")
        title = str(item.get("title") or "").strip()
        journal = str(item.get("journalTitle") or item.get("bookOrReportDetails", {}).get("publisher") or "Preprint")
        year = str(item.get("pubYear") or "")
        abstract = str(item.get("abstractText") or "").strip()
        # Strip inline HTML tags from EuropePMC abstracts
        clean_abs = abstract.replace("<h4>", " ").replace("</h4>", ": ").replace("<p>", " ").replace("</p>", " ")
        papers.append(
            {
                "pmid": pmid,
                "title": title,
                "journal": journal,
                "year": year,
                "abstract_snippet": clean_abs[:650],
            }
        )
    return hit_count, papers


def main() -> None:
    api_key = resolve_api_key()
    client = genai.Client(api_key=api_key, http_options={"api_version": "v1beta"})

    out_records: dict[str, Any] = {}
    total_latency_ms = 0.0
    total_input_tokens = 0
    total_output_tokens = 0

    for idx, item in enumerate(CANDIDATE_HYPOTHESES, start=1):
        rk = item["run_key"]
        hit_count, papers = fetch_europepmc(item["query"], page_size=4)
        evidence_blob = "\n\n".join(
            f"[Paper {i+1} | PMID:{p['pmid']} | {p['journal']} {p['year']}] {p['title']}\nAbstract: {p['abstract_snippet']}"
            for i, p in enumerate(papers)
        ) or "ZERO_PUBLISHED_PAPERS_FOUND_IN_EUROPEPMC"

        decision_input = (
            f"Hypothesis under evaluation:\n{item['hypothesis']}\n\n"
            f"EuropePMC exact query hit count: {hit_count}\n"
            f"Retrieved biomedical literature abstracts:\n{evidence_blob}"
        )

        questions = {
            "novelty_tier": {
                "type": "choice",
                "instructions": "Classify whether this exact human primary-cell combinatorial perturbation hypothesis is already established in published literature or represents an unreported/white-space discovery context.",
                "criteria": {
                    "established_benchmark": "Retrieved papers directly demonstrate this exact mechanism and selective outcome in human cells or clinical studies.",
                    "indirect_or_partial": "Retrieved papers test related pathways, mouse models, or single stimuli, but do not directly test this exact combinatorial steroid-sparing uncoupling context in primary human cells.",
                    "white_space_discovery": "Zero or negligible direct primary human experimental studies test this specific intervention + cytokine-storm combination.",
                },
            },
            "human_evidence_maturity": {
                "type": "score",
                "instructions": "Grade the maturity of direct published experimental evidence in primary human immune cells for this specific hypothesis.",
                "criteria": [
                    "Level 0 (Unexplored White Space): No direct published experimental evidence for this exact target + storm combination in human primary cells.",
                    "Level 1 (Mechanistic Inference Only): Pathway components studied separately or only in cell lines / murine models.",
                    "Level 2 (Partial Human Evidence): Tested in human cells under single-cytokine or adjacent disease conditions, without full storm-vs-antiviral/Treg uncoupling readout.",
                    "Level 3 (Direct Human Primary-Cell Evidence): Directly measured in primary human monocytes or CD4/Treg cells with matching transcriptional or cytokine readouts.",
                    "Level 4 (Clinical / Gold-Standard Benchmark): Well-established clinical or textbook human immunology benchmark.",
                ],
            },
            "has_direct_primary_human_test": {
                "type": "noul",
                "instructions": "Do the retrieved abstracts report a direct experiment testing this exact intervention under this exact multi-cytokine storm in primary human monocytes or human Treg cells?",
            },
        }

        t0 = time.perf_counter()
        res = client.decisions.create(
            model=DECISION_MODEL_ID,
            input=decision_input,
            questions=questions,
        )
        dt_ms = round((time.perf_counter() - t0) * 1000.0, 1)
        total_latency_ms += dt_ms

        dumped = res.model_dump()
        usage = dumped.get("usage", {})
        in_tok = int(usage.get("prompt_token_count") or usage.get("input_tokens") or usage.get("total_tokens") or 0)
        out_tok = int(usage.get("total_output_tokens") or usage.get("candidates_token_count") or 0)
        assert out_tok == 0, f"Expected 0 output tokens from {DECISION_MODEL_ID}, got {out_tok}"
        total_input_tokens += in_tok
        total_output_tokens += out_tok

        ans = dumped["answers"]
        nov = ans["novelty_tier"]
        mat = ans["human_evidence_maturity"]
        dir_test = ans["has_direct_primary_human_test"]

        top_choice = str(nov.get("choice", ""))
        choice_conf = float(nov.get("confidence", 0.0))
        abstained = choice_conf < 0.70

        out_records[rk] = {
            "run_key": rk,
            "compartment": item["compartment"],
            "target": item["target"],
            "hypothesis": item["hypothesis"],
            "europepmc_query": item["query"],
            "europepmc_hit_count": hit_count,
            "top_papers": [
                {"pmid": p["pmid"], "title": p["title"], "journal": p["journal"], "year": p["year"]}
                for p in papers[:3]
                if p["pmid"]
            ],
            "decision2": {
                "model_id": DECISION_MODEL_ID,
                "latency_ms": dt_ms,
                "output_tokens": out_tok,
                "novelty_choice": top_choice,
                "novelty_confidence": round(choice_conf, 6),
                "novelty_distribution": nov.get("distribution") or nov.get("probabilities") or {},
                "abstained_to_human_review": abstained,
                "evidence_maturity_expected_0_to_4": round(float(mat.get("score", 0.0)), 4),
                "evidence_maturity_confidence": round(float(mat.get("confidence", 0.0)), 6),
                "direct_human_test_prob": round(float(dir_test.get("noul", 0.0)), 6),
                "direct_human_test_confidence": round(float(dir_test.get("confidence", 0.0)), 6),
            },
        }
        print(
            f"[{idx}/{len(CANDIDATE_HYPOTHESES)}] {rk}: hits={hit_count} | "
            f"class={top_choice} (conf={choice_conf:.3f}) | "
            f"maturity={float(mat.get('score', 0.0)):.2f}/4 | P(direct)={float(dir_test.get('noul', 0.0)):.3f} | {dt_ms}ms",
            flush=True,
        )

    out_bundle = {
        "decision_model_id": DECISION_MODEL_ID,
        "api_version": "v1beta",
        "total_hypotheses_scored": len(out_records),
        "total_output_tokens": total_output_tokens,
        "mean_latency_ms": round(total_latency_ms / max(1, len(out_records)), 1),
        "preregistered_choice_confidence_floor": 0.70,
        "records": out_records,
    }
    dst = REPO_ROOT / "research/m0b/decision2_novelty_triage.json"
    dst.write_text(json.dumps(out_bundle, indent=2), encoding="utf-8")
    print(f"Saved {dst} ({dst.stat().st_size / 1024:.1f} KiB, 0 output tokens verified)", flush=True)


if __name__ == "__main__":
    main()
