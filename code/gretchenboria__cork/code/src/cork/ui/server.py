"""HTTP pipeline map, 6-axis biological fingerprint, and multi-lens decision UI for CellGemma.

Zero external dependencies, zero synthetic fixtures:
- Control cells: measured Parse-10M Donor4 PBS CD14+ Monocytes (`n=64`, `525,254` UMI) and
  upstream `controls_sample.subset.json` (`tahoe`, `k562`).
- Pass 1 LM outputs: `google/cellgemma-e4b` (`6212145`, `bfloat16` on NVIDIA L4 GPU) loaded
  from `research/m0b/real_gpu_results.json` and/or streamed live token-by-token from `cuda:0`
  via `/api/stream_live` Server-Sent Events on Cloud Run L4.
- Pass 2 MLP reconstruction: pretrained float32 `ExpressionDecoder` (`model.safetensors`)
  capturing all 13 BatchNorm inputs, 96 post-ReLU neuron activations, signed weight fluxes,
  6 biological program axes, and full-transcriptome top-shifted genes.
"""
from __future__ import annotations

import argparse
from dataclasses import asdict
from http import HTTPStatus
from http.server import BaseHTTPRequestHandler, ThreadingHTTPServer
import json
import math
import os
import pathlib
import shutil
import threading
from typing import Any, Iterator, Mapping, Protocol, Sequence
import urllib.parse
import webbrowser

from cork import MANDATORY_DISCLAIMER_BANNER, PINNED_CELLGEMMA_REPO, PINNED_CELLGEMMA_SHA
from cork.arm_scoring import (
    compute_response_divergence,
    compute_specificity_adjusted_divergence,
    evaluate_separation,
)
from cork.contracts import (
    AnyPerturbation,
    CombinatorialPerturbation,
    CytokinePerturbation,
    GeneticPerturbation,
    SmallMoleculePerturbation,
)
from cork.data.control_cells import load_control_profile
from cork.data.kg_sentences import KgSentenceIndex
from cork.decode.expression_decoder import MEAN_GLOBAL_TASK_ONE_HOT, PureExpressionDecoder
from cork.decode.registry import list_decoder_keys
from cork.parse.residuals import MalformedResidualTokenError, ResidualParseError, parse_residual_sequence
from cork.prereg import (
    FrozenPreregistration,
    default_repo_root,
    load_cytokine_symbol_map,
    load_frozen_preregistration,
)
from cork.prompt.builder import build_prompt_bundle
from cork.prompt.perturbations import resolve_cytokine_perturbation

_SHORT_RUN_LABELS: dict[str, tuple[str, str]] = {
    # Compartment A: Primary Human CD14+ Monocytes — CAR-T CRS Storm Uncouplers
    "crs_pde4b_kd_mono": ("PDE4B Knockdown + CRS Storm", "CRISPRi Uncoupler · Monocytes"),
    "crs_irak4_kd_mono": ("IRAK4 Knockdown + CRS Storm", "MyD88/IL-1R Kinase · Monocytes"),
    "crs_deucravacitinib_mono": ("Deucravacitinib (1 uM) + CRS Storm", "425 Da Allosteric TYK2i · Monocytes"),
    "crs_acod1_act_mono": ("ACOD1 Activation + CRS Storm", "CRISPRa Itaconate · Monocytes"),
    "crs_hdac6_kd_mono": ("HDAC6 Knockdown + CRS Storm", "CRISPRi Deacetylase · Monocytes"),
    "crs_ripk1_kd_mono": ("RIPK1 Knockdown + CRS Storm", "PANoptosis Kinase · Monocytes"),
    "crs_ruxolitinib_mono": ("Ruxolitinib (1 uM) + CRS Storm", "306 Da Pan-JAK1/2i Ctrl · Monocytes"),
    "crs_dexamethasone_mono": ("Dexamethasone (1 uM) + CRS Storm", "392 Da Broad Steroid Ctrl · Monocytes"),
    "crs_storm_untreated_mono": ("Untreated CRS Storm", "IFN-gamma + TNF-alpha + IL-1beta"),
    # Compartment B: Zero-Shot Primary Human FOXP3+ Treg — Autoimmune IL-6 + IL-23 Storm
    "treg_tyk2_kd_storm": ("TYK2 Knockdown + IL-6/IL-23 Storm", "Zero-Shot CRISPRi · Human Treg"),
    "treg_stat3_kd_storm": ("STAT3 Knockdown + IL-6/IL-23 Storm", "Zero-Shot CRISPRi · Human Treg"),
    "treg_ptpn2_kd_storm": ("PTPN2 Knockdown + IL-6/IL-23 Storm", "Zero-Shot Phosphatase · Human Treg"),
    "treg_prdm1_act_storm": ("PRDM1 Activation + IL-6/IL-23 Storm", "Zero-Shot Blimp-1 CRISPRa · Human Treg"),
    "treg_il2_pos_ctrl": ("IL-2 Treg Maintenance", "Lineage Positive Ctrl · Human Treg"),
    "treg_dexamethasone_storm": ("Dexamethasone (1 uM) + Storm", "Broad Steroid Ctrl · Human Treg"),
    "treg_il6_il23_storm": ("Untreated IL-6 + IL-23 Storm", "Zero-Shot Pathogenic Storm Ctrl"),
    # Legacy benchmark & preregistered verification runs (retained for API & unit-test parity)
    "adjuvant_provocation_reference": ("IFN-beta", "Cytokine · Monocytes"),
    "m4c_pycard_knockdown_dissociation": ("PYCARD Knockdown + IFN-beta", "CRISPRi + Cytokine"),
    "dexamethasone_orthogonal_control": ("Dexamethasone (1 uM)", "Steroid · Monocytes"),
    "tier_a_nlrp3_gof_overreactor": ("NLRP3 Activation + IL-1beta", "CRISPRa + Cytokine"),
    "tier_b_sting1_hypomorph_contested": ("STING1 Knockdown + IFN-beta", "CRISPRi + Cytokine"),
    "il1b_direct_provocation_parse": ("IL-1beta", "Cytokine · Monocytes"),
    "pycard_knockdown_plus_il1b_parse": ("PYCARD Knockdown + IL-1beta", "CRISPRi + Cytokine"),
    "m2_panobinostat_tahoe": ("Panobinostat (Tahoe)", "0.5 uM HDAC Drug · Cancer"),
    "oligo_ladder_rung_0_5uM": ("Rung 0 · Monomer A", "179 Da @ 5 uM (Tahoe)"),
    "oligo_ladder_rung_1_5uM": ("Rung 1 · Monomer B", "221 Da @ 5 uM (Tahoe)"),
    "oligo_ladder_rung_2_5uM": ("Rung 2 · Dimer", "424 Da @ 5 uM (Tahoe)"),
    "oligo_ladder_rung_3_5uM": ("Rung 3 · Trimer", "628 Da @ 5 uM (Tahoe)"),
    "oligo_ladder_rung_4_5uM": ("Rung 4 · Tetramer", "831 Da @ 5 uM (Tahoe)"),
    "oligo_ladder_rung_5_5uM": ("Rung 5 · Pentamer", "1034 Da @ 5 uM (Tahoe)"),
    "oligo_ladder_rung_6_5uM": ("Rung 6 · Hexamer", "1237 Da @ 5 uM (Tahoe)"),
}

BIOLOGICAL_PROGRAM_AXES: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    (
        "antiviral",
        "Antiviral ISGs",
        ("ISG15", "IFIT1", "IFIT2", "IFIT3", "MX1", "OAS1", "IFI27"),
    ),
    (
        "apc_priming",
        "APC / HLA-I Priming",
        ("CCR7", "CD83", "CD86", "LAMP3", "HLA-A", "TAP1", "B2M"),
    ),
    (
        "chemokines",
        "Chemokine Homing",
        ("CXCL9", "CXCL10", "CXCL11", "CCL5", "CCL2", "CCL8"),
    ),
    (
        "inflammasome",
        "CRS Vascular & MAS Storm",
        ("EDN1", "IL18", "CLEC5A", "C1QC", "TRAF1", "BCL2A1", "S100A8", "S100A9"),
    ),
    (
        "m2_repair",
        "M2 / Steroid Skew",
        ("CD163", "MRC1", "CLEC10A", "LRP1", "MARCHF1", "STAB1", "MERTK"),
    ),
    (
        "stress_growth",
        "Chaperone / Stress",
        ("CDKN1A", "GADD45A", "HSP90AA1", "HSP90B1", "CALR", "NUPR1", "ATF3"),
    ),
)

TREG_PROGRAM_AXES: tuple[tuple[str, str, tuple[str, ...]], ...] = (
    (
        "treg_core",
        "STAT5 & Treg Lineage",
        ("CISH", "SOCS2", "FOXP3", "IL2RA", "CTLA4", "TIGIT", "IKZF2"),
    ),
    (
        "tcell_memory",
        "MHC-I & Homeostasis",
        ("TCF7", "HLA-C", "XAF1", "CMPK2", "B2M", "IL7R"),
    ),
    (
        "suppressive",
        "Suppressive Checkpoints",
        ("LAG3", "ICOS", "IL10", "TGFB1", "ENTPD1", "PDCD1"),
    ),
    (
        "th17_storm",
        "Storm Exhaustion / Drift",
        ("RGS1", "GBP5", "IFITM1", "RORC", "IL17A", "STAT3"),
    ),
    (
        "pro_inflam",
        "Anergy / Steroid Brake",
        ("TOB1", "IFNG", "TNF", "CSF2", "GZMB", "P2RX7"),
    ),
    (
        "antiviral",
        "Antiviral ISGs",
        ("ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "STAT1"),
    ),
)

CRS_PROTECTIVE_GENES: tuple[str, ...] = (
    "ISG15", "IFIT1", "IFIT3", "MX1", "OAS1", "IFI27", "HLA-A", "TAP1", "B2M"
)
CRS_PYROGENIC_GENES: tuple[str, ...] = (
    "EDN1", "IL18", "CCL5", "CLEC5A", "C1QC", "TRAF1", "BCL2A1", "CCL2", "S100A8"
)
TREG_PROTECTIVE_GENES: tuple[str, ...] = (
    "ISG15", "IFIT1", "MX1", "OAS1", "CMPK2", "XAF1", "HLA-C", "CISH", "SOCS2", "TCF7"
)
TREG_PATHOGENIC_GENES: tuple[str, ...] = (
    "RGS1", "GBP5", "IFITM1", "TOB1", "STAT3", "IFNG", "TNF", "IL17A", "RORC"
)


def _axes_for_compartment(compartment: str) -> tuple[tuple[str, str, tuple[str, ...]], ...]:
    if compartment == "cd4_treg":
        return TREG_PROGRAM_AXES
    return BIOLOGICAL_PROGRAM_AXES


def summarize_bio_programs_from_lfc_map(
    gene_to_lfc: Mapping[str, float],
    *,
    compartment: str = "monocytes",
) -> list[dict[str, object]]:
    """Compute 6-axis biological program profile from decoded gene LFCs."""
    axes_out: list[dict[str, object]] = []
    for axis_key, axis_label, gene_tuple in _axes_for_compartment(compartment):
        per_g: dict[str, float] = {}
        acc = 0.0
        cnt = 0
        for sym in gene_tuple:
            if sym in gene_to_lfc:
                val = float(gene_to_lfc[sym])
                per_g[sym] = round(val, 4)
                acc += val
                cnt += 1
        mean_v = (acc / cnt) if cnt > 0 else 0.0
        axes_out.append(
            {
                "key": axis_key,
                "label": axis_label,
                "mean_lfc": round(mean_v, 4),
                "genes": per_g,
            }
        )
    return axes_out


def summarize_storm_uncoupling_from_lfc_map(
    gene_to_lfc: Mapping[str, float],
    *,
    compartment: str = "monocytes",
) -> dict[str, object]:
    """Compute protective immunity / Treg stability vs. pyrogenic / pathogenic storm LFC metrics."""
    prot_list = TREG_PROTECTIVE_GENES if compartment == "cd4_treg" else CRS_PROTECTIVE_GENES
    storm_list = TREG_PATHOGENIC_GENES if compartment == "cd4_treg" else CRS_PYROGENIC_GENES
    prot_genes = {g: round(float(gene_to_lfc[g]), 4) for g in prot_list if g in gene_to_lfc}
    storm_genes = {g: round(float(gene_to_lfc[g]), 4) for g in storm_list if g in gene_to_lfc}
    prot_mean = (sum(prot_genes.values()) / len(prot_genes)) if prot_genes else 0.0
    storm_mean = (sum(storm_genes.values()) / len(storm_genes)) if storm_genes else 0.0
    return {
        "compartment": compartment,
        "protective_lfc": round(prot_mean, 4),
        "storm_lfc": round(storm_mean, 4),
        "uncoupling_index": round(prot_mean - storm_mean, 4),
        "protective_genes": prot_genes,
        "storm_genes": storm_genes,
    }


def fast_bio_programs_incremental(
    *,
    dec: PureExpressionDecoder,
    gene_to_idx: Mapping[str, int],
    baseline: Sequence[float],
    ctrl_expr: Sequence[float],
    up_ranks: Mapping[str, int],
    down_ranks: Mapping[str, int],
    n_up: float,
    n_down: float,
    compartment: str = "monocytes",
) -> list[dict[str, object]]:
    """<0.6ms incremental evaluation of all 6 biological program axes during live GPU token streaming."""
    lfc_subset: dict[str, float] = {}
    for _, _, gene_tuple in _axes_for_compartment(compartment):
        for sym in gene_tuple:
            if sym in lfc_subset:
                continue
            idx = gene_to_idx.get(sym)
            if idx is None:
                continue
            b_val = float(baseline[idx])
            if sym in up_ranks:
                feats = (1.0, float(up_ranks[sym]), n_up, n_down) + MEAN_GLOBAL_TASK_ONE_HOT
                delta, _, _, _ = dec.forward_single(feats, b_val)
            elif sym in down_ranks:
                feats = (0.0, float(down_ranks[sym]), n_up, n_down) + MEAN_GLOBAL_TASK_ONE_HOT
                delta, _, _, _ = dec.forward_single(feats, b_val)
            else:
                delta = 0.0
            lfc_subset[sym] = (b_val + delta) - float(ctrl_expr[idx])
    return summarize_bio_programs_from_lfc_map(lfc_subset, compartment=compartment)


def fast_storm_uncoupling_incremental(
    *,
    dec: PureExpressionDecoder,
    gene_to_idx: Mapping[str, int],
    baseline: Sequence[float],
    ctrl_expr: Sequence[float],
    up_ranks: Mapping[str, int],
    down_ranks: Mapping[str, int],
    n_up: float,
    n_down: float,
    compartment: str = "monocytes",
) -> dict[str, object]:
    """<0.3ms incremental evaluation of Protective vs. Storm uncoupling panels during live GPU streaming."""
    prot_list = TREG_PROTECTIVE_GENES if compartment == "cd4_treg" else CRS_PROTECTIVE_GENES
    storm_list = TREG_PATHOGENIC_GENES if compartment == "cd4_treg" else CRS_PYROGENIC_GENES
    lfc_subset: dict[str, float] = {}
    for sym in (*prot_list, *storm_list):
        if sym in lfc_subset:
            continue
        idx = gene_to_idx.get(sym)
        if idx is None:
            continue
        b_val = float(baseline[idx])
        if sym in up_ranks:
            feats = (1.0, float(up_ranks[sym]), n_up, n_down) + MEAN_GLOBAL_TASK_ONE_HOT
            delta, _, _, _ = dec.forward_single(feats, b_val)
        elif sym in down_ranks:
            feats = (0.0, float(down_ranks[sym]), n_up, n_down) + MEAN_GLOBAL_TASK_ONE_HOT
            delta, _, _, _ = dec.forward_single(feats, b_val)
        else:
            delta = 0.0
        lfc_subset[sym] = (b_val + delta) - float(ctrl_expr[idx])
    return summarize_storm_uncoupling_from_lfc_map(lfc_subset, compartment=compartment)


class LiveGpuStreamerProtocol(Protocol):
    """Protocol implemented by Cloud Run NVIDIA L4 live token streamer."""

    def gpu_status(self) -> dict[str, object]:
        ...

    def stream_live_run(
        self,
        engine: TelemetryEngine,
        query_params: Mapping[str, str],
        stop_event: threading.Event,
    ) -> Iterator[dict[str, object]]:
        ...


class TelemetryEngine:
    """Engine combining measured single-cell controls, NVIDIA L4 CellGemma runs, and safetensors decoders."""

    def __init__(
        self,
        repo_root: pathlib.Path | None = None,
        *,
        gpu_results_path: pathlib.Path | None = None,
        parse_controls_path: pathlib.Path | None = None,
        treg_controls_path: pathlib.Path | None = None,
        novelty_triage_path: pathlib.Path | None = None,
        kg_sentences_path: pathlib.Path | None = None,
        live_streamer: LiveGpuStreamerProtocol | None = None,
    ) -> None:
        self.repo_root = repo_root or default_repo_root()
        self.ref_dir = self.repo_root / "research/m0a/ref_6212145"
        self.vocab_dir = self.repo_root / "research/m0a/vocab"
        self.gpu_results_path = gpu_results_path or (self.repo_root / "research/m0b/real_gpu_results.json")
        self.parse_controls_override = parse_controls_path
        self.treg_controls_path = treg_controls_path or (
            self.repo_root / "research/m0b/real_parse_cd4_treg_controls.json"
        )
        self.novelty_triage_path = novelty_triage_path or (
            self.repo_root / "research/m0b/decision2_novelty_triage.json"
        )
        self.live_streamer = live_streamer
        self._ephemeral_runs: dict[str, dict[str, object]] = {}
        self._ephemeral_perts: dict[str, tuple[str, str, AnyPerturbation]] = {}
        self._ephemeral_compartments: dict[str, str] = {}
        self._profile_cache: dict[str, tuple[str, tuple[str, ...], tuple[float, ...], bool]] = {}

        self.prereg: FrozenPreregistration = load_frozen_preregistration(self.repo_root)
        self.cytokine_map = load_cytokine_symbol_map(self.repo_root)
        kg_path = kg_sentences_path or (self.ref_dir / "kg_sentences.subset.json")
        self.kg_index = KgSentenceIndex(kg_path)
        self.gene_vocab = set(
            (self.vocab_dir / "kg_sentences.keys.txt").read_text(encoding="utf-8").splitlines()
        )
        self.decoders: dict[str, PureExpressionDecoder] = {
            "parse": PureExpressionDecoder.from_local_bundle(self.ref_dir, "parse"),
            "tahoe": PureExpressionDecoder.from_local_bundle(self.ref_dir, "tahoe"),
        }

    def compartment_for_run(self, run_key: str) -> str:
        clean_rk = run_key.replace("live_neg__", "").replace("live_pos__", "").replace("live_", "")
        if run_key in self._ephemeral_compartments:
            return self._ephemeral_compartments[run_key]
        if clean_rk.startswith("treg_") or "_treg_" in run_key:
            return "cd4_treg"
        if clean_rk.startswith("oligo_ladder_rung_") or clean_rk == "m2_panobinostat_tahoe":
            return "tahoe"
        return "monocytes"

    def load_cell_profile(
        self, decoder_key: str, *, run_key: str = ""
    ) -> tuple[str, tuple[str, ...], tuple[float, ...], bool]:
        comp = self.compartment_for_run(run_key) if run_key else ("tahoe" if decoder_key == "tahoe" else "monocytes")
        cache_k = f"{decoder_key}::{comp}"
        if cache_k in self._profile_cache:
            return self._profile_cache[cache_k]

        if decoder_key == "parse" and comp == "cd4_treg" and self.treg_controls_path.is_file():
            raw_treg = json.loads(self.treg_controls_path.read_text(encoding="utf-8"))
            genes_t = tuple(str(g).upper() for g in raw_treg["genes"])
            expr_t = tuple(float(v) for v in raw_treg["expression"])
            out_t = (str(raw_treg["cell_identifier"]), genes_t, expr_t, True)
            self._profile_cache[cache_k] = out_t
            return out_t

        if decoder_key == "parse" and self.parse_controls_override and self.parse_controls_override.is_file():
            raw = json.loads(self.parse_controls_override.read_text(encoding="utf-8"))
            genes = tuple(str(g).upper() for g in raw["genes"])
            expr = tuple(float(v) for v in raw["expression"])
            out_p = (str(raw["cell_identifier"]), genes, expr, True)
            self._profile_cache[cache_k] = out_p
            return out_p

        out_def = load_control_profile(self.repo_root, decoder_key, 0)
        self._profile_cache[cache_k] = out_def
        return out_def

    def _load_novelty_bundle(self) -> dict[str, Any]:
        if not self.novelty_triage_path.is_file():
            return {"records": {}}
        try:
            return json.loads(self.novelty_triage_path.read_text(encoding="utf-8"))
        except Exception:
            return {"records": {}}

    def register_ephemeral_run(
        self,
        run_key: str,
        title: str,
        subtitle: str,
        perturbation: AnyPerturbation,
        run_record: dict[str, object],
    ) -> None:
        self._ephemeral_perts[run_key] = (title, subtitle, perturbation)
        self._ephemeral_runs[run_key] = run_record
        if "compartment" in run_record:
            self._ephemeral_compartments[run_key] = str(run_record["compartment"])

    def _load_gpu_bundle(self) -> dict[str, object]:
        if not self.gpu_results_path.is_file():
            raise FileNotFoundError(
                f"Live GPU results required at {self.gpu_results_path}"
            )
        bundle: dict[str, Any] = json.loads(self.gpu_results_path.read_text(encoding="utf-8"))
        if self._ephemeral_runs:
            ordered = dict(self._ephemeral_runs)
            for rk, rv in bundle.get("runs", {}).items():
                if rk not in ordered:
                    ordered[rk] = rv
            bundle["runs"] = ordered
        return bundle

    def _crs_storm_components(self) -> tuple[CytokinePerturbation, ...]:
        return (
            resolve_cytokine_perturbation("IFN-gamma", self.cytokine_map),
            resolve_cytokine_perturbation("TNF-alpha", self.cytokine_map),
            resolve_cytokine_perturbation("IL-1-beta", self.cytokine_map),
        )

    def _th17_storm_components(self) -> tuple[CytokinePerturbation, ...]:
        return (
            resolve_cytokine_perturbation("IL-6", self.cytokine_map),
            resolve_cytokine_perturbation("IL-23", self.cytokine_map),
        )

    def _perturbation_for_run(self, run_key: str) -> AnyPerturbation:
        if run_key in self._ephemeral_perts:
            return self._ephemeral_perts[run_key][2]

        dex_pert = SmallMoleculePerturbation(
            drug_name="Dexamethasone",
            canonical_smiles="C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO",
            concentration_um=1.0,
            mw_da=392.46,
        )
        ruxo_pert = SmallMoleculePerturbation(
            drug_name="Ruxolitinib",
            canonical_smiles="N#CC[C@H](C1CCCC1)n1cc(-c2ncnc3[nH]ccc23)cn1",
            concentration_um=1.0,
            mw_da=306.37,
        )
        deucra_pert = SmallMoleculePerturbation(
            drug_name="Deucravacitinib",
            canonical_smiles="CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC",
            concentration_um=1.0,
            mw_da=425.45,
        )

        # Compartment A: Monocyte CRS Storm Discovery Runs
        if run_key == "crs_storm_untreated_mono":
            return CombinatorialPerturbation(components=self._crs_storm_components())
        if run_key == "crs_dexamethasone_mono":
            return CombinatorialPerturbation(components=(dex_pert, *self._crs_storm_components()))
        if run_key == "crs_ruxolitinib_mono":
            return CombinatorialPerturbation(components=(ruxo_pert, *self._crs_storm_components()))
        if run_key == "crs_deucravacitinib_mono":
            return CombinatorialPerturbation(components=(deucra_pert, *self._crs_storm_components()))
        if run_key == "crs_irak4_kd_mono":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("IRAK4", "knockdown", is_genotype_proxy=False), *self._crs_storm_components())
            )
        if run_key == "crs_pde4b_kd_mono":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("PDE4B", "knockdown", is_genotype_proxy=False), *self._crs_storm_components())
            )
        if run_key == "crs_ripk1_kd_mono":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("RIPK1", "knockdown", is_genotype_proxy=False), *self._crs_storm_components())
            )
        if run_key == "crs_hdac6_kd_mono":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("HDAC6", "knockdown", is_genotype_proxy=False), *self._crs_storm_components())
            )
        if run_key == "crs_acod1_act_mono":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("ACOD1", "activation", is_genotype_proxy=False), *self._crs_storm_components())
            )

        # Compartment B: Zero-Shot Human Treg Autoimmune Storm Discovery Runs
        if run_key == "treg_il6_il23_storm":
            return CombinatorialPerturbation(components=self._th17_storm_components())
        if run_key == "treg_il2_pos_ctrl":
            return resolve_cytokine_perturbation("IL-2", self.cytokine_map)
        if run_key == "treg_dexamethasone_storm":
            return CombinatorialPerturbation(components=(dex_pert, *self._th17_storm_components()))
        if run_key == "treg_tyk2_kd_storm":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("TYK2", "knockdown", is_genotype_proxy=False), *self._th17_storm_components())
            )
        if run_key == "treg_stat3_kd_storm":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("STAT3", "knockdown", is_genotype_proxy=False), *self._th17_storm_components())
            )
        if run_key == "treg_ptpn2_kd_storm":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("PTPN2", "knockdown", is_genotype_proxy=False), *self._th17_storm_components())
            )
        if run_key == "treg_prdm1_act_storm":
            return CombinatorialPerturbation(
                components=(GeneticPerturbation("PRDM1", "activation", is_genotype_proxy=False), *self._th17_storm_components())
            )

        # Legacy benchmark & preregistered verification runs
        if run_key == "adjuvant_provocation_reference":
            return resolve_cytokine_perturbation("IFN-beta", self.cytokine_map)
        if run_key == "m4c_pycard_knockdown_dissociation":
            return CombinatorialPerturbation(
                components=(
                    GeneticPerturbation("PYCARD", "knockdown", is_genotype_proxy=False),
                    resolve_cytokine_perturbation("IFN-beta", self.cytokine_map),
                )
            )
        if run_key == "dexamethasone_orthogonal_control":
            return SmallMoleculePerturbation(
                drug_name="Dexamethasone",
                canonical_smiles="C[C@@H]1C[C@H]2[C@@H]3CCC4=CC(=O)C=C[C@]4(C)[C@@]3(F)[C@@H](O)C[C@]2(C)[C@@]1(O)C(=O)CO",
                concentration_um=1.0,
            )
        if run_key == "tier_a_nlrp3_gof_overreactor":
            return CombinatorialPerturbation(
                components=(
                    GeneticPerturbation(
                        "NLRP3",
                        "activation",
                        is_genotype_proxy=True,
                        genotype_proxy_label="genotype_proxy_nlrp3_q705k_gof",
                    ),
                    resolve_cytokine_perturbation("IL-1-beta", self.cytokine_map),
                )
            )
        if run_key == "tier_b_sting1_hypomorph_contested":
            return CombinatorialPerturbation(
                components=(
                    GeneticPerturbation(
                        "STING1",
                        "knockdown",
                        is_genotype_proxy=True,
                        genotype_proxy_label="genotype_proxy_sting1_hypomorph_contested",
                    ),
                    resolve_cytokine_perturbation("IFN-beta", self.cytokine_map),
                )
            )
        if run_key == "il1b_direct_provocation_parse":
            return resolve_cytokine_perturbation("IL-1-beta", self.cytokine_map)
        if run_key == "pycard_knockdown_plus_il1b_parse":
            return CombinatorialPerturbation(
                components=(
                    GeneticPerturbation("PYCARD", "knockdown", is_genotype_proxy=False),
                    resolve_cytokine_perturbation("IL-1-beta", self.cytokine_map),
                )
            )
        if run_key == "m2_panobinostat_tahoe":
            return SmallMoleculePerturbation(
                drug_name="Panobinostat",
                canonical_smiles="Cc1[nH]c2ccccc2c1CCNCc1ccc(/C=C/C(=O)NO)cc1",
                concentration_um=0.5,
            )
        if run_key.startswith("oligo_ladder_rung_"):
            parts = run_key.split("_")
            r_idx = int(parts[3])
            rung_meta = next(r for r in self.prereg.oligo_rungs if int(r["rung"]) == r_idx)
            return SmallMoleculePerturbation(
                drug_name=str(rung_meta["drug_name"]),
                canonical_smiles=str(rung_meta["smiles_closed_pyranose"]),
                concentration_um=5.0,
                rung_index=r_idx,
                mw_da=float(rung_meta["mw_da"]),
            )
        raise KeyError(f"Unsupported GPU run key: {run_key}")

    def _resolve_co_provocation(self, co_key: str) -> tuple[str, tuple[CytokinePerturbation, ...]]:
        clean = co_key.strip()
        if not clean or clean.lower() == "none":
            return ("", ())
        if clean == "crs_storm":
            return ("CRS Storm", self._crs_storm_components())
        if clean == "th17_storm":
            return ("IL-6/IL-23 Storm", self._th17_storm_components())
        c_pert = resolve_cytokine_perturbation(clean, self.cytokine_map)
        return (clean, (c_pert,))

    def resolve_live_request(
        self, query_params: Mapping[str, str]
    ) -> tuple[str, str, str, str, AnyPerturbation]:
        """Resolve (run_key, decoder_key, short_title, short_subtitle, perturbation) for live L4 streaming."""
        mode = query_params.get("mode", "preset").strip()
        if mode == "custom":
            kind = query_params.get("custom_kind", "cytokine").strip()
            comp = query_params.get("compartment", "monocytes").strip()
            comp_tag = "treg_" if comp == "cd4_treg" else ""
            dec_key = query_params.get("decoder_key", "parse").strip()
            if dec_key not in self.decoders:
                dec_key = "parse"
            if kind == "cytokine":
                cname = query_params.get("cytokine", "IFN-beta").strip() or "IFN-beta"
                try:
                    pert: AnyPerturbation = resolve_cytokine_perturbation(cname, self.cytokine_map)
                except Exception:
                    sym = cname.upper()
                    if sym not in self.gene_vocab:
                        raise ValueError(f"Unknown cytokine or HGNC symbol: {cname}")
                    pert = CytokinePerturbation(display_label=sym, hgnc_symbols=(sym,))
                slug = "".join(ch if ch.isalnum() else "_" for ch in cname.lower()).strip("_")
                rk_out = f"live_{comp_tag}cyt_{slug}"
                self._ephemeral_compartments[rk_out] = comp
                return (
                    rk_out,
                    dec_key,
                    f"Live · {cname}",
                    "Live L4 cytokine stream",
                    pert,
                )
            if kind == "genetic":
                gsym = (query_params.get("gene", "STAT1").strip() or "STAT1").upper()
                if gsym not in self.gene_vocab:
                    raise ValueError(f"Gene {gsym} not found in CellGemma KG vocabulary")
                direction = query_params.get("direction", "knockdown").strip()
                if direction not in ("knockdown", "activation"):
                    direction = "knockdown"
                co_cyt = query_params.get("co_cytokine", "IFN-beta").strip()
                g_pert = GeneticPerturbation(gsym, direction, is_genotype_proxy=False)
                co_lbl, co_comps = self._resolve_co_provocation(co_cyt)
                if co_comps:
                    pert = CombinatorialPerturbation(components=(g_pert, *co_comps))
                    t_str = f"Live · {gsym} {direction} + {co_lbl}"
                else:
                    pert = g_pert
                    t_str = f"Live · {gsym} {direction}"
                rk_out = f"live_{comp_tag}gen_{gsym.lower()}_{direction[:3]}"
                self._ephemeral_compartments[rk_out] = comp
                return (
                    rk_out,
                    dec_key,
                    t_str,
                    "Live L4 genetic stream",
                    pert,
                )
            if kind == "drug":
                dname = query_params.get("drug_name", "Custom Molecule").strip() or "Custom Molecule"
                smiles = query_params.get("smiles", "").strip()
                if not smiles:
                    raise ValueError("Canonical SMILES required for small-molecule live stream")
                conc = float(query_params.get("concentration_um", "1.0") or "1.0")
                co_cyt = query_params.get("co_cytokine", "none").strip()
                sm_pert = SmallMoleculePerturbation(
                    drug_name=dname,
                    canonical_smiles=smiles,
                    concentration_um=conc,
                )
                co_lbl, co_comps = self._resolve_co_provocation(co_cyt)
                if co_comps:
                    pert = CombinatorialPerturbation(components=(sm_pert, *co_comps))
                    t_str = f"Live · {dname} ({conc} uM) + {co_lbl}"
                else:
                    pert = sm_pert
                    t_str = f"Live · {dname} ({conc} uM)"
                slug = "".join(ch if ch.isalnum() else "_" for ch in dname.lower()).strip("_")[:24]
                rk_out = f"live_{comp_tag}drug_{slug}"
                self._ephemeral_compartments[rk_out] = comp
                return (
                    rk_out,
                    dec_key,
                    t_str,
                    "Live L4 SMILES stream",
                    pert,
                )
            raise ValueError(f"Unsupported custom_kind: {kind}")

        rk = query_params.get("run_key", "crs_pde4b_kd_mono").strip()
        gpu_bundle = self._load_gpu_bundle()
        runs_dict: dict[str, dict[str, object]] = gpu_bundle.get("runs", {})  # type: ignore[assignment]
        dec_key = "parse"
        if rk in runs_dict:
            dec_key = str(runs_dict[rk].get("decoder_key", "parse"))
        elif rk.startswith("oligo_ladder_rung_") or rk == "m2_panobinostat_tahoe":
            dec_key = "tahoe"
        pert = self._perturbation_for_run(rk)
        base_t, base_s = self._label_for_run(rk, dec_key, rk)
        rk_out = f"live_{rk}"
        self._ephemeral_compartments[rk_out] = self.compartment_for_run(rk)
        return (rk_out, dec_key, f"Live · {base_t}", f"Live L4 stream ({base_s})", pert)

    def _label_for_run(self, run_key: str, dec_key: str, fallback: str) -> tuple[str, str]:
        if run_key in self._ephemeral_perts:
            t_val, s_val, _ = self._ephemeral_perts[run_key]
            return (t_val, s_val)
        return _SHORT_RUN_LABELS.get(run_key, (fallback, dec_key))

    def _parse_clean_residual(self, raw_text: str, gene_set: set[str]):
        try:
            return parse_residual_sequence(
                raw_text,
                gene_set,
                allow_empty=True,
                is_synthetic_fixture=False,
            )
        except MalformedResidualTokenError:
            clean = " ".join(
                tok for tok in raw_text.split() if len(tok) > 1 and tok[0] in ("+", "-")
            )
            return parse_residual_sequence(
                clean,
                gene_set,
                allow_empty=True,
                is_synthetic_fixture=False,
            )

    def gpu_live_status(self) -> dict[str, object]:
        if self.live_streamer is None:
            return {
                "available": False,
                "phase": "saved_only",
                "message": "Local saved L4 runs mode (use Cloud Run L4 URL for live token streaming)",
            }
        return self.live_streamer.gpu_status()

    def matched_control_specs(
        self, decoder_key: str, *, run_key: str = ""
    ) -> tuple[tuple[str, str, AnyPerturbation], tuple[str, str, AnyPerturbation]]:
        """Return ((neg_key, neg_title, neg_pert), (pos_key, pos_title, pos_pert)) on the same baseline cell."""
        clean_rk = run_key.replace("live_", "")
        comp = self.compartment_for_run(run_key) if run_key else ("tahoe" if decoder_key == "tahoe" else "monocytes")

        if decoder_key == "tahoe" or comp == "tahoe":
            return (
                (
                    "oligo_ladder_rung_6_5uM",
                    "High-MW Oligomer 1,237 Da",
                    self._perturbation_for_run("oligo_ladder_rung_6_5uM"),
                ),
                (
                    "m2_panobinostat_tahoe",
                    "Panobinostat 0.5 uM",
                    self._perturbation_for_run("m2_panobinostat_tahoe"),
                ),
            )
        if comp == "cd4_treg":
            return (
                (
                    "treg_dexamethasone_storm",
                    "Dexamethasone 1 uM + Storm",
                    self._perturbation_for_run("treg_dexamethasone_storm"),
                ),
                (
                    "treg_il2_pos_ctrl",
                    "IL-2 Treg Maintenance",
                    self._perturbation_for_run("treg_il2_pos_ctrl"),
                ),
            )
        if clean_rk.startswith("crs_") or (run_key.startswith("live_") and comp == "monocytes"):
            gpu_bundle = self._load_gpu_bundle()
            runs_dict: dict[str, Any] = gpu_bundle.get("runs", {})  # type: ignore[assignment]
            if "crs_dexamethasone_mono" in runs_dict and "crs_storm_untreated_mono" in runs_dict:
                return (
                    (
                        "crs_dexamethasone_mono",
                        "Dexamethasone 1 uM + CRS Storm",
                        self._perturbation_for_run("crs_dexamethasone_mono"),
                    ),
                    (
                        "crs_storm_untreated_mono",
                        "Untreated CRS Storm",
                        self._perturbation_for_run("crs_storm_untreated_mono"),
                    ),
                )
        return (
            (
                "dexamethasone_orthogonal_control",
                "Dexamethasone 1 uM",
                self._perturbation_for_run("dexamethasone_orthogonal_control"),
            ),
            (
                "adjuvant_provocation_reference",
                "IFN-beta",
                self._perturbation_for_run("adjuvant_provocation_reference"),
            ),
        )

    def _summarize_control_arm(
        self,
        *,
        role: str,
        arm_key: str,
        arm_title: str,
        run_entry: Mapping[str, object],
        dec: PureExpressionDecoder,
        genes: tuple[str, ...],
        ctrl_expr: tuple[float, ...],
        unprov_expr: Sequence[float],
        peak_ifn: float,
        peak_hum: float,
        peak_apc: float,
        compartment: str = "monocytes",
    ) -> dict[str, object]:
        raw_txt = str(run_entry.get("raw_residual_text", ""))
        res_p = self._parse_clean_residual(raw_txt, set(genes))
        dec_out = dec.reconstruct(res_p, genes, ctrl_expr, max_trace_samples=0)
        sep_out = evaluate_separation(
            dec_out,
            self.prereg,
            peak_in_dist_ifn=peak_ifn,
            peak_in_dist_humoral=peak_hum,
            peak_in_dist_apc=peak_apc,
        )
        lfc_m = dict(zip(dec_out.genes, dec_out.predicted_lfc))
        rms_v = math.sqrt(
            sum((p - b) ** 2 for p, b in zip(dec_out.predicted_expr, unprov_expr)) / len(genes)
        )
        return {
            "role": role,
            "run_key": arm_key,
            "title": arm_title,
            "up_count": len(res_p.up_genes),
            "down_count": len(res_p.down_genes),
            "generated_token_count": int(run_entry.get("generated_token_count", 0)),  # type: ignore[arg-type]
            "latency_seconds": float(run_entry.get("latency_seconds", 0.0)),  # type: ignore[arg-type]
            "is_live_streamed": bool(run_entry.get("is_live_streamed", False)),
            "rms_residual_shift": round(rms_v, 4),
            "bio_programs": summarize_bio_programs_from_lfc_map(lfc_m, compartment=compartment),
            "storm_uncoupling": summarize_storm_uncoupling_from_lfc_map(lfc_m, compartment=compartment),
            "separation": asdict(sep_out),
        }

    def _build_discovery_leaderboard(
        self,
        runs_dict: Mapping[str, Mapping[str, object]],
        novelty_records: Mapping[str, Any],
    ) -> dict[str, list[dict[str, object]]]:
        """Rank all completed CRS Monocyte and Zero-Shot Treg runs by empirical selective uncoupling."""
        dec = self.decoders["parse"]
        out_board: dict[str, list[dict[str, object]]] = {"monocytes": [], "cd4_treg": []}
        for comp, prefix in (("monocytes", "crs_"), ("cd4_treg", "treg_")):
            matching_keys = [rk for rk in runs_dict if rk.startswith(prefix)]
            if not matching_keys:
                continue
            _, genes, ctrl_expr, _ = self.load_cell_profile("parse", run_key=matching_keys[0])
            gset = set(genes)
            rows: list[dict[str, object]] = []
            for rk in matching_keys:
                rdata = runs_dict[rk]
                res_p = self._parse_clean_residual(str(rdata.get("raw_residual_text", "")), gset)
                dec_out = dec.reconstruct(res_p, genes, ctrl_expr, max_trace_samples=0)
                lfc_m = dict(zip(dec_out.genes, dec_out.predicted_lfc))
                unc_m = summarize_storm_uncoupling_from_lfc_map(lfc_m, compartment=comp)
                short_t, short_s = self._label_for_run(rk, "parse", str(rdata.get("label", rk)))
                nov_rec = novelty_records.get(rk, {})
                d2 = nov_rec.get("decision2", {})
                is_ctrl = rk in (
                    "crs_storm_untreated_mono",
                    "crs_dexamethasone_mono",
                    "crs_ruxolitinib_mono",
                    "treg_il6_il23_storm",
                    "treg_il2_pos_ctrl",
                    "treg_dexamethasone_storm",
                )
                rows.append(
                    {
                        "run_key": rk,
                        "compartment": comp,
                        "title": short_t,
                        "subtitle": short_s,
                        "is_control": is_ctrl,
                        "up_count": len(res_p.up_genes),
                        "down_count": len(res_p.down_genes),
                        "protective_lfc": unc_m["protective_lfc"],
                        "storm_lfc": unc_m["storm_lfc"],
                        "uncoupling_index": unc_m["uncoupling_index"],
                        "europepmc_hit_count": nov_rec.get("europepmc_hit_count", 0),
                        "novelty_tier": d2.get("novelty_choice", ""),
                        "novelty_confidence": d2.get("novelty_confidence", 0.0),
                        "evidence_maturity": d2.get("evidence_maturity_expected_0_to_4", 0.0),
                    }
                )
            rows.sort(key=lambda item: float(item["uncoupling_index"]), reverse=True)  # type: ignore[arg-type]
            out_board[comp] = rows
        return out_board

    def system_status(self) -> dict[str, object]:
        usage = shutil.disk_usage(self.repo_root)
        free_gib = round(usage.free / (1024 ** 3), 2)
        gpu_bundle = self._load_gpu_bundle()
        runs_dict: dict[str, dict[str, object]] = gpu_bundle.get("runs", {})  # type: ignore[assignment]
        novelty_bundle = self._load_novelty_bundle()
        novelty_records: dict[str, Any] = novelty_bundle.get("records", {})

        available_runs: list[dict[str, object]] = []
        for rk, rdata in runs_dict.items():
            if rk.startswith("live_neg__") or rk.startswith("live_pos__"):
                continue
            dec_k = str(rdata.get("decoder_key", "parse"))
            if dec_k not in self.decoders:
                continue
            comp = self.compartment_for_run(rk)
            short_t, short_s = self._label_for_run(rk, dec_k, str(rdata.get("label", rk)))
            available_runs.append(
                {
                    "run_key": rk,
                    "compartment": comp,
                    "title": short_t,
                    "subtitle": short_s,
                    "decoder_key": dec_k,
                    "generated_token_count": rdata.get("generated_token_count", 0),
                    "latency_seconds": rdata.get("latency_seconds", 0.0),
                    "is_live_streamed": bool(rdata.get("is_live_streamed", False)),
                }
            )

        treg_meta = gpu_bundle.get("parse_cd4_treg_control_cell_meta", {})
        if not treg_meta and self.treg_controls_path.is_file():
            raw_t = json.loads(self.treg_controls_path.read_text(encoding="utf-8"))
            treg_meta = {k: v for k, v in raw_t.items() if k not in ("genes", "expression")}

        return {
            "repo": PINNED_CELLGEMMA_REPO,
            "pinned_sha": PINNED_CELLGEMMA_SHA,
            "prereg_sha256": self.prereg.sha256_digest,
            "decoder_registry": list(list_decoder_keys()),
            "gpu_hardware": gpu_bundle.get("gpu_hardware", {}),
            "live_gpu": self.gpu_live_status(),
            "parse_control_cell_meta": gpu_bundle.get("parse_control_cell_meta", {}),
            "parse_cd4_treg_control_cell_meta": treg_meta,
            "available_runs": available_runs,
            "discovery_leaderboard": self._build_discovery_leaderboard(runs_dict, novelty_records),
            "novelty_meta": {
                "api_version": novelty_bundle.get("api_version", "v1beta"),
                "total_hypotheses_scored": novelty_bundle.get("total_hypotheses_scored", 0),
                "total_output_tokens": novelty_bundle.get("total_output_tokens", 0),
                "mean_latency_ms": novelty_bundle.get("mean_latency_ms", 0.0),
            },
            "oligo_rungs": list(self.prereg.oligo_rungs),
            "disk": {"free_gib": free_gib},
            "disclaimer_banner": MANDATORY_DISCLAIMER_BANNER,
        }

    def run_trace(self, payload: dict[str, object]) -> dict[str, object]:
        gpu_bundle = self._load_gpu_bundle()
        runs_dict: dict[str, dict[str, object]] = gpu_bundle.get("runs", {})  # type: ignore[assignment]
        requested = str(payload.get("preset") or payload.get("run_key") or "")
        if requested not in runs_dict:
            requested = next(
                (rk for rk in runs_dict if rk.startswith("crs_pde4b")),
                next(
                    (rk for rk in runs_dict if str(runs_dict[rk].get("decoder_key")) in self.decoders),
                    "",
                ),
            )
        if not requested:
            raise ValueError("No completed GPU runs available in real_gpu_results.json")

        run_entry = runs_dict[requested]
        decoder_key = str(run_entry["decoder_key"])
        comp = self.compartment_for_run(requested)
        dec = self.decoders[decoder_key]

        cell_id, genes, ctrl_expr, is_measured_cell = self.load_cell_profile(decoder_key, run_key=requested)
        pert = self._perturbation_for_run(requested)
        bundle = build_prompt_bundle(
            decoder_key=decoder_key,
            cell_identifier=cell_id,
            perturbation=pert,
            genes=genes,
            control_expr=ctrl_expr,
            mean_deltas_upper=dec.mean_deltas_upper,
            kg_index=self.kg_index,
            gene_vocab=self.gene_vocab,
        )

        raw_stream = str(run_entry["raw_residual_text"])
        res_pred = self._parse_clean_residual(raw_stream, set(genes))
        decoded = dec.reconstruct(res_pred, genes, ctrl_expr, max_trace_samples=28)

        ref_key = (
            "treg_il2_pos_ctrl"
            if comp == "cd4_treg" and "treg_il2_pos_ctrl" in runs_dict
            else (
                "adjuvant_provocation_reference"
                if decoder_key == "parse" and "adjuvant_provocation_reference" in runs_dict
                else requested
            )
        )
        ref_res = self._parse_clean_residual(str(runs_dict[ref_key]["raw_residual_text"]), set(genes))
        ref_dec = dec.reconstruct(ref_res, genes, ctrl_expr, max_trace_samples=0)
        ref_eval = evaluate_separation(ref_dec, self.prereg)

        sep_eval = evaluate_separation(
            decoded,
            self.prereg,
            peak_in_dist_ifn=max(0.20, ref_eval.ifn_score),
            peak_in_dist_humoral=max(0.20, ref_eval.humoral_score),
            peak_in_dist_apc=max(0.20, ref_eval.apc_score),
        )

        unprov_dec = dec.reconstruct(
            parse_residual_sequence("", set(genes), allow_empty=True, is_synthetic_fixture=False),
            genes,
            ctrl_expr,
            max_trace_samples=0,
        )
        div_d = compute_response_divergence(
            genotype_provoked_expr=decoded.predicted_expr,
            genotype_unprovoked_expr=unprov_dec.predicted_expr,
            reference_provoked_expr=ref_dec.predicted_expr,
            reference_unprovoked_expr=unprov_dec.predicted_expr,
        )
        spec_check = compute_specificity_adjusted_divergence(div_d, 0.014, noise_floor_95th=0.018)

        lfc_map = dict(zip(decoded.genes, decoded.predicted_lfc))
        bio_programs = summarize_bio_programs_from_lfc_map(lfc_map, compartment=comp)
        storm_unc = summarize_storm_uncoupling_from_lfc_map(lfc_map, compartment=comp)
        ranked_lfc = sorted(lfc_map.items(), key=lambda kv: kv[1], reverse=True)
        rms_shift = math.sqrt(
            sum((p - b) ** 2 for p, b in zip(decoded.predicted_expr, unprov_dec.predicted_expr))
            / len(genes)
        )
        global_extremes = {
            "rms_residual_shift": round(rms_shift, 4),
            "top_up": [{"gene": g, "lfc": round(v, 3)} for g, v in ranked_lfc[:6]],
            "top_down": [{"gene": g, "lfc": round(v, 3)} for g, v in reversed(ranked_lfc[-6:])],
        }

        (neg_base_k, neg_title, _), (pos_base_k, pos_title, _) = self.matched_control_specs(
            decoder_key, run_key=requested
        )
        live_neg_k = f"live_neg__{requested}"
        live_pos_k = f"live_pos__{requested}"
        neg_use_k = live_neg_k if live_neg_k in runs_dict else neg_base_k
        pos_use_k = live_pos_k if live_pos_k in runs_dict else pos_base_k

        peak_ifn_floor = max(0.20, ref_eval.ifn_score)
        peak_hum_floor = max(0.20, ref_eval.humoral_score)
        peak_apc_floor = max(0.20, ref_eval.apc_score)

        neg_ctrl_summary = self._summarize_control_arm(
            role="negative_control",
            arm_key=neg_use_k,
            arm_title=neg_title,
            run_entry=runs_dict.get(neg_use_k, {"raw_residual_text": ""}),
            dec=dec,
            genes=genes,
            ctrl_expr=ctrl_expr,
            unprov_expr=unprov_dec.predicted_expr,
            peak_ifn=peak_ifn_floor,
            peak_hum=peak_hum_floor,
            peak_apc=peak_apc_floor,
            compartment=comp,
        )
        pos_ctrl_summary = self._summarize_control_arm(
            role="positive_control",
            arm_key=pos_use_k,
            arm_title=pos_title,
            run_entry=runs_dict.get(pos_use_k, {"raw_residual_text": ""}),
            dec=dec,
            genes=genes,
            ctrl_expr=ctrl_expr,
            unprov_expr=unprov_dec.predicted_expr,
            peak_ifn=peak_ifn_floor,
            peak_hum=peak_hum_floor,
            peak_apc=peak_apc_floor,
            compartment=comp,
        )

        # Also evaluate untreated storm reference in Treg mode so delta vs untreated storm is exact
        untreated_storm_key = "treg_il6_il23_storm" if comp == "cd4_treg" else "crs_storm_untreated_mono"
        untreated_storm_unc = None
        if untreated_storm_key in runs_dict:
            u_res = self._parse_clean_residual(str(runs_dict[untreated_storm_key].get("raw_residual_text", "")), set(genes))
            u_dec = dec.reconstruct(u_res, genes, ctrl_expr, max_trace_samples=0)
            untreated_storm_unc = summarize_storm_uncoupling_from_lfc_map(
                dict(zip(u_dec.genes, u_dec.predicted_lfc)),
                compartment=comp,
            )

        short_t, short_s = self._label_for_run(requested, decoder_key, str(run_entry.get("label", requested)))

        active_cell_meta = (
            gpu_bundle.get("parse_cd4_treg_control_cell_meta", {})
            if comp == "cd4_treg"
            else gpu_bundle.get("parse_control_cell_meta", {})
        )
        if comp == "cd4_treg" and not active_cell_meta and self.treg_controls_path.is_file():
            raw_t = json.loads(self.treg_controls_path.read_text(encoding="utf-8"))
            active_cell_meta = {k: v for k, v in raw_t.items() if k not in ("genes", "expression")}

        visible_syms: set[str] = {t.gene_symbol for t in decoded.trace_samples}
        for item in global_extremes["top_up"] + global_extremes["top_down"]:  # type: ignore[operator]
            visible_syms.add(str(item["gene"]))  # type: ignore[index]
        for bp in bio_programs:
            visible_syms.update(str(k) for k in bp["genes"].keys())  # type: ignore[attr-defined]
        visible_syms.update(str(k) for k in storm_unc["protective_genes"].keys())  # type: ignore[attr-defined]
        visible_syms.update(str(k) for k in storm_unc["storm_genes"].keys())  # type: ignore[attr-defined]
        visible_syms.update(bundle.mean_global_sentence.ranked_genes[:15])
        for row_meta in active_cell_meta.get("top15_genes", []):  # type: ignore[union-attr]
            visible_syms.add(str(row_meta.get("gene", "")))

        kg_partners: dict[str, str] = {}
        for g_sym in visible_syms:
            if g_sym and g_sym in self.kg_index:
                lines = self.kg_index.get_sentence(g_sym).splitlines()[1:5]
                peers: list[str] = []
                for ln in lines:
                    toks = ln.split()
                    if len(toks) == 3 and toks[0] == g_sym:
                        peers.append(toks[2])
                if peers:
                    kg_partners[g_sym] = ", ".join(peers[:3])

        novelty_records = self._load_novelty_bundle().get("records", {})
        clean_nov_key = requested.replace("live_", "")
        novelty_entry = novelty_records.get(clean_nov_key)

        return {
            "run_key": requested,
            "compartment": comp,
            "title": short_t,
            "subtitle": short_s,
            "label": str(run_entry.get("label", requested)),
            "is_measured_control_cell": is_measured_cell,
            "cell_identifier": cell_id,
            "decoder_key": decoder_key,
            "decoder_gene_count": len(genes),
            "gene_kg_partners": kg_partners,
            "control_trio": {
                "negative_control": neg_ctrl_summary,
                "positive_control": pos_ctrl_summary,
            },
            "storm_discovery": {
                **storm_unc,
                "untreated_storm_reference": untreated_storm_unc,
            },
            "novelty_triage": novelty_entry,
            "gpu_run_telemetry": {
                "device_name": gpu_bundle.get("gpu_hardware", {}).get("device_name", "NVIDIA L4"),  # type: ignore[union-attr]
                "peak_vram_mib": run_entry.get("peak_vram_mib"),
                "weights_vram_mib": gpu_bundle.get("gpu_hardware", {}).get("weights_vram_mib"),  # type: ignore[union-attr]
                "prompt_token_count": run_entry.get("prompt_token_count"),
                "generated_token_count": run_entry.get("generated_token_count"),
                "latency_seconds": run_entry.get("latency_seconds"),
            },
            "parse_control_cell_meta": active_cell_meta,
            "prompt": {
                "sha256_digest": bundle.sha256_digest,
                "perturbation_kind": bundle.perturbation_kind,
                "perturbation_block": bundle.perturbation_block,
                "source_top15": list(bundle.source_sentence.ranked_genes[:15]),
                "mean_global_top15": list(bundle.mean_global_sentence.ranked_genes[:15]),
                "total_positive_genes": bundle.source_sentence.total_positive_genes,
                "wire_preview_head": bundle.wrapped_wire_prompt[:900],
                "wire_preview_tail": bundle.wrapped_wire_prompt[-360:],
            },
            "residual": {
                "raw_preview": raw_stream[:600],
                "up_count": len(res_pred.up_genes),
                "down_count": len(res_pred.down_genes),
                "up_top20": list(res_pred.up_genes[:20]),
                "down_top20": list(res_pred.down_genes[:20]),
                "is_synthetic_fixture": res_pred.is_synthetic_fixture,
            },
            "decoder_traces": [asdict(t) for t in decoded.trace_samples],
            "bio_programs": bio_programs,
            "global_extremes": global_extremes,
            "separation": asdict(sep_eval),
            "divergence": spec_check,
        }

    def run_ladder_sweep(self, decoder_key: str = "tahoe") -> dict[str, object]:
        gpu_bundle = self._load_gpu_bundle()
        runs_dict: dict[str, dict[str, object]] = gpu_bundle.get("runs", {})  # type: ignore[assignment]
        dec = self.decoders["tahoe"]
        _, genes, ctrl_expr, _ = self.load_cell_profile("tahoe")
        gset = set(genes)
        unprov = dec.reconstruct(
            parse_residual_sequence("", gset, allow_empty=True, is_synthetic_fixture=False),
            genes,
            ctrl_expr,
            max_trace_samples=0,
        )
        series: list[dict[str, object]] = []
        for rung in self.prereg.oligo_rungs:
            r_idx = int(rung["rung"])
            rk = f"oligo_ladder_rung_{r_idx}_5uM"
            if rk not in runs_dict:
                continue
            res = self._parse_clean_residual(str(runs_dict[rk]["raw_residual_text"]), gset)
            decoded = dec.reconstruct(res, genes, ctrl_expr, max_trace_samples=0)
            rms = math.sqrt(
                sum((p - b) ** 2 for p, b in zip(decoded.predicted_expr, unprov.predicted_expr))
                / len(genes)
            )
            series.append(
                {
                    "rung": r_idx,
                    "drug_name": rung["drug_name"],
                    "mw_da": float(rung["mw_da"]),
                    "residual_token_count": len(res.up_genes) + len(res.down_genes),
                    "rms_residual_shift": round(rms, 6),
                }
            )
        return {"decoder_key": "tahoe", "rungs": series}


_UI_HTML = r"""<!DOCTYPE html>
<html lang="en">
<head>
<meta charset="utf-8"/>
<meta name="viewport" content="width=device-width, initial-scale=1"/>
<title>Cork — Steroid-Sparing Cytokine-Storm Discovery Lab</title>
<style>
  :root {
    --bg: #070709;
    --paper: #0f0f13;
    --card: #15151b;
    --card-hi: #1c1c24;
    --rule: #2f2d38;
    --rule-hi: #4b4759;
    --ink: #f7f3ec;
    --ink-soft: #e5dfd4;
    --muted: #bcb4a7;
    --crimson: #c81e3a;
    --crimson-hi: #ea3354;
    --crimson-wash: rgba(234, 51, 84, 0.16);
    --steel: #8ca7d6;
    --steel-hi: #c4d6f5;
    --steel-wash: rgba(140, 167, 214, 0.16);
    --gold: #e6be70;
    --serif: "Iowan Old Style", "Palatino Linotype", "Book Antiqua", Georgia, serif;
    --sans: "Inter", -apple-system, BlinkMacSystemFont, "Segoe UI", sans-serif;
    --mono: "JetBrains Mono", "SF Mono", "Menlo", monospace;
    --ease-paper: cubic-bezier(0.22, 1, 0.36, 1);
  }
  * { box-sizing: border-box; }
  body {
    margin: 0;
    background: var(--bg);
    color: var(--ink);
    font-family: var(--sans);
    font-size: 15px;
    line-height: 1.6;
    -webkit-font-smoothing: antialiased;
  }
  .wrap {
    max-width: 1180px;
    margin: 0 auto;
    padding: 28px 26px 52px;
  }

  /* MASTHEAD */
  .masthead {
    display: flex;
    flex-wrap: wrap;
    justify-content: space-between;
    align-items: flex-end;
    gap: 16px;
    padding-bottom: 18px;
    margin-bottom: 22px;
    border-bottom: 1px solid var(--rule);
  }
  .brand {
    font-family: var(--serif);
    font-size: 34px;
    font-weight: 600;
    letter-spacing: 0.01em;
    line-height: 1.05;
    color: var(--ink);
  }
  .brand-dot { color: var(--crimson-hi); }
  .brand-sub {
    font-size: 15px;
    color: var(--ink-soft);
    margin-top: 6px;
    max-width: 780px;
  }
  .hw-pills {
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    font-family: var(--mono);
    font-size: 12.5px;
  }
  .hpill {
    padding: 6px 12px;
    border-radius: 4px;
    border: 1px solid var(--rule);
    background: var(--card);
    color: var(--ink-soft);
  }
  .hpill.gpu { border-color: rgba(234, 51, 84, 0.55); color: var(--ink); }
  .hpill.warm { border-color: rgba(230, 190, 112, 0.55); color: var(--gold); }

  .sheet {
    background: var(--paper);
    border: 1px solid var(--rule);
    border-radius: 8px;
    padding: 26px 28px;
  }

  .sec-hdr {
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 10px;
    padding-bottom: 10px;
    margin: 32px 0 16px;
    border-bottom: 1px solid var(--rule);
  }
  .sec-hdr.first { margin-top: 0; }
  .sec-lbl {
    font-family: var(--serif);
    font-size: 20px;
    font-weight: 600;
    color: var(--ink);
    letter-spacing: 0.01em;
  }
  .sec-num {
    color: var(--crimson-hi);
    font-weight: 700;
    margin-right: 8px;
  }
  .sec-hint { font-size: 13.5px; color: var(--muted); }

  /* STEP 1: TWO PRIMARY HUMAN IMMUNE COMPARTMENT TABS */
  .exp-tabs {
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 12px;
    margin-bottom: 14px;
  }
  @media (max-width: 840px) { .exp-tabs { grid-template-columns: 1fr; } }
  .exp-tab {
    background: var(--card);
    border: 1px solid var(--rule);
    border-radius: 6px;
    padding: 13px 16px;
    text-align: left;
    cursor: pointer;
    color: var(--ink);
    font-family: var(--sans);
    transition: border-color 0.2s var(--ease-paper), background 0.2s var(--ease-paper);
  }
  .exp-tab:hover { border-color: var(--rule-hi); background: var(--card-hi); }
  .exp-tab.active {
    border-color: var(--crimson-hi);
    background: #211117;
    box-shadow: inset 4px 0 0 var(--crimson-hi);
  }
  .et-tag {
    font-family: var(--mono);
    font-size: 11.5px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--muted);
  }
  .exp-tab.active .et-tag { color: #ff94a6; }
  .et-title {
    font-size: 16px;
    font-weight: 700;
    color: var(--ink);
    margin: 3px 0 4px;
  }
  .et-goal {
    font-size: 13.5px;
    line-height: 1.45;
    color: var(--ink-soft);
  }

  /* PERTURBATION SELECTOR */
  .run-strip {
    display: flex;
    flex-wrap: wrap;
    gap: 8px;
    margin-bottom: 14px;
  }
  button.rbtn {
    background: var(--card);
    border: 1px solid var(--rule);
    border-radius: 5px;
    padding: 9px 14px;
    color: var(--ink);
    font-weight: 600;
    font-size: 13.5px;
    line-height: 1.35;
    cursor: pointer;
    font-family: var(--sans);
    text-align: left;
    transition: border-color 0.2s var(--ease-paper), background 0.2s var(--ease-paper);
  }
  button.rbtn:hover { border-color: var(--rule-hi); background: var(--card-hi); }
  button.rbtn.active {
    border-color: var(--crimson-hi);
    background: #231117;
    box-shadow: inset 3px 0 0 var(--crimson-hi);
  }
  button.rbtn small {
    display: block;
    font-weight: 400;
    font-size: 12px;
    color: var(--muted);
    margin-top: 2px;
  }
  .ws-tag {
    display: inline-block;
    font-family: var(--mono);
    font-size: 10.5px;
    font-weight: 700;
    padding: 1px 6px;
    border-radius: 3px;
    margin-left: 6px;
    vertical-align: middle;
    background: rgba(234, 51, 84, 0.2);
    border: 1px solid rgba(234, 51, 84, 0.55);
    color: #ffb8c5;
  }
  .ctrl-tag {
    display: inline-block;
    font-family: var(--mono);
    font-size: 10.5px;
    font-weight: 700;
    padding: 1px 6px;
    border-radius: 3px;
    margin-left: 6px;
    vertical-align: middle;
    background: rgba(140, 167, 214, 0.16);
    border: 1px solid rgba(140, 167, 214, 0.45);
    color: var(--steel-hi);
  }

  /* 3-ARM ASSAY STRIP */
  .trio-strip {
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 12px;
    margin-bottom: 12px;
  }
  @media (max-width: 820px) { .trio-strip { grid-template-columns: 1fr; } }
  .trio-arm {
    background: var(--card);
    border: 1px solid var(--rule);
    border-left: 4px solid var(--rule-hi);
    border-radius: 6px;
    padding: 12px 15px;
    transition: border-color 0.25s var(--ease-paper), background 0.25s var(--ease-paper);
  }
  .trio-arm.neg { border-left-color: var(--steel); }
  .trio-arm.pos { border-left-color: var(--ink); }
  .trio-arm.cand { border-left-color: var(--crimson-hi); background: #1c1216; }
  .trio-arm.active-gpu { border-color: var(--crimson-hi); background: #26131a; }
  .ta-role { font-family: var(--mono); font-size: 11.5px; font-weight: 700; text-transform: uppercase; letter-spacing: 0.05em; color: var(--muted); }
  .trio-arm.cand .ta-role { color: #ff8ca0; }
  .trio-arm.pos .ta-role { color: var(--ink); }
  .trio-arm.neg .ta-role { color: var(--steel-hi); }
  .ta-name { font-weight: 700; font-size: 15.5px; color: var(--ink); margin: 4px 0; white-space: nowrap; overflow: hidden; text-overflow: ellipsis; }
  .ta-meta { font-family: var(--mono); font-size: 12.5px; color: var(--ink-soft); }

  /* LIVE L4 BAR */
  .live-bar {
    display: flex;
    flex-wrap: wrap;
    align-items: center;
    gap: 10px;
    background: #0b0b0e;
    border: 1px solid var(--rule);
    border-radius: 6px;
    padding: 9px 14px;
  }
  .live-btn {
    background: var(--crimson);
    color: var(--ink);
    border: 1px solid var(--crimson-hi);
    border-radius: 4px;
    padding: 8px 15px;
    font-weight: 700;
    font-size: 13px;
    cursor: pointer;
    font-family: var(--sans);
    transition: background 0.2s var(--ease-paper);
  }
  .live-btn:hover:not(:disabled) { background: var(--crimson-hi); }
  .live-btn:disabled { background: #1a1920; border-color: var(--rule); color: var(--muted); cursor: not-allowed; }
  .live-btn.stop { background: #3f111b; border-color: var(--crimson-hi); color: var(--ink); }
  .ctrl-in {
    background: var(--paper);
    color: var(--ink);
    border: 1px solid var(--rule-hi);
    border-radius: 4px;
    padding: 7px 10px;
    font-size: 13px;
    font-family: var(--mono);
  }
  .live-stat { font-family: var(--mono); font-size: 12.5px; color: var(--muted); margin-left: auto; }
  .custom-drawer {
    display: none; flex-wrap: wrap; align-items: center; gap: 10px;
    width: 100%; padding-top: 10px; border-top: 1px solid var(--rule); margin-top: 4px;
  }
  .custom-drawer.open { display: flex; }

  /* STEP 2: TWO-PASS SUMMARY + ALWAYS-VISIBLE NEURAL CIRCUIT */
  .pass-grid {
    display: grid;
    grid-template-columns: 1fr 28px 1fr;
    align-items: stretch;
    margin-bottom: 14px;
  }
  @media (max-width: 840px) {
    .pass-grid { grid-template-columns: 1fr; gap: 10px; }
    .pipe { display: none; }
  }
  .pcard {
    background: var(--card);
    border: 1px solid var(--rule);
    border-radius: 6px;
    padding: 13px 16px;
  }
  .pcard.mlp-hi {
    border-color: rgba(234, 51, 84, 0.55);
    background: #1a1115;
  }
  .pc-top {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 8px;
    margin-bottom: 4px;
  }
  .pc-step {
    font-family: var(--mono);
    font-size: 11.5px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: #ff94a6;
  }
  .pc-stat {
    font-family: var(--mono);
    font-size: 12px;
    color: var(--ink);
    background: #0b0b0e;
    border: 1px solid var(--rule);
    border-radius: 3px;
    padding: 2px 8px;
    white-space: nowrap;
    flex-shrink: 0;
  }
  .pc-title {
    font-size: 15.5px;
    font-weight: 700;
    color: var(--ink);
    margin-bottom: 3px;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
  }
  .pc-desc {
    font-size: 13.5px;
    color: var(--ink-soft);
    line-height: 1.45;
  }

  .pipe { display: flex; align-items: center; justify-content: center; color: var(--muted); font-family: var(--mono); font-size: 18px; }

  .raw-drawer {
    display: none;
    background: #0a0a0d;
    border: 1px solid var(--rule);
    border-radius: 6px;
    padding: 14px 16px;
    margin-bottom: 14px;
  }
  .raw-drawer.open { display: block; }
  .prompt-blocks { display: grid; grid-template-columns: repeat(3, 1fr); gap: 10px; margin-bottom: 10px; }
  @media (max-width: 780px) { .prompt-blocks { grid-template-columns: 1fr; } }
  .pblk { background: var(--card); border: 1px solid var(--rule); border-radius: 5px; padding: 11px 13px; font-size: 13px; color: var(--ink-soft); }
  .pblk b { display: block; color: var(--ink); font-family: var(--mono); font-size: 11.5px; text-transform: uppercase; letter-spacing: 0.04em; margin-bottom: 5px; }
  pre.raw-box {
    background: #050507; border: 1px solid var(--rule); border-radius: 5px; padding: 12px;
    font-family: var(--mono); font-size: 12px; line-height: 1.5; color: var(--ink-soft); max-height: 165px; overflow: auto;
    white-space: pre-wrap; word-break: break-word; margin: 0;
  }

  .stage-box {
    background: #0b0b0e;
    border: 1px solid var(--rule);
    border-radius: 6px;
    padding: 18px 20px;
  }
  .sb-top {
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: nowrap;
    gap: 12px;
    margin-bottom: 8px;
  }
  @media (max-width: 760px) { .sb-top { flex-wrap: wrap; } }
  .sb-title {
    font-family: var(--mono);
    font-size: 13px;
    font-weight: 700;
    color: var(--ink);
    letter-spacing: 0.02em;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
  }
  .wave-row {
    height: 30px;
    display: flex;
    align-items: center;
    margin-bottom: 10px;
  }
  .wave-pill {
    font-family: var(--mono);
    font-size: 12px;
    color: var(--ink-soft);
    background: var(--card);
    border: 1px solid var(--rule);
    padding: 4px 11px;
    border-radius: 4px;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
    max-width: 100%;
  }
  .gene-explain {
    background: var(--card);
    border: 1px solid var(--rule);
    border-left: 4px solid var(--crimson-hi);
    border-radius: 4px;
    padding: 9px 15px;
    font-size: 14px;
    line-height: 1.45;
    color: var(--ink-soft);
    margin-bottom: 12px;
    height: 58px;
    display: flex;
    align-items: center;
    overflow: hidden;
  }
  @media (max-width: 820px) { .gene-explain { height: auto; min-height: 58px; } }
  .gene-explain b { color: var(--ink); }

  .gene-chips {
    display: grid;
    grid-template-columns: repeat(8, minmax(0, 1fr));
    gap: 6px;
    height: 70px;
    align-content: start;
    margin-bottom: 14px;
  }
  @media (max-width: 820px) {
    .gene-chips { grid-template-columns: repeat(4, minmax(0, 1fr)); height: 146px; }
  }
  .gchip {
    font-family: var(--mono);
    font-size: 12.5px;
    font-weight: 600;
    height: 31px;
    padding: 0 8px;
    border-radius: 4px;
    cursor: pointer;
    background: var(--card);
    color: var(--ink);
    border: 1px solid var(--rule);
    display: flex;
    align-items: center;
    justify-content: center;
    white-space: nowrap;
    overflow: hidden;
    text-overflow: ellipsis;
    transition: border-color 0.15s var(--ease-paper), background 0.15s var(--ease-paper);
  }
  .gchip:hover { border-color: var(--rule-hi); background: var(--card-hi); }
  .gchip.up { border-left: 3px solid var(--crimson-hi); }
  .gchip.dn { border-left: 3px solid var(--steel); }
  .gchip.sel { background: var(--ink); color: #070709; border-color: var(--ink); font-weight: 800; }

  .nn-btn {
    background: var(--card);
    color: var(--ink);
    border: 1px solid var(--rule-hi);
    border-radius: 4px;
    padding: 7px 14px;
    font-size: 13px;
    font-weight: 600;
    font-family: var(--sans);
    cursor: pointer;
    transition: border-color 0.18s, background 0.18s;
  }
  .nn-btn:hover { border-color: var(--ink); background: var(--card-hi); }
  .nn-btn.primary {
    background: var(--crimson);
    border-color: var(--crimson-hi);
    color: var(--ink);
    font-weight: 700;
  }
  .nn-btn.primary:hover { background: var(--crimson-hi); }
  .nn-btn.on { border-color: var(--crimson-hi); color: var(--ink); background: #261218; }

  .neuron-node { cursor: pointer; transition: stroke-width 0.15s; }
  .neuron-node:hover { stroke: var(--ink) !important; stroke-width: 2px !important; }
  .hover-strip { font-family: var(--mono); font-size: 12.5px; color: var(--muted); min-height: 22px; margin-top: 8px; }
  .hover-strip b { color: var(--ink); }

  /* STEP 3: VERDICT + CONTROLS + DISCOVERY LEADERBOARD & DECISION 2 AUDIT + RADAR/WATERFALL */
  .verdict-banner {
    background: var(--card);
    border: 1px solid var(--rule-hi);
    border-left: 5px solid var(--ink);
    border-radius: 6px;
    padding: 18px 22px;
    margin-bottom: 16px;
  }
  .verdict-banner.pass { border-left-color: var(--ink); }
  .verdict-banner.warn { border-left-color: var(--gold); }
  .verdict-banner.fail { border-left-color: var(--crimson-hi); }
  .vb-top {
    display: flex;
    justify-content: space-between;
    align-items: center;
    flex-wrap: wrap;
    gap: 12px;
    margin-bottom: 10px;
  }
  .vb-headline {
    font-family: var(--serif);
    font-size: 21px;
    font-weight: 600;
    color: var(--ink);
    line-height: 1.25;
  }
  .vb-body {
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 18px;
    padding-top: 10px;
    border-top: 1px solid var(--rule);
  }
  @media (max-width: 860px) { .vb-body { grid-template-columns: 1fr; gap: 10px; } }
  .vb-col-lbl {
    font-family: var(--mono);
    font-size: 11.5px;
    font-weight: 700;
    text-transform: uppercase;
    letter-spacing: 0.05em;
    color: var(--muted);
    margin-bottom: 4px;
  }
  .vb-text {
    font-size: 14.5px;
    line-height: 1.6;
    color: var(--ink-soft);
  }
  .vb-text b { color: var(--ink); }

  .checks-grid {
    display: grid;
    grid-template-columns: 1fr 1fr;
    gap: 18px;
    margin-bottom: 18px;
  }
  @media (max-width: 860px) { .checks-grid { grid-template-columns: 1fr; } }

  .gcard {
    background: #0b0b0e;
    border: 1px solid var(--rule);
    border-top: 3px solid var(--rule-hi);
    border-radius: 6px;
    padding: 18px 20px;
  }
  .gcard.pass { border-top-color: var(--ink); }
  .gcard.fail { border-top-color: var(--crimson-hi); }
  .gcard.warn { border-top-color: var(--gold); }

  .mtop {
    display: flex;
    justify-content: space-between;
    align-items: center;
    gap: 10px;
    font-weight: 700;
    font-size: 16px;
    margin-bottom: 6px;
    color: var(--ink);
  }
  .g-rule {
    font-size: 14px;
    line-height: 1.5;
    color: var(--muted);
    margin-bottom: 14px;
  }
  .tri-tracks { margin: 12px 0 16px; display: flex; flex-direction: column; gap: 9px; }
  .tri-row {
    display: grid;
    grid-template-columns: 112px 1fr 64px;
    align-items: center;
    gap: 10px;
    font-family: var(--mono);
    font-size: 12.5px;
  }
  .tri-lbl { text-align: right; font-weight: 600; color: var(--muted); }
  .tri-lbl.neg { color: var(--steel-hi); }
  .tri-lbl.pos { color: var(--ink); }
  .tri-lbl.cand { color: #ff8ca0; font-weight: 700; }
  .mini-track {
    position: relative;
    height: 14px;
    background: #050507;
    border: 1px solid var(--rule);
    border-radius: 3px;
    overflow: hidden;
  }
  .fill {
    position: absolute; top: 0; height: 100%; left: 0%; width: 0%;
    transition: left 0.45s var(--ease-paper), width 0.45s var(--ease-paper);
  }
  .zero-tick { position: absolute; top: 0; bottom: 0; width: 1.5px; background: #5a5568; z-index: 2; }
  .safety-line { position: absolute; top: 0; bottom: 0; width: 2px; background: var(--gold); z-index: 3; }
  .tri-val { font-weight: 700; text-align: right; font-size: 13px; color: var(--ink); }

  .pbadge {
    font-family: var(--mono);
    font-size: 12px;
    font-weight: 700;
    padding: 4px 10px;
    border-radius: 4px;
    border: 1px solid var(--rule);
    white-space: nowrap;
  }
  .pbadge.good { background: rgba(247,243,236,0.12); border-color: rgba(247,243,236,0.45); color: var(--ink); }
  .pbadge.bad { background: var(--crimson-wash); border-color: rgba(234,51,84,0.6); color: var(--ink); }
  .pbadge.mid { background: rgba(230,190,112,0.15); border-color: rgba(230,190,112,0.55); color: var(--gold); }

  /* DISCOVERY LEADERBOARD & GEMINI DECISION 2 NOVELTY CARD */
  .disc-grid {
    display: grid;
    grid-template-columns: 1.15fr 0.85fr;
    gap: 18px;
    margin-bottom: 18px;
  }
  @media (max-width: 920px) { .disc-grid { grid-template-columns: 1fr; } }
  .lb-list { display: flex; flex-direction: column; gap: 7px; }
  .lb-row {
    display: grid;
    grid-template-columns: 1.25fr 112px 136px;
    align-items: center;
    gap: 10px;
    padding: 8px 11px;
    border-radius: 5px;
    background: var(--card);
    border: 1px solid var(--rule);
    cursor: pointer;
    transition: border-color 0.18s var(--ease-paper), background 0.18s var(--ease-paper);
  }
  @media (max-width: 640px) { .lb-row { grid-template-columns: 1fr; } }
  .lb-row:hover { border-color: var(--rule-hi); background: var(--card-hi); }
  .lb-row.sel {
    border-color: var(--crimson-hi);
    background: #231117;
    box-shadow: inset 3px 0 0 var(--crimson-hi);
  }
  .lb-name { font-size: 13.5px; font-weight: 700; color: var(--ink); line-height: 1.3; }
  .lb-sub { font-family: var(--mono); font-size: 11.5px; color: var(--muted); margin-top: 1px; }
  .lb-metrics { font-family: var(--mono); font-size: 12px; color: var(--ink-soft); text-align: right; }
  .lb-unc { font-family: var(--mono); font-size: 12.5px; font-weight: 700; text-align: right; }

  .d2-box { display: flex; flex-direction: column; gap: 11px; }
  .d2-metrics {
    display: grid;
    grid-template-columns: repeat(3, 1fr);
    gap: 8px;
  }
  .d2-stat {
    background: var(--card);
    border: 1px solid var(--rule);
    border-radius: 5px;
    padding: 9px 11px;
  }
  .d2-stat-lbl {
    font-family: var(--mono);
    font-size: 11px;
    color: var(--muted);
    text-transform: uppercase;
    letter-spacing: 0.04em;
  }
  .d2-stat-val {
    font-family: var(--mono);
    font-size: 15px;
    font-weight: 700;
    color: var(--ink);
    margin-top: 2px;
  }
  .d2-hyp {
    font-size: 13.5px;
    line-height: 1.5;
    color: var(--ink-soft);
    background: var(--card);
    border: 1px solid var(--rule);
    border-left: 3px solid var(--crimson-hi);
    border-radius: 4px;
    padding: 10px 12px;
  }
  .pmid-list { display: flex; flex-direction: column; gap: 7px; }
  .pmid-card {
    display: block;
    text-decoration: none;
    background: var(--card);
    border: 1px solid var(--rule);
    border-radius: 4px;
    padding: 8px 11px;
    transition: border-color 0.16s;
  }
  .pmid-card:hover { border-color: var(--steel); background: var(--card-hi); }
  .pmid-top { font-family: var(--mono); font-size: 11.5px; color: var(--steel-hi); font-weight: 700; }
  .pmid-title { font-size: 12.5px; color: var(--ink-soft); line-height: 1.38; margin-top: 2px; }

  .viz-two {
    display: grid;
    grid-template-columns: 1.08fr 0.92fr;
    gap: 18px;
  }
  @media (max-width: 900px) { .viz-two { grid-template-columns: 1fr; } }
  .vbox {
    background: #0b0b0e;
    border: 1px solid var(--rule);
    border-radius: 6px;
    padding: 18px 20px;
  }
  .vtitle {
    font-family: var(--sans);
    font-size: 15px;
    font-weight: 700;
    color: var(--ink);
    margin-bottom: 10px;
    display: flex;
    justify-content: space-between;
    align-items: baseline;
    gap: 8px;
  }
  .vtitle-sub {
    font-family: var(--mono);
    font-size: 12.5px;
    font-weight: 500;
    color: var(--muted);
    white-space: nowrap;
    flex-shrink: 0;
  }
  .radar-legend {
    display: flex;
    flex-wrap: wrap;
    gap: 16px;
    font-family: var(--sans);
    font-size: 13px;
    color: var(--ink-soft);
    padding: 8px 12px;
    background: var(--card);
    border: 1px solid var(--rule);
    border-radius: 5px;
    margin-bottom: 8px;
  }
  .leg-item { display: inline-flex; align-items: center; gap: 7px; }
  .leg-line { width: 18px; height: 0; display: inline-block; }
  .axis-readout {
    font-family: var(--mono);
    font-size: 13px;
    color: var(--ink);
    padding: 8px 12px;
    background: var(--card);
    border: 1px solid var(--rule);
    border-left: 4px solid var(--crimson-hi);
    border-radius: 4px;
    margin: 10px 0;
  }

  .mini-genes { display: flex; flex-wrap: wrap; gap: 6px; }
  .mg {
    font-family: var(--mono);
    font-size: 12.5px;
    font-weight: 600;
    padding: 4px 9px;
    border-radius: 4px;
    background: var(--card);
    border: 1px solid var(--rule);
    color: var(--ink);
  }
  .mg.pos { border-left: 3px solid var(--crimson-hi); }
  .mg.neg { border-left: 3px solid var(--steel); }
  .mg[data-tip-head] { cursor: help; }
  .trio-arm[data-tip-head] { cursor: help; }
  .wf-row { cursor: help; }

  /* ULTRA-BRIEF FLOATING MOLECULE & GENE TOOLTIP */
  .bio-tip {
    position: fixed;
    left: 0;
    top: 0;
    z-index: 9999;
    pointer-events: none;
    max-width: 345px;
    background: #14131b;
    border: 1px solid var(--rule-hi);
    border-left: 3px solid var(--crimson-hi);
    border-radius: 5px;
    padding: 9px 12px;
    box-shadow: 0 10px 28px rgba(0, 0, 0, 0.72);
    opacity: 0;
    transform: translateY(3px);
    transition: opacity 0.12s var(--ease-paper), transform 0.12s var(--ease-paper);
  }
  .bio-tip.show { opacity: 1; transform: translateY(0); }
  .bio-tip.cool { border-left-color: var(--steel); }
  .bio-tip.neutral { border-left-color: var(--ink); }
  .bt-head {
    font-family: var(--mono);
    font-size: 12px;
    font-weight: 700;
    color: var(--ink);
    margin-bottom: 3px;
  }
  .bt-body {
    font-family: var(--sans);
    font-size: 12.5px;
    line-height: 1.42;
    color: var(--ink-soft);
  }

  .foot {
    max-width: 980px;
    margin: 20px auto 0;
    font-size: 12px;
    line-height: 1.55;
    color: #9e968b;
    text-align: center;
  }
</style>
</head>
<body>
<div class="bio-tip" id="bio-tip">
  <div class="bt-head" id="bt-head"></div>
  <div class="bt-body" id="bt-body"></div>
</div>
<div class="wrap">

  <div class="masthead">
    <div>
      <div class="brand">Cork<span class="brand-dot">.</span></div>
      <div class="brand-sub">Steroid-sparing cytokine-storm discovery lab &mdash; screen CRISPR edits and &lt;600 Da clinical inhibitors on primary human <b>CD14+ Monocytes</b> and zero-shot <b>FOXP3+ Treg</b> cells via Google&rsquo;s <b>CellGemma</b> + <b>Gemini Decision 2</b>.</div>
    </div>
    <div class="hw-pills" id="hw-pills"></div>
  </div>

  <div class="sheet">
    <!-- STEP 1: CHOOSE COMPARTMENT & CANDIDATE UNCOUPLER -->
    <div class="sec-hdr first">
      <span class="sec-lbl"><span class="sec-num">1.</span>Select Immune Compartment &amp; Candidate Uncoupler</span>
      <span class="sec-hint">Hover any drug, target, pathway, or gene for mechanism &amp; significance</span>
    </div>

    <div class="exp-tabs" id="exp-tabs">
      <button class="exp-tab active" data-exp="monocytes">
        <div class="et-tag">Compartment A &middot; Primary Human CD14+ Monocytes (Donor4 PBS, n=64 Cells)</div>
        <div class="et-title">CAR-T Cytokine-Storm Uncouplers (IFN-&gamma; + TNF-&alpha; + IL-1&beta;)</div>
        <div class="et-goal">Silence pyrogenic storm cytokines (<b>IL1B, IL6, TNF, CXCL8, CCL2</b>) without <b>Dexamethasone</b> or <b>Ruxolitinib</b>&rsquo;s collapse of antiviral <b>ISGs</b> &amp; <b>HLA-I</b>.</div>
      </button>
      <button class="exp-tab" data-exp="cd4_treg">
        <div class="et-tag">Compartment B &middot; Zero-Shot Primary Human FOXP3+ Treg (Donor1 PBS, n=48 Cells)</div>
        <div class="et-title">Zero-Shot Autoimmune Treg Stabilizers (IL-6 + IL-23 Storm)</div>
        <div class="et-goal">100% unseen cell compartment + unseen <b>IL-6</b> stimulus: block pathogenic <b>Th17</b> skewing while preserving <b>FOXP3, IL2RA, CTLA4, TIGIT, IKZF2</b> identity.</div>
      </button>
    </div>

    <div class="run-strip" id="run-strip"></div>

    <div class="trio-strip" id="trio-strip"></div>

    <div class="live-bar">
      <button class="live-btn" id="btn-stream" disabled>Checking L4 GPU...</button>
      <select class="ctrl-in" id="sel-max-tok">
        <option value="160">160 tokens/arm (~42s trio)</option>
        <option value="256" selected>256 tokens/arm (~65s trio)</option>
        <option value="512">512 tokens/arm (~2.1m trio)</option>
      </select>
      <button class="nn-btn" id="btn-custom-toggle">Custom Drug / CRISPR + Storm</button>
      <span class="live-stat" id="live-stat">Evaluates Candidate against Broad Steroid &amp; Reference Controls on the same human donor cells</span>

      <div class="custom-drawer" id="custom-drawer">
        <select class="ctrl-in" id="cust-kind">
          <option value="genetic">CRISPR Knockdown / Activation</option>
          <option value="drug">Small Molecule (&lt;600 Da SMILES)</option>
          <option value="cytokine">Single Cytokine</option>
        </select>
        <span id="cust-fields"></span>
        <button class="nn-btn on" id="btn-run-custom">Stream Custom + Controls on L4</button>
      </div>
    </div>

    <!-- STEP 2: INSIDE CELLGEMMA + ALWAYS-VISIBLE NEURAL CIRCUIT -->
    <div class="sec-hdr">
      <span class="sec-lbl"><span class="sec-num">2.</span>How CellGemma Computes Each Gene&rsquo;s Fold-Change</span>
      <button class="nn-btn" id="btn-raw-toggle">Inspect Raw Prompt &amp; LM Stream</button>
    </div>

    <div class="pass-grid">
      <div class="pcard">
        <div class="pc-top">
          <span class="pc-step">Pass 1 &middot; 4B Gemma Language Model (NVIDIA L4)</span>
          <span class="pc-stat" id="p1-stat">--</span>
        </div>
        <div class="pc-title" id="p1-title">Baseline Cell + Perturbation &rarr; Ranked Gene Shifts</div>
        <div class="pc-desc" id="p1-desc">Reads the donor single-cell mRNA profile and emits the genes that turn up (+) or down (&minus;) strongest first.</div>
      </div>
      <div class="pipe">&rarr;</div>
      <div class="pcard mlp-hi">
        <div class="pc-top">
          <span class="pc-step">Pass 2 &middot; Safetensors MLP Circuit (Animated Below)</span>
          <span class="pc-stat" id="p2-stat">13 &rarr; 32 &rarr; 32 &rarr; 32 &rarr; 1</span>
        </div>
        <div class="pc-title">Gene Rank &rarr; Numerical Log Fold-Change (LFC)</div>
        <div class="pc-desc">Passes each gene&rsquo;s rank and baseline expression through 96 ReLU neurons from <code>model.safetensors</code> to compute its exact LFC.</div>
      </div>
    </div>

    <div class="raw-drawer" id="raw-drawer"></div>

    <div class="stage-box">
      <div class="sb-top">
        <span class="sb-title" id="sb-title">Pass 2 Neural Circuit</span>
        <div style="display:flex;flex-shrink:0;gap:8px;">
          <button class="nn-btn primary" id="btn-replay">&#8635; Replay Neural Pass</button>
          <button class="nn-btn" id="btn-cycle">Auto-Cycle Genes: OFF</button>
        </div>
      </div>
      <div class="wave-row">
        <span class="wave-pill" id="wave-status">Ready</span>
      </div>
      <div class="gene-explain"><div id="gene-explain"></div></div>
      <div class="gene-chips" id="mlp-chips"></div>
      <div id="nn-svg"></div>
      <div class="hover-strip" id="hover-readout"></div>
    </div>

    <!-- STEP 3: BIOLOGICAL RESULT, CONTROLS, DISCOVERY LEADERBOARD & WHOLE-CELL FINGERPRINT -->
    <div class="sec-hdr">
      <span class="sec-lbl"><span class="sec-num">3.</span>Discovery Verdict, Literature Novelty &amp; Whole-Cell Fingerprint</span>
      <span class="sec-hint" id="step3-sub">Compared directly against Broad Steroid &amp; Reference Controls</span>
    </div>

    <div class="verdict-banner pass" id="verdict-card">
      <div class="vb-top">
        <div class="vb-headline" id="verdict-headline">--</div>
        <div style="display:flex;flex-wrap:wrap;gap:8px;">
          <span id="verdict-pill" class="pbadge good">--</span>
          <span id="qc-pill" class="pbadge good">--</span>
        </div>
      </div>
      <div class="vb-body">
        <div>
          <div class="vb-col-lbl">Result vs. Matched Controls</div>
          <div class="vb-text" id="verdict-result"></div>
        </div>
        <div>
          <div class="vb-col-lbl">Translational Significance</div>
          <div class="vb-text" id="verdict-sig"></div>
        </div>
      </div>
    </div>

    <div class="checks-grid">
      <div class="gcard" id="g1-card">
        <div class="mtop">
          <span id="g1-title">Check 1</span>
          <span id="g1-badge" class="pbadge good">--</span>
        </div>
        <div class="g-rule" id="g1-rule">--</div>
        <div class="tri-tracks" id="g1-tri"></div>
        <div class="mini-genes" id="g1-genes"></div>
      </div>

      <div class="gcard" id="g2-card">
        <div class="mtop">
          <span id="g2-title">Check 2</span>
          <span id="g2-badge" class="pbadge good">--</span>
        </div>
        <div class="g-rule" id="g2-rule">--</div>
        <div class="tri-tracks" id="g2-tri"></div>
        <div class="mini-genes" id="g2-genes"></div>
      </div>
    </div>

    <div class="disc-grid">
      <div class="vbox">
        <div class="vtitle">
          <span id="lb-title">Compartment Uncoupler Leaderboard</span>
          <span class="vtitle-sub">Click any row to inspect &amp; replay</span>
        </div>
        <div class="lb-list" id="lb-list"></div>
      </div>

      <div class="vbox">
        <div class="vtitle">
          <span>Gemini Decision 2 &middot; Literature &amp; White-Space Triage</span>
          <span class="vtitle-sub">0 output tokens &middot; EuropePMC</span>
        </div>
        <div class="d2-box" id="d2-box"></div>
      </div>
    </div>

    <div class="viz-two">
      <div class="vbox">
        <div class="vtitle">
          <span>Whole-Cell 6-Pathway Radar</span>
          <span class="vtitle-sub">Click any pathway axis to inspect its genes</span>
        </div>
        <div class="radar-legend">
          <span class="leg-item"><span class="leg-line" style="border-top:2.5px solid #ea3354;"></span><b style="color:var(--ink);">Selected Run</b></span>
          <span class="leg-item"><span class="leg-line" style="border-top:2px dashed #f7f3ec;"></span><span id="leg-pos-lbl">Reference Ctrl</span></span>
          <span class="leg-item"><span class="leg-line" style="border-top:2px dotted #8ca7d6;"></span><span style="color:var(--steel-hi);" id="leg-neg-lbl">Steroid Ctrl</span></span>
          <span class="leg-item"><span class="leg-line" style="border-top:1.5px dashed #6a6478;"></span><span style="color:var(--muted);">0.00 Baseline</span></span>
        </div>
        <div id="radar-svg"></div>
        <div class="axis-readout" id="radar-sel-lbl">Antiviral ISGs</div>
        <div class="mini-genes" id="radar-axis-genes"></div>
      </div>

      <div class="vbox">
        <div class="vtitle">
          <span>Largest Shifts Across Entire Transcriptome</span>
          <span id="rms-lbl" class="vtitle-sub">Global RMS --</span>
        </div>
        <div id="waterfall-svg"></div>
      </div>
    </div>
  </div>

  <div class="foot" id="disclaimer-text"></div>
  <div class="foot" style="margin-top:8px;">
    Free for academic, educational &amp; non-commercial research (<a href="https://polyformproject.org/licenses/noncommercial/1.0.0/" target="_blank" rel="noopener noreferrer" style="color:var(--ink-soft);text-decoration:underline;">PolyForm Noncommercial 1.0.0</a>) &middot; Commercial biotech/pharma R&amp;D licensing &amp; private GPU batch screening: <a href="mailto:me@gretchenboria.com" style="color:var(--crimson-hi);font-weight:600;text-decoration:none;">me@gretchenboria.com</a>
  </div>
</div>

<script>
const INPUT_NAMES = [
  "sign", "rank", "n_up", "n_dn",
  "t0", "t1", "t2", "t3", "t4", "t5", "t6", "global",
  "base"
];

let STATE = null;
let LAST_TRACE = null;
let ACTIVE_EXP = "monocytes";
let CURRENT_RUN = "";
let SELECTED_GENE_IDX = 0;
let SELECTED_AXIS_IDX = 0;
let AUTO_CYCLE = false;
let CYCLE_TIMER = null;
let LIVE_ES = null;
let LIVE_STREAMING = false;
let ACTIVE_GPU_ARM = "";
let LIVE_ARM_STATS = null;
let NN_RAF = null;
let NN_HOLD_TIMER = null;
let NN_ANIMATING = false;
let SHOWCASED_TRACE = null;
let SHOWCASED_COUNTS = null;
let PENDING_STREAM_TRACE = null;
let PENDING_STREAM_COUNTS = null;
let LAST_SECONDARY_RENDER_MS = 0;

function esc(s) {
  return String(s).replace(/&/g,"&amp;").replace(/</g,"&lt;").replace(/>/g,"&gt;").replace(/"/g,"&quot;");
}

/* ULTRA-BRIEF MOLECULE, TARGET, PATHWAY & GENE HOVER GLOSSARY */
const MOL_TIPS = {
  crs_pde4b_kd_mono: [
    "PDE4B Knockdown + CRS Storm · White-Space Uncoupler",
    "Silences cyclic-AMP phosphodiesterase-4B during IFN-g + TNF + IL-1b storm; raises intracellular cAMP/PKA to curb TNF/IL1B while sparing STAT1 antiviral ISGs (0 direct PubMed hits).",
    "crimson"
  ],
  crs_irak4_kd_mono: [
    "IRAK4 Knockdown + CRS Storm · MyD88/IL-1R Kinase Uncoupler",
    "Blocks the obligate kinase downstream of IL-1R/MyD88 amplification during triple CRS storm without inhibiting JAK1/STAT1 interferon receptors.",
    "crimson"
  ],
  crs_deucravacitinib_mono: [
    "Deucravacitinib (1 uM, 425 Da) + CRS Storm · Allosteric TYK2i",
    "Oral JH2-pseudokinase TYK2 inhibitor; tests whether allosteric TYK2 blockade uncouples myeloid chemokine storm without pan-JAK1/2 paralysis.",
    "crimson"
  ],
  crs_acod1_act_mono: [
    "ACOD1 Activation + CRS Storm · Endogenous Itaconate Switch",
    "CRISPRa activation of mitochondrial aconitate decarboxylase (IRG1); synthesizes endogenous itaconate to alkylate KEAP1/NLRP3 and brake pyrogenic storm.",
    "crimson"
  ],
  crs_hdac6_kd_mono: [
    "HDAC6 Knockdown + CRS Storm · Cytosolic Deacetylase Uncoupler",
    "Silences microtubule/inflammasome-trafficking HDAC6; disrupts NLRP3/pyrogenic transport without nuclear pan-HDAC toxicity.",
    "crimson"
  ],
  crs_ripk1_kd_mono: [
    "RIPK1 Knockdown + CRS Storm · PANoptosis Kinase Probe",
    "Blocks the kinase hub driving synergistic TNF-alpha + IFN-gamma inflammatory cell death (PANoptosis) while testing antiviral sparing.",
    "crimson"
  ],
  crs_ruxolitinib_mono: [
    "Ruxolitinib (1 uM, 306 Da) + CRS Storm · Pan-JAK1/2i Benchmark",
    "Clinical JAK1/2 inhibitor used in refractory CRS/HLH; blunts hyperinflammation at the cost of extinguishing JAK-STAT antiviral interferon defense.",
    "cool"
  ],
  crs_dexamethasone_mono: [
    "Dexamethasone (1 uM, 392 Da) + CRS Storm · Broad Steroid Control",
    "First-line clinical CRS corticosteroid; suppresses pyrogenic chemokines/IL-1beta while broadly collapsing host antiviral ISGs and APC co-stimulation.",
    "cool"
  ],
  crs_storm_untreated_mono: [
    "Untreated CAR-T CRS Storm · IFN-gamma + TNF-alpha + IL-1beta",
    "Synergistic 3-cytokine myeloid storm trigger modeling acute CAR-T Cytokine Release Syndrome on primary human CD14+ monocytes.",
    "neutral"
  ],
  treg_tyk2_kd_storm: [
    "TYK2 Knockdown + IL-6/IL-23 Storm · Zero-Shot Treg Uncoupler",
    "Blocks the IL-23R-coupled TYK2 kinase in primary human FOXP3+ Tregs while completely sparing JAK1/JAK3/STAT5 IL-2 lineage maintenance.",
    "crimson"
  ],
  treg_stat3_kd_storm: [
    "STAT3 Knockdown + IL-6/IL-23 Storm · Dual Storm Hub Blockade",
    "Silences the shared STAT3 transcription factor downstream of both IL-6 and IL-23 that otherwise destabilizes FOXP3 toward pathogenic Th17.",
    "crimson"
  ],
  treg_ptpn2_kd_storm: [
    "PTPN2 Knockdown + IL-6/IL-23 Storm · White-Space Phosphatase Probe",
    "Silences T-cell protein tyrosine phosphatase (TC-PTP) in human Tregs under dual IL-6 + IL-23 storm to test STAT5 vs STAT1/3 lineage locking (1 PubMed hit).",
    "crimson"
  ],
  treg_prdm1_act_storm: [
    "PRDM1 (Blimp-1) Activation + IL-6/IL-23 Storm · Effector-Treg Lock",
    "CRISPRa activation of Blimp-1 transcription factor in human Tregs under Th17 storm to enforce IL-10/CTLA4/ICOS suppressive stability.",
    "crimson"
  ],
  treg_il2_pos_ctrl: [
    "IL-2 Treg Maintenance · Lineage Positive Control",
    "Canonical STAT5 survival and lineage-stabilizing cytokine for human CD25hi FOXP3+ regulatory T cells.",
    "neutral"
  ],
  treg_dexamethasone_storm: [
    "Dexamethasone (1 uM) + IL-6/IL-23 Storm · Broad Steroid Control",
    "Broad glucocorticoid exposure on primary human Tregs under inflammatory storm; benchmarks non-selective T-cell transcriptional suppression.",
    "cool"
  ],
  treg_il6_il23_storm: [
    "Untreated IL-6 + IL-23 Storm · Zero-Shot Pathogenic Trigger",
    "Dual autoimmune storm (IL-6 + IL-23 heterodimer) that drives FOXP3 destabilization and pathogenic Th17 conversion in human CD4+ T cells.",
    "neutral"
  ]
};

const AXIS_TIPS = {
  antiviral: ["Antiviral ISGs", "Interferon-stimulated enzymes (ISG15, IFIT1, MX1, OAS1) essential for viral clearance that broad steroids and pan-JAK inhibitors wipe out."],
  apc_priming: ["APC / HLA-I Priming", "MHC Class I (HLA-A, TAP1) and co-stimulatory receptors (CD86, CD83, CCR7) required to present antigen to T cells."],
  chemokines: ["Chemokine Homing", "Monocyte and T-cell chemoattractants (CCL2, CCL7, CXCL9/10/11) amplified during acute cytokine storms."],
  inflammasome: ["Pyrogenic CRS / Fever", "Core cytokine-release-syndrome effectors (IL1B, IL6, TNF, CXCL8, PTGS2, NLRP3) driving fever, hypotension, and neurotoxicity."],
  m2_repair: ["M2 / Steroid Skew", "Glucocorticoid-induced chaperones (FKBP5) and scavenger receptors (CD163, MARCHF1) marking broad steroid reprogramming."],
  stress_growth: ["Chaperone / Stress", "Proteostasis chaperones (HSP90, CALR, SQSTM1) and cell-cycle regulators (CDKN1A, ATF3)."],
  treg_core: ["Treg Core Identity", "Master regulatory T-cell lineage markers (FOXP3, IL2RA/CD25, CTLA4, TIGIT, IKZF2/Helios, GITR) required for immune tolerance."],
  tcell_memory: ["Stem / Memory Fitness", "Stem-like memory T-cell survival factors (TCF7, LEF1, IL7R, BCL2, CCR7) preserving long-term T-cell persistence."],
  suppressive: ["Suppressive Checkpoints", "Anti-inflammatory effector molecules (IL10, TGFB1, LAG3, ICOS, ENTPD1/CD39) that quell autoimmune tissue attack."],
  th17_storm: ["Th17 / Storm Skew", "Pathogenic Th17 conversion program (RORC, IL17A, IL17F, IL23R, CCR6, STAT3) triggered by IL-6 + IL-23 storm."],
  pro_inflam: ["Inflammatory Effectors", "Cytotoxic and pro-inflammatory cytokines (IFNG, TNF, IL6, CSF2/GM-CSF, GZMB) marking loss of Treg restraint."]
};

const GENE_TIPS = {
  // Uncoupler Drug & CRISPR Targets
  PDE4B: "cAMP-specific phosphodiesterase-4B; selective myeloid knockdown elevates cAMP to suppress TNF/IL-1b storm while sparing ISGs.",
  IRAK4: "Interleukin-1 receptor-associated kinase 4; essential MyD88/IL-1R signaling hub dispensable for Type-I/II IFN STAT1 defense.",
  TYK2: "Tyrosine kinase 2 coupled to IL-23R and IL-12R; selective blockade halts Th17 storm while sparing IL-2/JAK3/STAT5 Treg survival.",
  ACOD1: "Aconitate decarboxylase 1 (IRG1); produces endogenous itaconate to inhibit NLRP3 inflammasome and oxidative cytokine storm.",
  HDAC6: "Cytosolic histone deacetylase 6 controlling microtubule trafficking and inflammasome assembly.",
  RIPK1: "Receptor-interacting serine/threonine kinase 1; scaffold and kinase driving TNF + IFN-gamma inflammatory PANoptosis.",
  PTPN2: "Protein tyrosine phosphatase non-receptor type 2 (TC-PTP); dephosphorylates JAK/STAT substrates in human T cells.",
  PRDM1: "Blimp-1 transcription factor; locks in IL-10-producing effector regulatory T-cell identity under inflammatory stress.",
  STAT3: "Signal transducer and activator of transcription 3; shared driver of IL-6 and IL-23 pathogenic Th17 conversion.",

  // Treg & T-Cell Lineage / Pathogenic Th17 Markers
  FOXP3: "Master lineage-defining transcription factor of regulatory T cells; loss under IL-6/IL-23 converts Tregs into inflammatory effectors.",
  IL2RA: "CD25 high-affinity IL-2 receptor alpha chain; captures IL-2 to sustain FOXP3 stability and deprive effector T cells.",
  CTLA4: "Core Treg checkpoint receptor that strips CD80/CD86 from APCs to prevent runaway autoimmune T-cell activation.",
  TIGIT: "Coinhibitory receptor marking highly suppressive, lineage-stable human FOXP3+ regulatory T cells.",
  IKZF2: "Helios zinc-finger transcription factor; locks thymic-derived Treg epigenetic stability against inflammatory conversion.",
  TNFRSF18: "GITR surface receptor abundantly expressed on activated human regulatory T cells.",
  TCF7: "TCF-1 stem-memory transcription factor maintaining self-renewal and survival of human T cells.",
  LEF1: "Lymphoid enhancer-binding factor 1; cooperates with TCF-1 to preserve resting T-cell fitness and restrain Th17 drift.",
  IL7R: "CD127 interleukin-7 receptor supporting homeostatic T-cell survival and memory maintenance.",
  SELL: "CD62L L-selectin adhesion receptor guiding naive and central-memory T cells into lymph nodes.",
  LAG3: "MHC-II-binding inhibitory checkpoint used by Tregs to suppress dendritic-cell maturation.",
  ICOS: "Inducible T-cell costimulator sustaining effector-Treg survival and IL-10 production in inflamed tissues.",
  IL10: "Flagship anti-inflammatory cytokine secreted by effector Tregs to resolve mucosal and systemic inflammation.",
  TGFB1: "Transforming growth factor beta-1; enforces peripheral Treg induction and restrains effector proliferation.",
  ENTPD1: "CD39 ectonucleotidase on Tregs that degrades inflammatory extracellular ATP into immunosuppressive adenosine.",
  PDCD1: "PD-1 inhibitory receptor modulating T-cell activation threshold and tissue tolerance.",
  RORC: "ROR-gamma-t master transcription factor of Th17 differentiation induced by dual IL-6 + IL-23 signaling.",
  IL17A: "Signature Th17 inflammatory cytokine driving neutrophil recruitment and autoimmune tissue pathology.",
  IL17F: "Pro-inflammatory Th17 cytokine co-expressed with IL-17A in pathogenic autoimmune plaques and colitis.",
  IL23R: "Interleukin-23 receptor upregulated by IL-6/STAT3; locks T cells into pathogenic GM-CSF/IL-17 inflammatory state.",
  CCR6: "Chemokine receptor guiding Th17 and inflammatory T cells into mucosal and CNS autoimmune lesions.",
  BATF: "AP-1 pioneer factor required to open chromatin at RORC and IL-17 loci during Th17 conversion.",
  IFNG: "Interferon-gamma; potent macrophage-activating cytokine driving CAR-T CRS synergy and Th1 inflammation.",
  CSF2: "GM-CSF cytokine; hallmark effector of pathogenic IL-23-driven autoimmune T cells and neuroinflammation.",
  GZMB: "Granzyme B cytotoxic protease induced during hyper-inflammatory T-cell and NK activation.",
  TBX21: "T-bet master Th1 transcription factor driving IFN-gamma expression.",

  // Antiviral ISGs & Antigen Presentation
  ISG15: "Ubiquitin-like antiviral tag; core marker of protective Type-I interferon activity.",
  IFIT1: "Binds viral RNA to block translation; flagship interferon-stimulated antiviral effector.",
  IFIT2: "Interferon-induced RNA-binding protein that restricts viral replication.",
  IFIT3: "Stabilizes the IFIT1 antiviral complex; rises sharply under intact interferon signaling.",
  MX1: "GTPase molecular motor that traps viral nucleocapsids; key host antiviral defense marker.",
  OAS1: "Senses viral dsRNA and activates RNase L to halt viral replication.",
  RSAD2: "Viperin antiviral enzyme that blocks viral budding and RNA synthesis.",
  STAT1: "Master transcription factor downstream of interferon receptors driving antiviral immunity.",
  STING1: "ER cyclic-dinucleotide sensor coupling cytosolic DNA detection to Type-I interferon defense.",
  CCR7: "Lymph-node homing receptor guiding antigen-presenting cells and central-memory T cells.",
  CD83: "Surface stabilizer of MHC-II and CD86 on mature antigen-presenting cells.",
  CD86: "Essential B7-2 co-stimulatory ligand required for productive T-cell priming.",
  CD40: "Co-stimulatory receptor licensing myeloid APCs for T-cell and B-cell immunity.",
  LY75: "DEC-205 endocytic antigen-capture receptor for cross-presentation.",
  FSCN1: "Fascin actin-bundling protein supporting APC-T-cell immunological synapses.",
  LAMP3: "DC-LAMP lysosomal glycoprotein marking mature human antigen-presenting cells.",
  "HLA-A": "MHC Class I heavy chain presenting intracellular peptides to CD8+ cytotoxic T cells.",
  "HLA-B": "Polymorphic MHC Class I heavy chain essential for viral and tumor peptide presentation.",
  "HLA-C": "MHC Class I heavy chain regulating both CD8+ T-cell recognition and NK-cell licensing.",
  B2M: "Beta-2-microglobulin light chain required for surface display of all MHC Class I complexes.",
  TAP1: "ER peptide transporter loading cytosolic antigens onto MHC Class I molecules.",
  TNFSF13B: "BAFF cytokine supporting B-cell survival and humoral immunity.",

  // CRS Pyrogenic Storm, Chemokines & Steroid Markers
  CXCL10: "IP-10 chemokine recruiting CXCR3+ effector T cells; strongly amplified during IFN-gamma CRS.",
  CXCL9: "MIG chemokine induced by IFN-gamma during macrophage activation and CRS.",
  CXCL11: "I-TAC high-affinity CXCR3 chemokine induced by interferons.",
  CCL2: "MCP-1 monocyte chemoattractant; major driver of myeloid influx and ICANS neurotoxicity in CAR-T CRS.",
  CCL7: "MCP-3 pleiotropic chemokine amplifying monocyte and granulocyte recruitment in cytokine storm.",
  CXCL8: "IL-8 neutrophil chemokine driving vascular leak and acute tissue damage during CRS.",
  NLRP3: "Cytosolic danger sensor nucleating the caspase-1 inflammasome during acute myeloid storm.",
  PYCARD: "ASC inflammasome adaptor bridging NLRP3 to caspase-1.",
  CASP1: "Inflammasome protease cleaving pro-IL-1beta and gasdermin-D.",
  IL1B: "Master pyrogenic cytokine initiating fever, endothelial activation, and CAR-T neurotoxicity.",
  IL18: "Inflammasome-cleaved cytokine amplifying IFN-gamma release in macrophage activation syndrome.",
  GSDMD: "Gasdermin-D pyroptotic pore releasing mature IL-1beta during cytokine storm.",
  TNF: "Master vascular-leak and shock cytokine driving synergistic CAR-T CRS toxicity with IFN-gamma.",
  IL6: "Central clinical driver of CAR-T Cytokine Release Syndrome fever, hypotension, and acute-phase CRP.",
  PTGS2: "COX-2 prostaglandin-E2 synthase directly mediating systemic fever and inflammatory pain.",
  S100A8: "Calprotectin alarmin subunit massively released during hyper-inflammatory myeloid storms.",
  S100A9: "Calprotectin alarmin partner to S100A8 amplifying TLR4/myeloid cytokine release.",
  CD163: "Scavenger receptor strongly upregulated by glucocorticoids (Dexamethasone) on M2-skewed monocytes.",
  MARCHF1: "Ubiquitin ligase that degrades surface MHC-II and CD86 during immunosuppressive skewing.",
  MRC1: "CD206 mannose receptor marking M2/steroid-reprogrammed myeloid cells.",
  CLEC10A: "Tolerogenic myeloid C-type lectin receptor.",
  LRP1: "Effercytosis receptor dampening innate NF-kB activation.",
  VSIG4: "Macrophage checkpoint receptor that inhibits T-cell proliferation.",
  FKBP5: "Canonical glucocorticoid-receptor target gene; direct molecular readout of Dexamethasone steroid action.",
  DUSP1: "Steroid-induced MAPK phosphatase shutting down JNK/p38 signaling.",
  CDKN1A: "p21 cyclin-dependent kinase inhibitor regulating cell-cycle arrest under cellular stress.",
  GADD45A: "Stress-inducible DNA-repair and growth-arrest regulator.",
  HSP90AA1: "Inducible cytosolic heat-shock chaperone maintaining kinase stability.",
  HSP90B1: "Endoplasmic-reticulum GRP94 chaperone folding secreted immune receptors.",
  CALR: "Calreticulin ER calcium-binding lectin chaperone assisting MHC-I peptide loading.",
  SQSTM1: "p62 selective autophagy adaptor clearing damaged signaling complexes.",
  ATF3: "Stress-inducible transcription factor restraining secondary inflammatory bursts.",
  "H1-0": "Linker histone H1.0 associated with chromatin condensation.",
  "H3-3B": "Replacement histone H3.3 deposited at actively transcribed immune loci.",
  CD14: "Lineage-defining co-receptor of primary human classical monocytes.",
  LYZ: "Lysozyme antimicrobial enzyme abundantly expressed in resting human monocytes.",
  EDN1: "Endothelin-1 vasoconstrictor & endothelial-leak peptide; top vascular-shock effector induced (+1.99 LFC) by triple CRS storm.",
  CLEC5A: "DAP12-coupled myeloid storm lectin driving lethal cytokine shock and vascular permeability; silenced by IRAK4-KD, ACOD1-Act, and Deucravacitinib.",
  C1QC: "Complement C1q subcomponent C; amplifies classical complement inflammation (+1.99 LFC) during macrophage activation storm.",
  CCL5: "RANTES chemokine (+1.64 LFC in CRS storm) recruiting effector T cells and monocytes into hyper-inflamed tissue.",
  CCL8: "MCP-2 monocyte chemokine induced during myeloid JAK/STAT remodeling.",
  TRAF1: "TNF-receptor-associated factor 1 (+1.15 LFC in CRS storm) sustaining NF-kB inflammatory survival signaling.",
  BCL2A1: "Bfl-1 anti-apoptotic NF-kB target (+1.30 LFC in CRS storm) locking hyper-inflammatory monocytes against resolution.",
  IFI27: "Interferon alpha-inducible protein 27; protective antiviral effector (+0.84 LFC) crushed to -0.82 LFC by Dexamethasone.",
  TBXAS1: "Thromboxane-A synthase 1 synthesizing prothrombotic eicosanoid TXA2 in myeloid cells.",
  FCN1: "Ficolin-1 innate complement-activating pattern-recognition lectin on classical monocytes.",
  CISH: "Cytokine-inducible SH2 protein; canonical direct STAT5 transcriptional target (+1.09 LFC) confirming active IL-2 Treg signaling.",
  SOCS2: "Suppressor of cytokine signaling 2; flagship STAT5 target (+1.38 LFC) induced by IL-2 in zero-shot primary human FOXP3+ Tregs.",
  RGS1: "Regulator of G-protein signaling 1; tissue-retention & T-cell dysfunction marker induced by IL-6/IL-23 storm (+0.51) and hyper-amplified by PTPN2-KD (+1.15).",
  GBP5: "Guanylate-binding protein 5; inflammatory GTPase elevated under IL-6/IL-23 storm and doubled (+1.23 LFC) upon PTPN2 loss.",
  IFITM1: "Interferon-induced transmembrane protein 1 remodeled during T-cell cytokine provocation.",
  TOB1: "Transducer of ERBB2-1; T-cell quiescence/anergy brake massively induced (+1.86 LFC) by Dexamethasone steroid exposure.",
  CMPK2: "Mitochondrial nucleotide kinase required for antiviral ISG defense; collapsed by Dexamethasone (-1.63) and PTPN2-KD (-1.85), spared by TYK2/STAT3/PRDM1 edits.",
  XAF1: "XIAP-associated interferon cofactor collapsed (-1.94 LFC) by IL-6/IL-23 storm and rescued (+0.10 LFC) by TYK2-KD and PRDM1-Act."
};

function molTipAttrs(runKey, fallbackTitle) {
  const clean = String(runKey || "").replace(/^live_neg__/, "").replace(/^live_pos__/, "").replace(/^live_/, "");
  const hit = MOL_TIPS[clean];
  if (hit) {
    return `data-tip-head="${esc(hit[0])}" data-tip-body="${esc(hit[1])}" data-tip-tone="${hit[2]}"`;
  }
  const t = String(fallbackTitle || clean);
  if (t.includes("Dexamethasone")) {
    return `data-tip-head="Dexamethasone (1 uM) · Broad Steroid Control" data-tip-body="Clinical corticosteroid benchmark; suppresses storm cytokines while broadly collapsing antiviral ISGs." data-tip-tone="cool"`;
  }
  return `data-tip-head="${esc(t)}" data-tip-body="Combinatorial perturbation evaluated against matched Broad Steroid and Reference Controls on the same human donor cells." data-tip-tone="crimson"`;
}

function geneTipAttrs(sym, lfcVal) {
  const cleanSym = String(sym || "").replace(/^[+-]/, "").toUpperCase();
  const desc = GENE_TIPS[cleanSym];
  const partners = (LAST_TRACE && LAST_TRACE.gene_kg_partners && LAST_TRACE.gene_kg_partners[cleanSym]) || "";
  const lfcTag = (lfcVal !== undefined && lfcVal !== null && !Number.isNaN(Number(lfcVal)))
    ? ` (${Number(lfcVal) >= 0 ? '+' : ''}${Number(lfcVal).toFixed(2)} LFC)`
    : "";
  const body = desc
    ? desc
    : (partners
      ? `Human gene in CellGemma KG; functionally coupled to ${partners}.`
      : "Human transcriptome gene decoded across 18,330 primary immune genes by CellGemma Pass 2.");
  const tone = (lfcVal !== undefined && Number(lfcVal) < 0) ? "cool" : "crimson";
  return `data-tip-head="${esc(cleanSym + lfcTag)}" data-tip-body="${esc(body)}" data-tip-tone="${tone}"`;
}

(function wireGlobalHoverTip() {
  const tipEl = document.getElementById("bio-tip");
  const headEl = document.getElementById("bt-head");
  const bodyEl = document.getElementById("bt-body");
  if (!tipEl || !headEl || !bodyEl) return;

  function placeTip(ev) {
    const pad = 14;
    const rect = tipEl.getBoundingClientRect();
    let x = ev.clientX + 14;
    let y = ev.clientY + 16;
    if (x + rect.width + pad > window.innerWidth) x = Math.max(pad, ev.clientX - rect.width - 12);
    if (y + rect.height + pad > window.innerHeight) y = Math.max(pad, ev.clientY - rect.height - 12);
    tipEl.style.left = x + "px";
    tipEl.style.top = y + "px";
  }

  function closestTip(node) {
    const el = (node && node.closest) ? node : (node && node.parentElement);
    return (el && el.closest) ? el.closest("[data-tip-head]") : null;
  }

  document.addEventListener("mouseover", (ev) => {
    const t = closestTip(ev.target);
    if (!t) return;
    headEl.textContent = t.dataset.tipHead || "";
    bodyEl.textContent = t.dataset.tipBody || "";
    tipEl.className = "bio-tip show " + (t.dataset.tipTone || "");
    placeTip(ev);
  });
  document.addEventListener("mousemove", (ev) => {
    if (tipEl.classList.contains("show")) placeTip(ev);
  });
  document.addEventListener("mouseout", (ev) => {
    const from = closestTip(ev.target);
    if (!from) return;
    const to = closestTip(ev.relatedTarget);
    if (from !== to) tipEl.classList.remove("show");
  });
})();

function easeOutCubic(x) {
  return 1 - Math.pow(1 - Math.max(0, Math.min(1, x)), 3);
}

function isDiscoveryRunForTab(r, expKey) {
  const rk = String(r.run_key || "");
  if (expKey === "cd4_treg") {
    return rk.startsWith("treg_") || (rk.startsWith("live_treg_"));
  }
  return rk.startsWith("crs_") || (rk.startsWith("live_") && !rk.startsWith("live_treg_") && r.compartment !== "tahoe");
}

function getDefaultRunForTab(expKey) {
  const board = (STATE && STATE.discovery_leaderboard && STATE.discovery_leaderboard[expKey]) || [];
  const topCandidate = board.find(row => !row.is_control);
  if (topCandidate) return topCandidate.run_key;
  if (board.length) return board[0].run_key;
  const allRuns = (STATE && STATE.available_runs) || [];
  const fallback = allRuns.find(r => isDiscoveryRunForTab(r, expKey)) || allRuns[0];
  return fallback ? fallback.run_key : "";
}

function renderHeaderPills() {
  if (!STATE) return;
  const hw = STATE.gpu_hardware || {};
  const monoMeta = STATE.parse_control_cell_meta || {};
  const tregMeta = STATE.parse_cd4_treg_control_cell_meta || {};
  const lg = STATE.live_gpu || {};
  let gpuPill = `<span class="hpill gpu">${esc(hw.device_name || 'NVIDIA L4')} &middot; ${hw.peak_vram_mib || '--'} MiB VRAM &middot; ${esc(hw.dtype || 'bfloat16')}</span>`;
  if (lg.available) {
    if (lg.phase === "warming") {
      gpuPill = `<span class="hpill warm">NVIDIA L4 &middot; Loading 14.7 GiB weights (${lg.elapsed_s || 0}s)...</span>`;
    } else if (lg.phase === "ready" || lg.phase === "streaming") {
      gpuPill = `<span class="hpill gpu">NVIDIA L4 LIVE &middot; ${lg.weights_vram_mib || hw.weights_vram_mib} MiB VRAM &middot; cuda:0</span>`;
    }
  }
  const cellText = ACTIVE_EXP === "cd4_treg"
    ? `Zero-Shot Baseline: Parse-10M ${esc(tregMeta.donor || 'Donor1')} ${esc(tregMeta.cell_type || 'FOXP3+ Treg')} (n=${tregMeta.aggregated_single_cell_count || 48} cells)`
    : `Baseline Cell: Parse-10M ${esc(monoMeta.donor || 'Donor4')} ${esc(monoMeta.cell_type || 'CD14+ Mono')} (n=${monoMeta.aggregated_single_cell_count || 64} cells)`;
  document.getElementById("hw-pills").innerHTML = [
    gpuPill,
    `<span class="hpill">${cellText}</span>`
  ].join("");

  const btn = document.getElementById("btn-stream");
  const custBtn = document.getElementById("btn-run-custom");
  if (LIVE_STREAMING) {
    btn.disabled = false;
    btn.textContent = "Stop L4 Stream";
    btn.classList.add("stop");
    if (custBtn) custBtn.disabled = true;
  } else {
    btn.classList.remove("stop");
    if (!lg.available) {
      btn.disabled = true;
      btn.textContent = "Viewing Verified NVIDIA L4 GPU Discovery Screen";
      if (custBtn) custBtn.disabled = true;
    } else if (lg.phase === "warming") {
      btn.disabled = true;
      btn.textContent = `Warming L4 GPU (${lg.elapsed_s || 0}s)...`;
      if (custBtn) custBtn.disabled = true;
    } else if (lg.phase === "ready") {
      btn.disabled = false;
      btn.textContent = "Stream 3-Arm Trio Live on L4 GPU";
      if (custBtn) custBtn.disabled = false;
    } else {
      btn.disabled = true;
      btn.textContent = lg.message || "L4 GPU Busy";
      if (custBtn) custBtn.disabled = true;
    }
  }
}

function renderCustomFields() {
  const kind = document.getElementById("cust-kind").value;
  const mount = document.getElementById("cust-fields");
  const defStorm = ACTIVE_EXP === "cd4_treg" ? "th17_storm" : "crs_storm";
  const stormOpts = `
    <select class="ctrl-in" id="c-cocyt">
      <option value="crs_storm" ${defStorm === 'crs_storm' ? 'selected' : ''}>+ CRS Storm (IFN-g + TNF + IL-1b)</option>
      <option value="th17_storm" ${defStorm === 'th17_storm' ? 'selected' : ''}>+ Autoimmune Storm (IL-6 + IL-23)</option>
      <option value="IFN-beta">+ IFN-beta</option>
      <option value="none">No Storm Co-Stimulus</option>
    </select>
  `;
  if (kind === "cytokine") {
    mount.innerHTML = `<input class="ctrl-in" id="c-cyt" value="${ACTIVE_EXP === 'cd4_treg' ? 'IL-2' : 'IFN-gamma'}" placeholder="IFN-gamma, IL-6, IL-2, TNF..."/>`;
  } else if (kind === "genetic") {
    mount.innerHTML = `
      <input class="ctrl-in" id="c-gene" value="${ACTIVE_EXP === 'cd4_treg' ? 'TYK2' : 'PDE4B'}" placeholder="HGNC gene" style="width:105px;"/>
      <select class="ctrl-in" id="c-dir">
        <option value="knockdown">knockdown</option>
        <option value="activation">activation</option>
      </select>
      ${stormOpts}
    `;
  } else {
    mount.innerHTML = `
      <input class="ctrl-in" id="c-dname" value="Deucravacitinib" placeholder="Drug Name" style="width:135px;"/>
      <input class="ctrl-in" id="c-smiles" value="CNC(=O)c1nnc(NC(=O)C2CC2)cc1Nc1cccc(-c2ncn(C)n2)c1OC" placeholder="SMILES (<600 Da)" style="width:240px;"/>
      <input class="ctrl-in" id="c-conc" value="1.0" placeholder="uM" style="width:65px;"/>
      ${stormOpts}
    `;
  }
}

async function init() {
  STATE = await (await fetch("/api/state")).json();
  document.getElementById("disclaimer-text").textContent = STATE.disclaimer_banner;
  renderHeaderPills();
  renderCustomFields();

  document.getElementById("cust-kind").addEventListener("change", renderCustomFields);
  document.getElementById("btn-custom-toggle").addEventListener("click", () => {
    document.getElementById("custom-drawer").classList.toggle("open");
  });
  document.getElementById("btn-raw-toggle").addEventListener("click", () => {
    const dr = document.getElementById("raw-drawer");
    const open = dr.classList.toggle("open");
    document.getElementById("btn-raw-toggle").textContent = open
      ? "Hide Raw Prompt & LM Stream"
      : "Inspect Raw Prompt & LM Stream";
  });
  document.getElementById("btn-replay").addEventListener("click", () => {
    cancelPendingWaveHold();
    SHOWCASED_TRACE = null;
    renderNeuralStage(true, true);
  });
  document.getElementById("btn-cycle").addEventListener("click", () => {
    AUTO_CYCLE = !AUTO_CYCLE;
    syncCycleButton();
    syncCycleTimer();
    if (AUTO_CYCLE) {
      cancelPendingWaveHold();
      SHOWCASED_TRACE = null;
      renderNeuralStage(true, true);
    }
  });

  document.querySelectorAll("#exp-tabs .exp-tab").forEach(tab => {
    tab.addEventListener("click", () => {
      if (LIVE_STREAMING) stopLiveStream("Switched immune compartment.");
      ACTIVE_EXP = tab.dataset.exp;
      SELECTED_AXIS_IDX = 0;
      document.querySelectorAll("#exp-tabs .exp-tab").forEach(t => t.classList.toggle("active", t.dataset.exp === ACTIVE_EXP));
      CURRENT_RUN = getDefaultRunForTab(ACTIVE_EXP);
      renderHeaderPills();
      renderCustomFields();
      renderRunButtons();
      if (CURRENT_RUN) loadRun(CURRENT_RUN);
    });
  });

  document.getElementById("btn-stream").addEventListener("click", () => {
    if (LIVE_STREAMING) stopLiveStream("Stopped by user.");
    else startLiveStream({mode: "preset", run_key: CURRENT_RUN});
  });
  document.getElementById("btn-run-custom").addEventListener("click", () => {
    const kind = document.getElementById("cust-kind").value;
    const params = {mode: "custom", custom_kind: kind, decoder_key: "parse", compartment: ACTIVE_EXP};
    if (kind === "cytokine") {
      params.cytokine = document.getElementById("c-cyt").value;
    } else if (kind === "genetic") {
      params.gene = document.getElementById("c-gene").value;
      params.direction = document.getElementById("c-dir").value;
      params.co_cytokine = document.getElementById("c-cocyt").value;
    } else {
      params.drug_name = document.getElementById("c-dname").value;
      params.smiles = document.getElementById("c-smiles").value;
      params.concentration_um = document.getElementById("c-conc").value;
      params.co_cytokine = document.getElementById("c-cocyt").value;
    }
    startLiveStream(params);
  });

  CURRENT_RUN = getDefaultRunForTab(ACTIVE_EXP);
  renderRunButtons();
  if (CURRENT_RUN) await loadRun(CURRENT_RUN);

  setInterval(async () => {
    try {
      const gpuSt = await (await fetch("/api/gpu_status")).json();
      if (STATE) {
        STATE.live_gpu = gpuSt;
        renderHeaderPills();
      }
    } catch (_) {}
  }, 3000);
}

function syncCycleButton() {
  const b = document.getElementById("btn-cycle");
  if (!b) return;
  b.classList.toggle("on", AUTO_CYCLE);
  b.textContent = AUTO_CYCLE ? "Auto-Cycle Genes: ON" : "Auto-Cycle Genes: OFF";
}

function syncCycleTimer() {
  if (CYCLE_TIMER) { clearInterval(CYCLE_TIMER); CYCLE_TIMER = null; }
  if (AUTO_CYCLE && !LIVE_STREAMING && LAST_TRACE && LAST_TRACE.decoder_traces.length > 1) {
    CYCLE_TIMER = setInterval(() => {
      const n = Math.min(16, LAST_TRACE.decoder_traces.length);
      SELECTED_GENE_IDX = (SELECTED_GENE_IDX + 1) % n;
      renderNeuralStage(true);
    }, 3200);
  }
}

function cancelPendingWaveHold() {
  if (NN_RAF) { cancelAnimationFrame(NN_RAF); NN_RAF = null; }
  if (NN_HOLD_TIMER) { clearTimeout(NN_HOLD_TIMER); NN_HOLD_TIMER = null; }
  NN_ANIMATING = false;
  PENDING_STREAM_TRACE = null;
  PENDING_STREAM_COUNTS = null;
}

function stopLiveStream(msg) {
  if (LIVE_ES) { LIVE_ES.close(); LIVE_ES = null; }
  LIVE_STREAMING = false;
  ACTIVE_GPU_ARM = "";
  LIVE_ARM_STATS = null;
  cancelPendingWaveHold();
  SHOWCASED_TRACE = null;
  SHOWCASED_COUNTS = null;
  document.getElementById("live-stat").textContent = msg || "Live L4 trio stream finished.";
  renderHeaderPills();
  renderAllVisuals(true);
}

function startLiveStream(params) {
  if (LIVE_ES) LIVE_ES.close();
  AUTO_CYCLE = false;
  syncCycleButton();
  syncCycleTimer();
  cancelPendingWaveHold();
  SHOWCASED_TRACE = null;
  SHOWCASED_COUNTS = null;
  LIVE_ARM_STATS = null;
  LAST_SECONDARY_RENDER_MS = 0;

  const maxTok = document.getElementById("sel-max-tok").value || "256";
  const qs = new URLSearchParams({...params, max_tokens: maxTok, include_controls: "1"});
  LIVE_STREAMING = true;
  ACTIVE_GPU_ARM = "negative_control";
  document.getElementById("live-stat").textContent = "Launching 3-arm trio (Steroid Ctrl -> Reference Ctrl -> Candidate) on L4 cuda:0...";
  renderHeaderPills();

  LIVE_ES = new EventSource("/api/stream_live?" + qs.toString());
  LIVE_ES.onmessage = async (ev) => {
    const msg = JSON.parse(ev.data);
    if (msg.type === "error") { stopLiveStream("Error: " + msg.error); return; }
    if (msg.type === "prompt_ready") {
      LAST_TRACE = msg.initial_trace;
      SELECTED_GENE_IDX = 0;
      renderAllVisuals(false);
      return;
    }
    if (msg.type === "arm_start" && LAST_TRACE) {
      ACTIVE_GPU_ARM = msg.arm_role;
      LIVE_ARM_STATS = {
        role: msg.arm_role,
        title: msg.arm_title,
        up_count: 0,
        down_count: 0,
        generated_tokens: 0,
        prompt_token_count: msg.prompt_token_count
      };
      document.getElementById("live-stat").textContent =
        `[${msg.arm_index}/${msg.arm_total}] ${msg.arm_label} (${msg.arm_title}) prefilling on L4...`;
      renderTrioStrip(LAST_TRACE);
      renderPassSummaryAndRawDrawer(LAST_TRACE);
      return;
    }
    if (msg.type === "token_tick") {
      if (LIVE_ARM_STATS) LIVE_ARM_STATS.generated_tokens = msg.generated_tokens;
      document.getElementById("live-stat").textContent =
        `[${msg.arm_index || 1}/${msg.arm_total || 3} ${msg.arm_short || 'L4'}] ${msg.generated_tokens}/${maxTok} tokens · ${msg.tok_per_sec} tok/s · ${msg.vram_mib} MiB`;
      return;
    }
    if (msg.type === "gene_token" && LAST_TRACE) {
      const armRole = msg.arm_role || "candidate";
      ACTIVE_GPU_ARM = armRole;
      const dt = msg.decoder_trace;
      const armCounts = {up_count: msg.up_count, down_count: msg.down_count};

      LIVE_ARM_STATS = {
        role: armRole,
        title: msg.arm_title || LAST_TRACE.title,
        up_count: msg.up_count,
        down_count: msg.down_count,
        generated_tokens: msg.generated_tokens,
        raw_preview: msg.raw_preview
      };

      LAST_TRACE.decoder_traces = [dt, ...LAST_TRACE.decoder_traces.filter(x => x.gene_symbol !== dt.gene_symbol).slice(0, 15)];

      if (armRole === "negative_control" || armRole === "positive_control") {
        if (!LAST_TRACE.control_trio) LAST_TRACE.control_trio = {};
        const prevArm = LAST_TRACE.control_trio[armRole] || {};
        LAST_TRACE.control_trio[armRole] = {
          ...prevArm,
          role: armRole,
          title: msg.arm_title || prevArm.title,
          up_count: msg.up_count,
          down_count: msg.down_count,
          generated_token_count: msg.generated_tokens,
          latency_seconds: msg.elapsed_s,
          is_live_streamed: true,
          bio_programs: msg.bio_programs || prevArm.bio_programs,
          storm_uncoupling: msg.storm_uncoupling || prevArm.storm_uncoupling,
          separation: msg.separation || prevArm.separation,
        };
      } else {
        LAST_TRACE.residual.up_count = msg.up_count;
        LAST_TRACE.residual.down_count = msg.down_count;
        LAST_TRACE.residual.raw_preview = msg.raw_preview;
        LAST_TRACE.gpu_run_telemetry.generated_token_count = msg.generated_tokens;
        LAST_TRACE.gpu_run_telemetry.latency_seconds = msg.elapsed_s;
        LAST_TRACE.gpu_run_telemetry.peak_vram_mib = msg.vram_mib;
        LAST_TRACE.separation = msg.separation;
        if (msg.bio_programs) LAST_TRACE.bio_programs = msg.bio_programs;
        if (msg.storm_uncoupling) {
          LAST_TRACE.storm_discovery = {
            ...(LAST_TRACE.storm_discovery || {}),
            ...msg.storm_uncoupling
          };
        }

        if (!LAST_TRACE.global_extremes) LAST_TRACE.global_extremes = {rms_residual_shift: 0, top_up: [], top_down: []};
        const ex = LAST_TRACE.global_extremes;
        if (dt.predicted_lfc >= 0) {
          ex.top_up = [...ex.top_up.filter(x => x.gene !== dt.gene_symbol), {gene: dt.gene_symbol, lfc: Number(dt.predicted_lfc.toFixed(3))}]
            .sort((a, b) => b.lfc - a.lfc).slice(0, 6);
        } else {
          ex.top_down = [...ex.top_down.filter(x => x.gene !== dt.gene_symbol), {gene: dt.gene_symbol, lfc: Number(dt.predicted_lfc.toFixed(3))}]
            .sort((a, b) => a.lfc - b.lfc).slice(0, 6);
        }
      }

      document.getElementById("live-stat").textContent =
        `[${msg.arm_index || 1}/${msg.arm_total || 3} ${msg.arm_short || 'L4'}] ${msg.generated_tokens}/${maxTok} tokens · ${msg.tok_per_sec} tok/s · ${msg.token}`;

      // Update lightweight counters & chip list without interrupting an active neural wave!
      renderTrioStrip(LAST_TRACE);
      renderPassSummaryAndRawDrawer(LAST_TRACE);
      if (NN_ANIMATING) {
        PENDING_STREAM_TRACE = dt;
        PENDING_STREAM_COUNTS = armCounts;
      } else {
        SHOWCASED_TRACE = dt;
        SHOWCASED_COUNTS = armCounts;
        renderNeuralStage(true, false);
      }

      // Throttle Step 3 charts to <= ~2.2 updates/sec so bars & polygons glide smoothly without thrashing
      const nowMs = performance.now();
      if (nowMs - LAST_SECONDARY_RENDER_MS >= 450) {
        LAST_SECONDARY_RENDER_MS = nowMs;
        renderDecisionEngine(LAST_TRACE);
        renderRadar(LAST_TRACE);
        renderWaterfall(LAST_TRACE);
      }
      return;
    }
    if (msg.type === "done") {
      LAST_TRACE = msg.final_trace;
      CURRENT_RUN = LAST_TRACE.run_key;
      ACTIVE_EXP = LAST_TRACE.compartment === "cd4_treg" ? "cd4_treg" : "monocytes";
      document.querySelectorAll("#exp-tabs .exp-tab").forEach(t => t.classList.toggle("active", t.dataset.exp === ACTIVE_EXP));
      SELECTED_GENE_IDX = 0;
      STATE = await (await fetch("/api/state")).json();
      renderRunButtons();
      stopLiveStream(`Completed 3-arm L4 trio (${msg.generated_tokens} total tokens in ${msg.elapsed_s}s)`);
    }
  };
  LIVE_ES.onerror = () => { if (LIVE_STREAMING) stopLiveStream("L4 stream closed."); };
}

function renderRunButtons() {
  const runs = (STATE && STATE.available_runs) || [];
  const board = (STATE && STATE.discovery_leaderboard && STATE.discovery_leaderboard[ACTIVE_EXP]) || [];
  const boardMap = Object.fromEntries(board.map((row, idx) => [row.run_key, {...row, rankIdx: idx}]));

  let filtered = runs.filter(r => isDiscoveryRunForTab(r, ACTIVE_EXP));
  if (!filtered.length) {
    // Fallback only if GPU job is still writing crs_/treg_ runs
    filtered = runs.filter(r => r.decoder_key === "parse");
  }
  filtered.sort((a, b) => {
    const ba = boardMap[a.run_key], bb = boardMap[b.run_key];
    const ca = ba ? (ba.is_control ? 1 : 0) : 0;
    const cb = bb ? (bb.is_control ? 1 : 0) : 0;
    if (ca !== cb) return ca - cb;
    const ra = ba ? ba.rankIdx : 99;
    const rb = bb ? bb.rankIdx : 99;
    return ra - rb;
  });

  const strip = document.getElementById("run-strip");
  strip.innerHTML = filtered.map(r => {
    const bm = boardMap[r.run_key];
    let badge = "";
    if (bm) {
      if (bm.is_control) badge = `<span class="ctrl-tag">CTRL</span>`;
      else if (bm.novelty_tier === "white_space_discovery") badge = `<span class="ws-tag">WHITE-SPACE</span>`;
    }
    return `
      <button class="rbtn ${r.run_key === CURRENT_RUN ? 'active' : ''}" data-rk="${esc(r.run_key)}" ${molTipAttrs(r.run_key, r.title)}>
        ${esc(r.title)}${badge}
        <small>${esc(r.subtitle)}</small>
      </button>
    `;
  }).join("");
  strip.querySelectorAll("button").forEach(btn => {
    btn.addEventListener("click", () => {
      if (LIVE_STREAMING) stopLiveStream("Switched perturbation.");
      CURRENT_RUN = btn.dataset.rk;
      strip.querySelectorAll("button").forEach(b => b.classList.toggle("active", b.dataset.rk === CURRENT_RUN));
      loadRun(CURRENT_RUN);
    });
  });
}

async function loadRun(rk) {
  cancelPendingWaveHold();
  SHOWCASED_TRACE = null;
  SHOWCASED_COUNTS = null;
  const res = await fetch("/api/trace", {
    method: "POST",
    headers: {"Content-Type": "application/json"},
    body: JSON.stringify({run_key: rk})
  });
  LAST_TRACE = await res.json();
  SELECTED_GENE_IDX = 0;

  renderAllVisuals(true);
  syncCycleTimer();
}

function renderAllVisuals(animateNet = true) {
  if (!LAST_TRACE) return;
  renderTrioStrip(LAST_TRACE);
  renderPassSummaryAndRawDrawer(LAST_TRACE);
  renderNeuralStage(animateNet);
  renderDecisionEngine(LAST_TRACE);
  renderDiscoveryBoardAndDecision2(LAST_TRACE);
  renderRadar(LAST_TRACE);
  renderWaterfall(LAST_TRACE);
}

function renderTrioStrip(d) {
  const mount = document.getElementById("trio-strip");
  if (!mount) return;
  const ct = d.control_trio || {};
  const isTreg = d.compartment === "cd4_treg";
  const neg = ct.negative_control || {title: "Broad Steroid Control", up_count: 0, down_count: 0, generated_token_count: 0};
  const pos = ct.positive_control || {title: isTreg ? "IL-2 Treg Maintenance" : "Untreated CRS Storm", up_count: 0, down_count: 0, generated_token_count: 0};
  const g = d.gpu_run_telemetry || {};
  const negActive = LIVE_STREAMING && ACTIVE_GPU_ARM === "negative_control";
  const posActive = LIVE_STREAMING && ACTIVE_GPU_ARM === "positive_control";
  const candActive = LIVE_STREAMING && ACTIVE_GPU_ARM === "candidate";

  const negKey = neg.run_key || (isTreg ? "treg_dexamethasone_storm" : "crs_dexamethasone_mono");
  const posKey = pos.run_key || (isTreg ? "treg_il2_pos_ctrl" : "crs_storm_untreated_mono");
  const cleanCur = String(d.run_key || "").replace(/^live_/, "");
  const candNote = cleanCur === posKey ? " (Inspecting Reference Arm)" : (cleanCur === negKey ? " (Inspecting Steroid Arm)" : "");
  const arm2Role = isTreg ? "Arm 2 &middot; Lineage Positive Ctrl" : "Arm 2 &middot; Untreated Storm Ctrl";

  mount.innerHTML = `
    <div class="trio-arm neg ${negActive ? 'active-gpu' : ''}" ${molTipAttrs(negKey, neg.title)}>
      <div class="ta-role">Arm 1 &middot; Broad Steroid Ctrl ${negActive ? '(Streaming...)' : ''}</div>
      <div class="ta-name">${esc(neg.title)}</div>
      <div class="ta-meta">+${neg.up_count || 0} up &middot; -${neg.down_count || 0} down &middot; ${(neg.generated_token_count || 0).toLocaleString()} tokens</div>
    </div>
    <div class="trio-arm pos ${posActive ? 'active-gpu' : ''}" ${molTipAttrs(posKey, pos.title)}>
      <div class="ta-role">${arm2Role} ${posActive ? '(Streaming...)' : ''}</div>
      <div class="ta-name">${esc(pos.title)}</div>
      <div class="ta-meta">+${pos.up_count || 0} up &middot; -${pos.down_count || 0} down &middot; ${(pos.generated_token_count || 0).toLocaleString()} tokens</div>
    </div>
    <div class="trio-arm cand ${candActive ? 'active-gpu' : ''}" ${molTipAttrs(d.run_key, d.title)}>
      <div class="ta-role">Arm 3 &middot; Selected Intervention${candNote} ${candActive ? '(Streaming...)' : ''}</div>
      <div class="ta-name">${esc(d.title)}</div>
      <div class="ta-meta">+${d.residual.up_count} up &middot; -${d.residual.down_count} down &middot; ${(g.generated_token_count || 0).toLocaleString()} tokens</div>
    </div>
  `;
}

function renderPassSummaryAndRawDrawer(d) {
  const g = d.gpu_run_telemetry || {};
  const p = d.prompt || {};
  const r = d.residual || {};
  const isTreg = d.compartment === "cd4_treg";
  const cellName = isTreg ? "Zero-Shot Donor1 FOXP3+ Tregs" : "Donor4 CD14+ Monocytes";
  const activeTitle = (LIVE_STREAMING && LIVE_ARM_STATS && LIVE_ARM_STATS.title) ? LIVE_ARM_STATS.title : d.title;
  const activeUp = (LIVE_STREAMING && LIVE_ARM_STATS) ? LIVE_ARM_STATS.up_count : (r.up_count || 0);
  const activeDn = (LIVE_STREAMING && LIVE_ARM_STATS) ? LIVE_ARM_STATS.down_count : (r.down_count || 0);
  const activeToks = (LIVE_STREAMING && LIVE_ARM_STATS) ? LIVE_ARM_STATS.generated_tokens : (g.generated_token_count || 0);
  const activePromptToks = (LIVE_STREAMING && LIVE_ARM_STATS && LIVE_ARM_STATS.prompt_token_count)
    ? LIVE_ARM_STATS.prompt_token_count
    : (g.prompt_token_count || 0);

  document.getElementById("p1-title").textContent = `${cellName} + ${activeTitle} → Ranked Gene Shifts`;
  document.getElementById("p1-stat").textContent = `+${activeUp} up / -${activeDn} down`;
  document.getElementById("p1-desc").textContent =
    `Input prompt (${activePromptToks.toLocaleString()} tokens, ${(p.total_positive_genes || 0).toLocaleString()} active donor baseline genes) → 4B Gemma LLM emitted ${activeToks.toLocaleString()} tokens on ${g.device_name || 'NVIDIA L4'}.`;
  document.getElementById("p2-stat").textContent = `${(d.decoder_gene_count || 0).toLocaleString()} LFCs decoded`;

  if (LIVE_STREAMING && !document.getElementById("raw-drawer").classList.contains("open")) {
    return;
  }

  const cm = d.parse_control_cell_meta || {};
  const lineageObj = cm.lineage_markers_log1p || null;
  const topBase = lineageObj
    ? Object.entries(lineageObj).map(([gene, val]) =>
        `<span class="mg pos" ${geneTipAttrs(gene)}>${esc(gene)} ${Number(val).toFixed(2)}</span>`
      ).join("")
    : (cm.top15_genes || []).slice(0, 8).map(x =>
        `<span class="mg pos" ${geneTipAttrs(x.gene)}>${esc(x.gene)} ${Number(x.log1p_expr).toFixed(2)}</span>`
      ).join("");
  const rawPrev = (LIVE_STREAMING && LIVE_ARM_STATS && LIVE_ARM_STATS.raw_preview) ? LIVE_ARM_STATS.raw_preview : (r.raw_preview || "");
  document.getElementById("raw-drawer").innerHTML = `
    <div class="prompt-blocks">
      <div class="pblk">
        <b>Baseline Donor Cell Markers (${esc(d.cell_identifier)})</b>
        <div class="mini-genes" style="margin-top:6px;">${topBase || esc((p.source_top15 || []).slice(0, 8).join(" "))}</div>
      </div>
      <div class="pblk">
        <b>Combinatorial Perturbation Prompt</b>
        <code>${esc((p.perturbation_block || "").slice(0, 160))}${(p.perturbation_block || "").length > 160 ? "..." : ""}</code>
      </div>
      <div class="pblk">
        <b>Pass 1 Raw Token Stream Preview</b>
        <code>${esc(rawPrev.slice(0, 150))}...</code>
      </div>
    </div>
    <pre class="raw-box">${esc(p.wire_preview_head || "")}\n\n... [1,000 Source + 1,000 Mean Global gene tokens] ...\n\n${esc(p.wire_preview_tail || "")}</pre>
  `;
}

function renderChipsOnly(d) {
  const shown = (d.decoder_traces || []).slice(0, 16);
  const chipsEl = document.getElementById("mlp-chips");
  if (!chipsEl) return;
  const activeSym = (LIVE_STREAMING && SHOWCASED_TRACE) ? SHOWCASED_TRACE.gene_symbol : (shown[SELECTED_GENE_IDX] && shown[SELECTED_GENE_IDX].gene_symbol);
  chipsEl.innerHTML = shown.map((t, i) => {
    const up = t.is_up > 0.5;
    const isSel = activeSym ? (t.gene_symbol === activeSym) : (i === SELECTED_GENE_IDX);
    return `<span class="gchip ${up?'up':'dn'} ${isSel?'sel':''}" data-gidx="${i}" ${geneTipAttrs(t.gene_symbol, t.predicted_lfc)}>${up?'+':'-'}${esc(t.gene_symbol)}</span>`;
  }).join("");

  chipsEl.querySelectorAll("[data-gidx]").forEach(el => {
    el.addEventListener("click", () => {
      AUTO_CYCLE = false;
      syncCycleButton();
      syncCycleTimer();
      cancelPendingWaveHold();
      SELECTED_GENE_IDX = Number(el.dataset.gidx);
      SHOWCASED_TRACE = shown[SELECTED_GENE_IDX] || null;
      renderNeuralStage(true, true);
    });
  });
}

function renderNeuralStage(animateNet = true, forceManual = false) {
  if (!LAST_TRACE) return;
  const d = LAST_TRACE;
  document.getElementById("sb-title").textContent =
    `ExpressionDecoder (${d.decoder_key}/model.safetensors · 13 Inputs → 96 ReLU Neurons → LFC)`;
  syncCycleButton();

  const shown = (d.decoder_traces || []).slice(0, 16);
  const curT = (LIVE_STREAMING && SHOWCASED_TRACE && !forceManual)
    ? SHOWCASED_TRACE
    : shown[SELECTED_GENE_IDX];

  renderChipsOnly(d);

  const explainEl = document.getElementById("gene-explain");
  if (curT) {
    const up = curT.is_up > 0.5;
    const countsSrc = (LIVE_STREAMING && SHOWCASED_COUNTS)
      ? SHOWCASED_COUNTS
      : {up_count: d.residual.up_count, down_count: d.residual.down_count};
    const totDir = Math.max(curT.rank_zero_based + 1, up ? (countsSrc.up_count || 0) : (countsSrc.down_count || 0));
    const totAct = curT.hidden_l1_active + curT.hidden_l2_active + curT.hidden_l3_active;
    const dirWord = curT.predicted_lfc >= 0 ? "rises" : "drops";
    explainEl.innerHTML =
      `Click any gene chip below or hit <b>Replay Neural Pass</b>: <b>${up?'+':'-'}${esc(curT.gene_symbol)}</b> (rank <b>#${curT.rank_zero_based + 1}</b> of ${totDir} ${up?'up':'down'} genes) fires <b>${totAct} of 96</b> ReLU neurons (crimson = +weight flux, steel = &minus;weight flux) &rarr; expression ${dirWord} <b>${curT.control_expr.toFixed(2)} &rarr; ${curT.predicted_expr.toFixed(2)}</b> (<b>${curT.predicted_lfc>=0?'+':''}${curT.predicted_lfc.toFixed(2)} LFC</b>).`;
  } else {
    explainEl.textContent = LIVE_STREAMING
      ? "Prefilling prompt on NVIDIA L4 cuda:0 — awaiting first residual gene token..."
      : "No residual gene shifts emitted — predicted expression equals baseline.";
  }

  renderNeuralNet(curT || null, animateNet);
}

/* PACED, FULL-WAVE SAFETENSORS MLP FORWARD CIRCUIT (ZERO MID-WAVE INTERRUPTION) */
function renderNeuralNet(t, animate = true) {
  if (NN_RAF) { cancelAnimationFrame(NN_RAF); NN_RAF = null; }
  if (NN_HOLD_TIMER) { clearTimeout(NN_HOLD_TIMER); NN_HOLD_TIMER = null; }
  NN_ANIMATING = false;

  const mount = document.getElementById("nn-svg");
  const hoverEl = document.getElementById("hover-readout");
  const waveStatusEl = document.getElementById("wave-status");
  if (!mount || !hoverEl) return;
  if (!t || !t.hidden_l1_post_relu || !t.hidden_l1_post_relu.length) {
    mount.innerHTML = `<div style="height:342px;display:flex;align-items:center;justify-content:center;color:var(--muted);">${LIVE_STREAMING ? 'Streaming tokens from NVIDIA L4 cuda:0...' : 'No residual tokens emitted — output equals baseline.'}</div>`;
    hoverEl.textContent = "";
    if (waveStatusEl) waveStatusEl.textContent = LIVE_STREAMING ? "Prefilling on L4 GPU..." : "Baseline (0 tokens)";
    return;
  }

  const W = 940, H = 342;
  const inPos = Array.from({length: 13}, (_, i) => ({x: 96, y: 40 + i * 23.4}));
  const spinePos = cx => Array.from({length: 32}, (_, i) => ({x: cx, y: 34 + i * 9.3}));
  const l1Pos = spinePos(292), l2Pos = spinePos(488), l3Pos = spinePos(684);
  const outPort = {x: 786, y: 176};

  function buildBezierLayer(edges, srcArr, dstArr, maxFlux, stageIdx) {
    const trimmed = [...edges].slice(0, 14).reverse();
    return trimmed.map((e, idx) => {
      const s = srcArr[e[0]], d = dstArr[e[1]], flux = e[2];
      if (!s || !d) return "";
      const mag = Math.min(1, Math.abs(flux) / Math.max(0.05, maxFlux));
      const col = flux >= 0 ? "#ea3354" : "#8ca7d6";
      const sw = (0.85 + mag * 2.15).toFixed(2);
      const baseOp = (0.20 + mag * 0.72).toFixed(2);
      const mx = ((s.x + d.x) * 0.5).toFixed(1);
      const dPath = `M ${s.x} ${s.y} C ${mx} ${s.y}, ${mx} ${d.y}, ${d.x} ${d.y}`;
      const isTopImpulse = idx >= Math.max(0, trimmed.length - 8);
      return `<path class="bz-wire" data-wstage="${stageIdx}" data-op="${baseOp}" data-top="${isTopImpulse ? '1' : '0'}" data-col="${col}" d="${dPath}" fill="none" stroke="${col}" stroke-width="${sw}" stroke-linecap="round" pathLength="100" stroke-dasharray="100" stroke-dashoffset="${animate ? '100' : '0'}" opacity="${animate ? '0' : baseOp}"/>`;
    }).join("");
  }

  const m01 = Math.max(0.1, ...t.top_edges_bn_to_l1.map(e => Math.abs(e[2])));
  const m12 = Math.max(0.1, ...t.top_edges_l1_to_l2.map(e => Math.abs(e[2])));
  const m23 = Math.max(0.1, ...t.top_edges_l2_to_l3.map(e => Math.abs(e[2])));
  const m3o = Math.max(0.1, ...t.edges_l3_to_out.map(e => Math.abs(e[2])));

  const wires =
    buildBezierLayer(t.top_edges_bn_to_l1, inPos, l1Pos, m01, 0) +
    buildBezierLayer(t.top_edges_l1_to_l2, l1Pos, l2Pos, m12, 1) +
    buildBezierLayer(t.top_edges_l2_to_l3, l2Pos, l3Pos, m23, 2) +
    buildBezierLayer(t.edges_l3_to_out, l3Pos, [outPort], m3o, 3);

  const maxBn = Math.max(0.5, ...t.bn0_out.map(v => Math.abs(v)));
  const inSvg = inPos.map((p, i) => {
    const bnV = t.bn0_out[i];
    const mag = Math.min(1, Math.abs(bnV) / maxBn);
    const col = bnV >= 0 ? "#f7f3ec" : "#8ca7d6";
    const r = (2.5 + mag * 2.1).toFixed(1);
    const info = `in[${i}] ${INPUT_NAMES[i]} = ${t.raw_inputs[i]} -> BatchNorm ${bnV>=0?'+':''}${bnV.toFixed(4)}`;
    return `<text x="${p.x - 12}" y="${p.y + 4}" text-anchor="end" fill="#d6cfc3" font-size="11.5" font-family="monospace">${INPUT_NAMES[i]}</text>` +
           `<circle class="neuron-node" cx="${p.x}" cy="${p.y}" r="${r}" fill="${col}" stroke="#070709" stroke-width="1" data-info="${esc(info)}"/>`;
  }).join("");

  function hiddenSpineSvg(posArr, acts, tag, nStage) {
    const maxA = Math.max(0.25, ...acts);
    return posArr.map((p, i) => {
      const v = acts[i];
      const on = v > 0.0;
      const mag = on ? Math.min(1, v / maxA) : 0;
      const targetR = on ? (2.5 + mag * 2.4) : 1.5;
      const targetOp = on ? (0.50 + mag * 0.50) : 0.32;
      const fill = on ? (mag > 0.48 ? "#f7f3ec" : "#ea3354") : "#302d3a";
      return `<circle class="neuron-node h-node" data-nstage="${nStage}" data-on="${on ? '1' : '0'}" data-tr="${targetR.toFixed(2)}" data-top="${targetOp.toFixed(2)}" cx="${p.x}" cy="${p.y}" r="${(animate && on) ? '1.4' : targetR.toFixed(2)}" fill="${fill}" opacity="${(animate && on) ? '0.18' : targetOp.toFixed(2)}" data-info="${tag} neuron #${i} post-ReLU = ${v.toFixed(5)}"/>`;
    }).join("");
  }

  const isUp = t.is_up > 0.5;
  const accent = isUp ? "#ea3354" : "#8ca7d6";
  const geneLabel = `${isUp?'+':'-'}${t.gene_symbol}`;

  mount.innerHTML = `
    <svg id="mlp-stage-svg" viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <text id="hdr-in" x="96" y="18" text-anchor="middle" fill="#f7f3ec" font-size="12" font-weight="700" font-family="monospace">Inputs (13)</text>
      <text id="hdr-l1" x="292" y="18" text-anchor="middle" fill="#bcb4a7" font-size="12" font-weight="600" font-family="monospace">Layer 1 (${t.hidden_l1_active}/32)</text>
      <text id="hdr-l2" x="488" y="18" text-anchor="middle" fill="#bcb4a7" font-size="12" font-weight="600" font-family="monospace">Layer 2 (${t.hidden_l2_active}/32)</text>
      <text id="hdr-l3" x="684" y="18" text-anchor="middle" fill="#bcb4a7" font-size="12" font-weight="600" font-family="monospace">Layer 3 (${t.hidden_l3_active}/32)</text>
      <text id="hdr-out" x="855" y="18" text-anchor="middle" fill="#bcb4a7" font-size="12" font-weight="600" font-family="monospace">Decoded Output</text>
      <line x1="292" y1="26" x2="292" y2="326" stroke="#23212c" stroke-width="1"/>
      <line x1="488" y1="26" x2="488" y2="326" stroke="#23212c" stroke-width="1"/>
      <line x1="684" y1="26" x2="684" y2="326" stroke="#23212c" stroke-width="1"/>
      <g id="wire-group">${wires}</g>
      <g id="impulse-group"></g>
      ${inSvg}
      ${hiddenSpineSvg(l1Pos, t.hidden_l1_post_relu, "L1", 0)}
      ${hiddenSpineSvg(l2Pos, t.hidden_l2_post_relu, "L2", 1)}
      ${hiddenSpineSvg(l3Pos, t.hidden_l3_post_relu, "L3", 2)}
      <g id="out-card-group" opacity="${animate ? '0.25' : '1'}">
        <rect class="neuron-node" x="786" y="128" width="138" height="96" rx="6" fill="#15151b" stroke="${accent}" stroke-width="2"
              data-info="${geneLabel}: baseline ${t.baseline_expr.toFixed(3)} + shift ${t.bounded_residual_delta.toFixed(4)} = ${t.predicted_expr.toFixed(3)} (LFC ${t.predicted_lfc>=0?'+':''}${t.predicted_lfc.toFixed(4)})"/>
        <text x="855" y="152" text-anchor="middle" fill="#d6cfc3" font-size="12" font-weight="600" font-family="monospace">${esc(geneLabel)} #${t.rank_zero_based + 1}</text>
        <text id="out-delta-txt" x="855" y="181" text-anchor="middle" fill="#f7f3ec" font-size="18" font-weight="bold" font-family="monospace">${t.bounded_residual_delta>=0?'+':''}${t.bounded_residual_delta.toFixed(3)}</text>
        <text id="out-lfc-txt" x="855" y="206" text-anchor="middle" fill="#f7f3ec" font-size="12.5" font-weight="700" font-family="monospace">LFC ${t.predicted_lfc>=0?'+':''}${t.predicted_lfc.toFixed(2)}</text>
      </g>
    </svg>
  `;

  const defaultReadout = `Hover any neuron for safetensors value &middot; sum(Layer 3 &times; weight) + bias (${t.out_bias.toFixed(3)}) = pre-clamp ${t.raw_pre_clamp.toFixed(4)}`;
  hoverEl.innerHTML = defaultReadout;
  mount.querySelectorAll(".neuron-node").forEach(node => {
    node.addEventListener("mouseenter", () => { hoverEl.innerHTML = `<b>${esc(node.dataset.info)}</b>`; });
    node.addEventListener("mouseleave", () => { hoverEl.innerHTML = defaultReadout; });
  });

  if (!animate) {
    if (waveStatusEl) waveStatusEl.textContent = `Decoded ${geneLabel} = ${t.predicted_lfc>=0?'+':''}${t.predicted_lfc.toFixed(2)} LFC`;
    return;
  }

  const svgEl = document.getElementById("mlp-stage-svg");
  if (!svgEl) return;
  const wireEls = Array.from(svgEl.querySelectorAll(".bz-wire"));
  const nodeEls = Array.from(svgEl.querySelectorAll(".h-node[data-on='1']"));
  const impulseGroup = svgEl.querySelector("#impulse-group");
  const outGroup = svgEl.querySelector("#out-card-group");
  const outDeltaTxt = svgEl.querySelector("#out-delta-txt");
  const hdrs = [
    svgEl.querySelector("#hdr-l1"),
    svgEl.querySelector("#hdr-l2"),
    svgEl.querySelector("#hdr-l3"),
    svgEl.querySelector("#hdr-out")
  ];

  const impulseItems = [];
  wireEls.forEach(w => {
    if (w.dataset.top === "1") {
      const c = document.createElementNS("http://www.w3.org/2000/svg", "circle");
      c.setAttribute("r", "3.2");
      c.setAttribute("fill", "#f7f3ec");
      c.setAttribute("stroke", w.dataset.col || "#ea3354");
      c.setAttribute("stroke-width", "1.4");
      c.setAttribute("opacity", "0");
      impulseGroup.appendChild(c);
      impulseItems.push({wire: w, dot: c, len: w.getTotalLength(), stage: Number(w.dataset.wstage)});
    }
  });

  const durMs = LIVE_STREAMING ? 920 : 1980;
  const tStart = performance.now();
  NN_ANIMATING = true;
  const stageWindows = [
    [0.00, 0.34],
    [0.24, 0.58],
    [0.48, 0.82],
    [0.70, 1.00]
  ];
  const stageLabels = [
    `1/4 · BatchNorm Inputs → Layer 1 ReLU (${t.hidden_l1_active}/32 active)`,
    `2/4 · Layer 1 → Layer 2 ReLU (${t.hidden_l2_active}/32 active)`,
    `3/4 · Layer 2 → Layer 3 ReLU (${t.hidden_l3_active}/32 active)`,
    `4/4 · Summing Layer 3 × weights + bias → ${geneLabel}`
  ];

  function stepWave(now) {
    const u = Math.min(1, (now - tStart) / durMs);
    const activeSt = u < 0.28 ? 0 : (u < 0.52 ? 1 : (u < 0.75 ? 2 : 3));
    if (waveStatusEl && u < 1) waveStatusEl.textContent = stageLabels[activeSt];

    hdrs.forEach((h, idx) => {
      if (!h) return;
      if (idx === activeSt && u < 1) {
        h.setAttribute("fill", "#ff94a6");
        h.setAttribute("font-weight", "700");
      } else if (u >= stageWindows[idx][0] + 0.1) {
        h.setAttribute("fill", "#f7f3ec");
        h.setAttribute("font-weight", "700");
      } else {
        h.setAttribute("fill", "#bcb4a7");
        h.setAttribute("font-weight", "600");
      }
    });

    wireEls.forEach(w => {
      const st = Number(w.dataset.wstage);
      const [w0, w1] = stageWindows[st];
      const p = easeOutCubic((u - w0) / (w1 - w0));
      w.setAttribute("stroke-dashoffset", ((1 - p) * 100).toFixed(1));
      w.setAttribute("opacity", (Number(w.dataset.op) * p).toFixed(3));
    });

    impulseItems.forEach(it => {
      const [w0, w1] = stageWindows[it.stage];
      const rawP = (u - w0) / (w1 - w0);
      if (rawP <= 0 || rawP >= 1) {
        it.dot.setAttribute("opacity", "0");
      } else {
        const p = easeOutCubic(rawP);
        const pt = it.wire.getPointAtLength(p * it.len);
        it.dot.setAttribute("cx", pt.x.toFixed(1));
        it.dot.setAttribute("cy", pt.y.toFixed(1));
        it.dot.setAttribute("opacity", Math.sin(rawP * Math.PI).toFixed(2));
      }
    });

    nodeEls.forEach(nd => {
      const st = Number(nd.dataset.nstage);
      const [w0, w1] = stageWindows[st];
      const p = easeOutCubic((u - (w0 + 0.10)) / (w1 - w0));
      const tr = Number(nd.dataset.tr);
      const topOp = Number(nd.dataset.top);
      nd.setAttribute("r", (1.4 + (tr - 1.4) * p).toFixed(2));
      nd.setAttribute("opacity", (0.18 + (topOp - 0.18) * p).toFixed(2));
    });

    const outP = easeOutCubic((u - 0.70) / 0.30);
    if (outGroup) outGroup.setAttribute("opacity", (0.25 + 0.75 * outP).toFixed(2));
    if (outDeltaTxt) {
      const curVal = t.bounded_residual_delta * outP;
      outDeltaTxt.textContent = `${curVal >= 0 ? '+' : ''}${curVal.toFixed(3)}`;
    }

    if (u < 1) {
      NN_RAF = requestAnimationFrame(stepWave);
    } else {
      if (outDeltaTxt) {
        outDeltaTxt.textContent = `${t.bounded_residual_delta >= 0 ? '+' : ''}${t.bounded_residual_delta.toFixed(3)}`;
      }
      if (waveStatusEl) {
        waveStatusEl.textContent = `Decoded ${geneLabel} = ${t.predicted_lfc>=0?'+':''}${t.predicted_lfc.toFixed(2)} LFC`;
      }
      NN_RAF = null;
      if (LIVE_STREAMING) {
        NN_HOLD_TIMER = setTimeout(() => {
          NN_HOLD_TIMER = null;
          NN_ANIMATING = false;
          if (LIVE_STREAMING && PENDING_STREAM_TRACE) {
            SHOWCASED_TRACE = PENDING_STREAM_TRACE;
            SHOWCASED_COUNTS = PENDING_STREAM_COUNTS;
            PENDING_STREAM_TRACE = null;
            PENDING_STREAM_COUNTS = null;
            renderNeuralStage(true, false);
          }
        }, 220);
      } else {
        NN_ANIMATING = false;
      }
    }
  }
  NN_RAF = requestAnimationFrame(stepWave);
}

/* DISCOVERY RANKING LEADERBOARD & GEMINI DECISION 2 WHITE-SPACE EVIDENCE CARD */
function renderDiscoveryBoardAndDecision2(d) {
  const comp = d.compartment === "cd4_treg" ? "cd4_treg" : "monocytes";
  const board = (STATE && STATE.discovery_leaderboard && STATE.discovery_leaderboard[comp]) || [];
  const lbTitle = document.getElementById("lb-title");
  const lbMount = document.getElementById("lb-list");
  if (lbTitle) {
    lbTitle.textContent = comp === "cd4_treg"
      ? "Zero-Shot Treg Stabilizer Leaderboard (Treg − Storm LFC)"
      : "Monocyte CRS Uncoupler Leaderboard (ISG/HLA − Storm LFC)";
  }
  if (lbMount) {
    if (!board.length) {
      lbMount.innerHTML = `<div style="padding:18px;color:var(--muted);font-size:13.5px;">Awaiting discovery leaderboard runs...</div>`;
    } else {
      lbMount.innerHTML = board.map((row, idx) => {
        const isSel = row.run_key === d.run_key || `live_${row.run_key}` === d.run_key;
        const unc = Number(row.uncoupling_index || 0);
        const prot = Number(row.protective_lfc || 0);
        const stm = Number(row.storm_lfc || 0);
        const novBadge = row.is_control
          ? `<span class="ctrl-tag">CONTROL</span>`
          : (row.novelty_tier === "white_space_discovery"
            ? `<span class="ws-tag">WHITE-SPACE</span>`
            : `<span class="ctrl-tag">PARTIAL LIT</span>`);
        const uncCol = unc >= 0.15 ? "#f7f3ec" : (unc >= 0 ? "#e6be70" : "#8ca7d6");
        const protLbl = comp === "cd4_treg" ? "Treg" : "ISG";
        return `
          <div class="lb-row ${isSel ? 'sel' : ''}" data-lbrk="${esc(row.run_key)}" ${molTipAttrs(row.run_key, row.title)}>
            <div>
              <div class="lb-name">#${idx + 1} ${esc(row.title)}${novBadge}</div>
              <div class="lb-sub">${row.europepmc_hit_count || 0} PubMed hits &middot; +${row.up_count} / -${row.down_count} genes</div>
            </div>
            <div class="lb-metrics">${protLbl} ${prot>=0?'+':''}${prot.toFixed(2)}<br/>Storm ${stm>=0?'+':''}${stm.toFixed(2)}</div>
            <div class="lb-unc" style="color:${uncCol};">&Delta; ${unc>=0?'+':''}${unc.toFixed(2)} LFC</div>
          </div>
        `;
      }).join("");
      lbMount.querySelectorAll("[data-lbrk]").forEach(el => {
        el.addEventListener("click", () => {
          if (LIVE_STREAMING) stopLiveStream("Switched perturbation.");
          CURRENT_RUN = el.dataset.lbrk;
          renderRunButtons();
          loadRun(CURRENT_RUN);
        });
      });
    }
  }

  const d2Mount = document.getElementById("d2-box");
  if (!d2Mount) return;
  const nov = d.novelty_triage;
  if (!nov || !nov.decision2) {
    d2Mount.innerHTML = `
      <div class="d2-hyp">Custom live perturbation &mdash; compare its empirical Protective vs. Storm uncoupling score against the scored benchmarks in the leaderboard on the left.</div>
    `;
    return;
  }
  const d2 = nov.decision2;
  const tierMap = {
    white_space_discovery: ["White-Space Discovery", "bad"],
    indirect_or_partial: ["Indirect / Partial Literature", "mid"],
    established_benchmark: ["Established Benchmark", "good"]
  };
  const [tierLabel, tierCls] = tierMap[d2.novelty_choice] || [d2.novelty_choice || "Scored", "good"];
  const confPct = Math.round(Number(d2.novelty_confidence || 0) * 100);
  const matVal = Number(d2.evidence_maturity_expected_0_to_4 || 0).toFixed(2);
  const hits = Number(nov.europepmc_hit_count || 0);
  const papers = nov.top_papers || [];

  const papersHtml = papers.length
    ? `<div class="pmid-list">` + papers.map(p => `
        <a class="pmid-card" href="https://pubmed.ncbi.nlm.nih.gov/${encodeURIComponent(p.pmid)}/" target="_blank" rel="noopener noreferrer">
          <div class="pmid-top">PMID:${esc(p.pmid)} &middot; ${esc(p.journal)} (${esc(p.year)})</div>
          <div class="pmid-title">${esc(p.title)}</div>
        </a>
      `).join("") + `</div>`
    : `<div class="d2-stat" style="border-left:3px solid var(--crimson-hi);">
         <div class="d2-stat-lbl">Zero Direct PubMed Matches</div>
         <div style="font-size:13px;color:var(--ink-soft);margin-top:3px;">0 MEDLINE/PubMed abstracts test this exact intervention + multi-cytokine storm uncoupling axis in primary human immune cells.</div>
       </div>`;

  d2Mount.innerHTML = `
    <div style="display:flex;justify-content:space-between;align-items:center;flex-wrap:wrap;gap:8px;">
      <span class="pbadge ${tierCls}">${esc(tierLabel)} (${confPct}% conf)</span>
      <span style="font-family:var(--mono);font-size:12px;color:var(--muted);">${d2.latency_ms || '--'} ms &middot; ${d2.output_tokens || 0} output tokens</span>
    </div>
    <div class="d2-metrics">
      <div class="d2-stat">
        <div class="d2-stat-lbl">PubMed Hits</div>
        <div class="d2-stat-val">${hits.toLocaleString()}</div>
      </div>
      <div class="d2-stat">
        <div class="d2-stat-lbl">Human Evidence</div>
        <div class="d2-stat-val">${matVal} / 4.0</div>
      </div>
      <div class="d2-stat">
        <div class="d2-stat-lbl">P(Direct Test)</div>
        <div class="d2-stat-val">${(Number(d2.direct_human_test_prob || 0) * 100).toFixed(1)}%</div>
      </div>
    </div>
    <div class="d2-hyp">${esc(nov.hypothesis || "")}</div>
    ${papersHtml}
  `;
}

/* OVERLAP-FREE 6-PROGRAM RADAR SVG WITH HIGH-CONTRAST LABELS */
function renderRadar(d) {
  const progs = d.bio_programs || [];
  const ct = d.control_trio || {};
  const negProgs = (ct.negative_control && ct.negative_control.bio_programs) || [];
  const posProgs = (ct.positive_control && ct.positive_control.bio_programs) || [];
  const mount = document.getElementById("radar-svg");
  const genesEl = document.getElementById("radar-axis-genes");
  const lblEl = document.getElementById("radar-sel-lbl");
  if (!progs.length || !mount) return;

  const isTreg = d.compartment === "cd4_treg";
  const legPos = document.getElementById("leg-pos-lbl");
  const legNeg = document.getElementById("leg-neg-lbl");
  if (legPos) legPos.textContent = isTreg ? "IL-2 Pos Ctrl" : "Untreated Storm";
  if (legNeg) legNeg.textContent = "Steroid Ctrl";

  const W = 560, H = 304;
  const cx = 280, cy = 152;
  const allVals = [
    ...progs.map(p => Math.abs(p.mean_lfc)),
    ...negProgs.map(p => Math.abs(p.mean_lfc)),
    ...posProgs.map(p => Math.abs(p.mean_lfc))
  ];
  const maxAbs = Math.max(0.55, ...allVals);
  const rMin = 22, rZero = 55, rMax = 92;
  const valToR = v => {
    if (v >= 0) return rZero + Math.min(1, v / maxAbs) * (rMax - rZero);
    return rZero - Math.min(1, Math.abs(v) / maxAbs) * (rZero - rMin);
  };

  const n = progs.length;
  const makePoly = arr => arr.map((p, i) => {
    const ang = -Math.PI / 2 + (i * 2 * Math.PI / n);
    const r = valToR(p.mean_lfc);
    return `${(cx + r * Math.cos(ang)).toFixed(1)},${(cy + r * Math.sin(ang)).toFixed(1)}`;
  }).join(" ");

  const pts = progs.map((p, i) => {
    const ang = -Math.PI / 2 + (i * 2 * Math.PI / n);
    const r = valToR(p.mean_lfc);
    const x = cx + r * Math.cos(ang);
    const y = cy + r * Math.sin(ang);
    const isVert = Math.abs(Math.cos(ang)) < 0.2;
    const padR = isVert ? (rMax + 28) : (rMax + 20);
    const lx = cx + padR * Math.cos(ang);
    const ly = cy + padR * Math.sin(ang) + (Math.sin(ang) < -0.8 ? -4 : (Math.sin(ang) > 0.8 ? 4 : 0));
    const edgeX = cx + rMax * Math.cos(ang);
    const edgeY = cy + rMax * Math.sin(ang);
    return {p, i, ang, x, y, lx, ly, edgeX, edgeY};
  });

  const candPoly = makePoly(progs);
  const negPoly = negProgs.length === n ? `<polygon points="${makePoly(negProgs)}" fill="none" stroke="#8ca7d6" stroke-width="1.8" stroke-dasharray="2 3"/>` : "";
  const posPoly = posProgs.length === n ? `<polygon points="${makePoly(posProgs)}" fill="rgba(247,243,236,0.05)" stroke="#f7f3ec" stroke-width="1.8" stroke-dasharray="5 3"/>` : "";

  const spokes = pts.map(pt =>
    `<line x1="${cx}" y1="${cy}" x2="${pt.edgeX.toFixed(1)}" y2="${pt.edgeY.toFixed(1)}" stroke="#2c2a35" stroke-width="1"/>`
  ).join("");

  const nodes = pts.map(pt => {
    const v = pt.p.mean_lfc;
    const valCol = v >= 0.04 ? "#f7f3ec" : (v <= -0.04 ? "#c4d6f5" : "#bcb4a7");
    const sel = pt.i === SELECTED_AXIS_IDX;
    const anchor = Math.abs(Math.cos(pt.ang)) < 0.2 ? "middle" : (Math.cos(pt.ang) > 0 ? "start" : "end");
    const axTip = AXIS_TIPS[pt.p.key] || [pt.p.label, "Biological gene program evaluated across decoded human immune genes."];
    return `
      <g class="radar-axis" data-aidx="${pt.i}" style="cursor:pointer;" data-tip-head="${esc(axTip[0])}" data-tip-body="${esc(axTip[1])}" data-tip-tone="neutral">
        <circle cx="${pt.x.toFixed(1)}" cy="${pt.y.toFixed(1)}" r="${sel ? 6 : 4.2}" fill="${sel ? '#f7f3ec' : '#ea3354'}" stroke="#070709" stroke-width="1.5"/>
        <text x="${pt.lx.toFixed(1)}" y="${(pt.ly - 3).toFixed(1)}" text-anchor="${anchor}" fill="${sel ? '#ffffff' : '#e5dfd4'}" font-size="12.5" font-weight="${sel ? '700' : '600'}">${esc(pt.p.label)}</text>
        <text x="${pt.lx.toFixed(1)}" y="${(pt.ly + 13).toFixed(1)}" text-anchor="${anchor}" fill="${valCol}" font-size="12" font-family="monospace" font-weight="700">${v >= 0 ? '+' : ''}${v.toFixed(2)} LFC</text>
      </g>
    `;
  }).join("");

  mount.innerHTML = `
    <svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <circle cx="${cx}" cy="${cy}" r="${rMax}" fill="none" stroke="#25232d" stroke-width="1"/>
      <circle cx="${cx}" cy="${cy}" r="${rZero}" fill="none" stroke="#625c70" stroke-width="1.4" stroke-dasharray="4 3"/>
      <circle cx="${cx}" cy="${cy}" r="${rMin}" fill="none" stroke="#25232d" stroke-width="1"/>
      ${spokes}
      ${negPoly}
      ${posPoly}
      <polygon points="${candPoly}" fill="rgba(234,51,84,0.18)" stroke="#ea3354" stroke-width="2.3"/>
      ${nodes}
    </svg>
  `;

  mount.querySelectorAll(".radar-axis").forEach(el => {
    el.addEventListener("click", () => {
      SELECTED_AXIS_IDX = Number(el.dataset.aidx);
      renderRadar(d);
    });
  });

  const activeAxis = progs[SELECTED_AXIS_IDX] || progs[0];
  const posAx = posProgs[SELECTED_AXIS_IDX];
  const negAx = negProgs[SELECTED_AXIS_IDX];
  const fmtS = v => `${v >= 0 ? '+' : ''}${Number(v).toFixed(2)}`;
  const refName = isTreg ? "IL-2 Ctrl" : "Untreated Storm";
  lblEl.textContent = `${activeAxis.label} — Selected ${fmtS(activeAxis.mean_lfc)} · ${refName} ${posAx ? fmtS(posAx.mean_lfc) : '--'} · Steroid Ctrl ${negAx ? fmtS(negAx.mean_lfc) : '--'} LFC`;
  genesEl.innerHTML = Object.entries(activeAxis.genes || {}).map(([g, v]) =>
    `<span class="mg ${v>=0?'pos':'neg'}" ${geneTipAttrs(g, v)}>${esc(g)} ${v>=0?'+':''}${Number(v).toFixed(2)}</span>`
  ).join("");
}

/* GLOBAL TOP-SHIFTED TRANSCRIPTOME WATERFALL SVG */
function renderWaterfall(d) {
  const ex = d.global_extremes || {rms_residual_shift: 0, top_up: [], top_down: []};
  document.getElementById("rms-lbl").textContent = `Global RMS ${Number(ex.rms_residual_shift || 0).toFixed(3)}`;
  const mount = document.getElementById("waterfall-svg");
  const rows = [
    ...(ex.top_up || []).slice(0, 6),
    ...(ex.top_down || []).slice(0, 6).reverse()
  ];
  if (!rows.length) {
    mount.innerHTML = `<div style="padding:40px;text-align:center;color:var(--muted);font-size:13.5px;">Awaiting gene shifts...</div>`;
    return;
  }

  const maxAbs = Math.max(0.4, ...rows.map(r => Math.abs(r.lfc)));
  const W = 460, rowH = 28, H = rows.length * rowH + 18;
  const midX = 232, maxBarW = 142;

  const barsSvg = rows.map((r, i) => {
    const y = 10 + i * rowH;
    const w = Math.max(3, (Math.abs(r.lfc) / maxAbs) * maxBarW);
    const up = r.lfc >= 0;
    const bx = up ? midX : (midX - w);
    const col = up ? "#ea3354" : "#8ca7d6";
    const txtCol = up ? "#f7f3ec" : "#c4d6f5";
    const valX = up ? (midX + w + 8) : (midX - w - 8);
    const anchor = up ? "start" : "end";
    const lblX = up ? (midX - 10) : (midX + 10);
    const lblAnchor = up ? "end" : "start";
    return `
      <g class="wf-row" ${geneTipAttrs(r.gene, r.lfc)}>
        <rect x="0" y="${y - 3}" width="${W}" height="22" fill="transparent"/>
        <rect x="${bx.toFixed(1)}" y="${y}" width="${w.toFixed(1)}" height="16" rx="2.5" fill="${col}" opacity="0.92"/>
        <text x="${lblX}" y="${y + 12.5}" text-anchor="${lblAnchor}" fill="#f7f3ec" font-size="12.5" font-family="monospace" font-weight="600">${esc(r.gene)}</text>
        <text x="${valX.toFixed(1)}" y="${y + 12.5}" text-anchor="${anchor}" fill="${txtCol}" font-size="12" font-family="monospace" font-weight="700">${r.lfc >= 0 ? '+' : ''}${r.lfc.toFixed(2)}</text>
      </g>
    `;
  }).join("");

  mount.innerHTML = `
    <svg viewBox="0 0 ${W} ${H}" width="100%" height="${H}">
      <line x1="${midX}" y1="4" x2="${midX}" y2="${H - 4}" stroke="#4b4759" stroke-width="1.2" stroke-dasharray="3 3"/>
      ${barsSvg}
    </svg>
  `;
}

/* STEROID-SPARING UNCOUPLER DECISION ENGINE (MONOCYTE CRS & ZERO-SHOT TREG) */
function renderDecisionEngine(d) {
  const sd = d.storm_discovery || {};
  const ct = d.control_trio || {};
  const negArm = ct.negative_control || {};
  const posArm = ct.positive_control || {};
  const negUnc = negArm.storm_uncoupling || {protective_lfc: 0, storm_lfc: 0, uncoupling_index: 0};
  const posUnc = posArm.storm_uncoupling || {protective_lfc: 0, storm_lfc: 0, uncoupling_index: 0};
  const untUnc = sd.untreated_storm_reference || posUnc;

  const isTreg = d.compartment === "cd4_treg";
  const candProt = Number(sd.protective_lfc || 0);
  const candStorm = Number(sd.storm_lfc || 0);
  const candDelta = Number(sd.uncoupling_index || (candProt - candStorm));

  let cfg = null;
  if (isTreg) {
    const steroidProt = Number(negUnc.protective_lfc || 0);
    const il2Prot = Number(posUnc.protective_lfc || 0);
    const untProt = Number(untUnc.protective_lfc || 0);
    const untStorm = Number(untUnc.storm_lfc || 0);

    const protFloor = -0.05;
    const passProt = candProt >= protFloor;
    const passStorm = candStorm <= Math.max(0.11, untStorm - 0.08);
    const tier = (passProt && passStorm) ? "pass" : ((passProt || passStorm) ? "warn" : "fail");
    const qcOk = (il2Prot - steroidProt) >= 0.40;

    cfg = {
      negLbl: "Steroid + Storm",
      posLbl: "IL-2 Pos Ctrl",
      g1Title: "Check 1 · STAT5, MHC-I & Antiviral Treg Homeostasis",
      g1Val: candProt, g1Pos: il2Prot, g1Neg: steroidProt, g1Thr: protFloor, g1Pass: passProt,
      g1Badge: `${passProt ? 'Preserved' : 'Collapsed'} · ${candProt>=0?'+':''}${candProt.toFixed(2)} LFC`,
      g1Rule: `Spares Treg STAT5/MHC-I/ISG homeostasis (CISH, SOCS2, TCF7, HLA-C, XAF1, ISG15, MX1) from Storm (${untProt.toFixed(2)}) and Steroid (${steroidProt.toFixed(2)}) collapse.`,
      g1Genes: sd.protective_genes || {},
      g2Title: "Check 2 · Storm Dysfunction & Anergy Restraint",
      g2Val: candStorm, g2Pos: Number(posUnc.storm_lfc || 0), g2Neg: Number(negUnc.storm_lfc || 0), g2Pass: passStorm,
      g2Badge: `${passStorm ? 'Restrained' : 'Dysregulated'} · ${candStorm>=0?'+':''}${candStorm.toFixed(2)} LFC`,
      g2Rule: `Blocks IL-6 + IL-23 inflammatory dysfunction & steroid anergy (RGS1, GBP5, IFITM1, TOB1; Untreated Storm = +${untStorm.toFixed(2)} LFC).`,
      g2Genes: sd.storm_genes || {},
      qcOk,
      tier,
      headline: tier === "pass"
        ? `Zero-Shot Treg Stabilizer — Rescues Treg Homeostasis & Blocks Storm Drift (Δ ${candDelta>=0?'+':''}${candDelta.toFixed(2)} LFC)`
        : (tier === "warn"
          ? `Partial Modulation — Incomplete Protection Under Zero-Shot IL-6 + IL-23 Storm`
          : `Treg Collapse / Hyper-Dysfunction — Fails Homeostasis Under IL-6 + IL-23 Storm`),
      pill: tier === "pass" ? "Pass · Zero-Shot Treg Hit" : (tier === "warn" ? "Partial Trade-Off" : "Reject · Treg Collapse"),
      result: `Treg Homeostasis/ISGs reach <b>${candProt>=0?'+':''}${candProt.toFixed(2)} LFC</b> (vs. IL-2 Positive Ctrl <b>+${il2Prot.toFixed(2)}</b>, Untreated Storm <b>${untProt.toFixed(2)}</b>, Steroid+Storm <b>${steroidProt.toFixed(2)}</b>), while Storm Dysfunction is <b>${candStorm>=0?'+':''}${candStorm.toFixed(2)} LFC</b>.`,
      sig: tier === "pass"
        ? `In 100% held-out primary human <b>FOXP3+ Treg</b> cells under unseen <b>IL-6 + IL-23</b> storm, rescues <b>HLA-C/XAF1/ISG</b> stability by <b>+${(candProt - steroidProt).toFixed(2)} LFC</b> over Dexamethasone while suppressing <b>RGS1</b> dysfunction.`
        : `Demonstrates severe Treg vulnerability: Dexamethasone collapses antiviral ISGs (<b>${steroidProt.toFixed(2)} LFC</b>) and <b>PTPN2</b> knockdown hyper-amplifies <b>RGS1/GBP5</b> storm dysfunction.`
    };
  } else {
    const steroidProt = Number(negUnc.protective_lfc || 0);
    const stormProt = Number(posUnc.protective_lfc || 0);
    const steroidStorm = Number(negUnc.storm_lfc || 0);
    const untStorm = Number(posUnc.storm_lfc || 0);

    const protFloor = 0.08;
    const stormCeil = 0.20;
    const passProt = candProt >= protFloor;
    const passStorm = candStorm <= stormCeil;
    const tier = (passProt && passStorm) ? "pass" : ((passProt || passStorm) ? "warn" : "fail");
    const qcOk = (stormProt - steroidProt) >= 0.15 && untStorm >= 0.50;

    cfg = {
      negLbl: "Steroid + Storm",
      posLbl: "Untreated Storm",
      g1Title: "Check 1 · Antiviral ISG & HLA-I Sparing (vs. Steroid)",
      g1Val: candProt, g1Pos: stormProt, g1Neg: steroidProt, g1Thr: protFloor, g1Pass: passProt,
      g1Badge: `${passProt ? 'Spared' : 'Collapsed'} · ${candProt>=0?'+':''}${candProt.toFixed(2)} LFC`,
      g1Rule: `Preserves antiviral ISGs & MHC Class I (IFI27, IFIT1, IFIT3, MX1, ISG15, HLA-A, TAP1) above +0.08 LFC (Dexamethasone collapses HLA-A & IFI27 to ${steroidProt.toFixed(2)} LFC).`,
      g1Genes: sd.protective_genes || {},
      g2Title: "Check 2 · CRS Vascular-Shock & MAS Storm Suppression",
      g2Val: candStorm, g2Pos: untStorm, g2Neg: steroidStorm, g2Pass: passStorm,
      g2Badge: `${passStorm ? 'Blunted' : 'Uncontrolled'} · ${candStorm>=0?'+':''}${candStorm.toFixed(2)} LFC`,
      g2Rule: `Silences synergistic CRS shock & MAS effectors (EDN1, IL18, CLEC5A, CCL5, C1QC, TRAF1, BCL2A1) below +0.20 LFC (Untreated Storm = +${untStorm.toFixed(2)} LFC).`,
      g2Genes: sd.storm_genes || {},
      qcOk,
      tier,
      headline: tier === "pass"
        ? `Selective Steroid-Sparing Uncoupler — Silences CRS Shock While Sparing ISGs & HLA-I (Δ ${candDelta>=0?'+':''}${candDelta.toFixed(2)} LFC)`
        : (!passProt && passStorm
          ? `Partial Uncoupler — Blunts CRS Storm Effectors with Modest Antiviral Shift`
          : (passProt && !passStorm
            ? `Uncontrolled CRS Storm — Antiviral ISGs Active, Vascular/MAS Storm Remains High`
            : `Steroid Failure Mode — Leaves EDN1/TRAF1 Storm Active While Collapsing HLA-A & IFI27`)),
      pill: tier === "pass" ? "Pass · Selective Uncoupler" : (passStorm ? "Partial Uncoupler" : "Reject · Storm Active"),
      result: `Antiviral &amp; HLA-I defense reaches <b>${candProt>=0?'+':''}${candProt.toFixed(2)} LFC</b> (vs. Dexamethasone+Storm <b>${steroidProt>=0?'+':''}${steroidProt.toFixed(2)}</b>), while CRS Vascular/MAS Storm drops from <b>+${untStorm.toFixed(2)}</b> (Untreated) to <b>${candStorm>=0?'+':''}${candStorm.toFixed(2)} LFC</b>.`,
      sig: tier === "pass"
        ? `Extinguishes <b>IL18</b>, <b>CLEC5A</b>, <b>CCL5</b>, <b>C1QC</b>, and blunts <b>EDN1</b> vascular shock under triple <b>IFN-&gamma; + TNF-&alpha; + IL-1&beta;</b> storm without Dexamethasone&rsquo;s <b>HLA-A (-0.65)</b> and <b>IFI27 (-0.82)</b> collapse.`
        : `Highlights why broad steroids fail in refractory CAR-T CRS: Dexamethasone collapses <b>HLA-A</b> &amp; <b>IFI27</b> yet fails to silence <b>EDN1 (+1.99)</b> or <b>TRAF1 (+1.56)</b>, whereas Ruxolitinib leaves <b>CLEC5A (+1.31)</b> high.`
    };
  }

  const renderTriTrack = (mountId, negV, posV, candV, thrV, showThr, negLbl, posLbl) => {
    const vals = [0, negV, posV, candV];
    if (showThr) vals.push(thrV);
    const minV = Math.min(-0.35, ...vals) - 0.08;
    const maxV = Math.max(0.35, ...vals) + 0.08;
    const pct = v => Math.min(100, Math.max(0.5, ((v - minV) / (maxV - minV)) * 100));
    const zPct = pct(0.0);
    const thrPct = pct(thrV);
    const container = document.getElementById(mountId);
    if (!container) return;

    const specs = [
      {cls: "neg", lbl: negLbl, val: negV, barCol: "#8ca7d6", txtCol: "#c4d6f5"},
      {cls: "pos", lbl: posLbl, val: posV, barCol: "#f7f3ec", txtCol: "#f7f3ec"},
      {cls: "cand", lbl: "Selected Run", val: candV, barCol: "#ea3354", txtCol: "#f7f3ec"}
    ];

    let rowEls = container.querySelectorAll(".tri-row");
    if (rowEls.length !== 3) {
      container.innerHTML = specs.map(sp => `
        <div class="tri-row">
          <span class="tri-lbl ${sp.cls}"></span>
          <div class="mini-track">
            <div class="zero-tick"></div>
            <div class="safety-line" style="display:none;"></div>
            <div class="fill"></div>
          </div>
          <span class="tri-val"></span>
        </div>
      `).join("");
      rowEls = container.querySelectorAll(".tri-row");
    }

    specs.forEach((sp, idx) => {
      const row = rowEls[idx];
      if (!row) return;
      const vp = pct(sp.val);
      const l = Math.min(zPct, vp);
      const w = Math.max(1.4, Math.abs(vp - zPct));
      row.querySelector(".tri-lbl").textContent = sp.lbl;
      row.querySelector(".zero-tick").style.left = `${zPct}%`;
      const sl = row.querySelector(".safety-line");
      if (showThr) {
        sl.style.display = "block";
        sl.style.left = `${thrPct}%`;
      } else {
        sl.style.display = "none";
      }
      const fl = row.querySelector(".fill");
      fl.style.left = `${l}%`;
      fl.style.width = `${w}%`;
      fl.style.background = sp.barCol;
      const tv = row.querySelector(".tri-val");
      tv.style.color = sp.txtCol;
      tv.textContent = `${sp.val >= 0 ? '+' : ''}${sp.val.toFixed(2)}`;
    });
  };

  document.getElementById("g1-title").textContent = cfg.g1Title;
  document.getElementById("g1-rule").textContent = cfg.g1Rule;
  const b1 = document.getElementById("g1-badge");
  b1.textContent = cfg.g1Badge;
  b1.className = "pbadge " + (cfg.g1Pass ? "good" : "bad");
  document.getElementById("g1-card").className = "gcard " + (cfg.g1Pass ? "pass" : "fail");
  renderTriTrack("g1-tri", cfg.g1Neg, cfg.g1Pos, cfg.g1Val, cfg.g1Thr, true, cfg.negLbl, cfg.posLbl);

  document.getElementById("g2-title").textContent = cfg.g2Title;
  document.getElementById("g2-rule").textContent = cfg.g2Rule;
  const b2 = document.getElementById("g2-badge");
  b2.textContent = cfg.g2Badge;
  b2.className = "pbadge " + (cfg.g2Pass ? "good" : "mid");
  document.getElementById("g2-card").className = "gcard " + (cfg.g2Pass ? "pass" : "warn");
  renderTriTrack("g2-tri", cfg.g2Neg, cfg.g2Pos, cfg.g2Val, 0.0, false, cfg.negLbl, cfg.posLbl);

  document.getElementById("g1-genes").innerHTML = Object.entries(cfg.g1Genes).slice(0, 7).map(([g, v]) =>
    `<span class="mg ${v>=0?'pos':'neg'}" ${geneTipAttrs(g, v)}>${esc(g)} ${v>=0?'+':''}${Number(v).toFixed(2)}</span>`
  ).join("");
  document.getElementById("g2-genes").innerHTML = Object.entries(cfg.g2Genes).slice(0, 7).map(([g, v]) =>
    `<span class="mg ${v>=0?'pos':'neg'}" ${geneTipAttrs(g, v)}>${esc(g)} ${v>=0?'+':''}${Number(v).toFixed(2)}</span>`
  ).join("");

  const vCard = document.getElementById("verdict-card");
  const vPill = document.getElementById("verdict-pill");
  const qcPill = document.getElementById("qc-pill");
  vCard.className = "verdict-banner " + cfg.tier;
  document.getElementById("verdict-headline").textContent = cfg.headline;
  vPill.className = "pbadge " + (cfg.tier === "pass" ? "good" : (cfg.tier === "warn" ? "mid" : "bad"));
  vPill.textContent = cfg.pill;
  qcPill.className = "pbadge " + (cfg.qcOk ? "good" : "mid");
  qcPill.textContent = cfg.qcOk ? "Controls Valid · Arms Separated" : "Controls Active";
  document.getElementById("verdict-result").innerHTML = cfg.result;
  document.getElementById("verdict-sig").innerHTML = cfg.sig;
}

init();
</script>
</body>
</html>
"""


def make_handler(engine: TelemetryEngine) -> type[BaseHTTPRequestHandler]:
    class CorkTelemetryHandler(BaseHTTPRequestHandler):
        def log_message(self, fmt: str, *args: object) -> None:
            return

        def _send_json(self, obj: object, status_code: int = HTTPStatus.OK) -> None:
            body = json.dumps(obj).encode("utf-8")
            self.send_response(status_code)
            self.send_header("Content-Type", "application/json; charset=utf-8")
            self.send_header("Cache-Control", "no-store")
            self.send_header("Content-Length", str(len(body)))
            self.end_headers()
            self.wfile.write(body)

        def do_GET(self) -> None:
            parsed = urllib.parse.urlparse(self.path)
            if parsed.path == "/":
                body = _UI_HTML.encode("utf-8")
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/html; charset=utf-8")
                self.send_header("Cache-Control", "no-store")
                self.send_header("Content-Length", str(len(body)))
                self.end_headers()
                self.wfile.write(body)
                return
            if parsed.path == "/healthz":
                self._send_json({"ok": True})
                return
            if parsed.path == "/api/state":
                self._send_json(engine.system_status())
                return
            if parsed.path == "/api/gpu_status":
                self._send_json(engine.gpu_live_status())
                return
            if parsed.path == "/api/ladder_sweep":
                qs = urllib.parse.parse_qs(parsed.query)
                dec_key = qs.get("decoder", ["tahoe"])[0]
                self._send_json(engine.run_ladder_sweep(dec_key))
                return
            if parsed.path == "/api/stream_live":
                if engine.live_streamer is None:
                    self._send_json(
                        {"error": "Live L4 GPU streaming requires the Cloud Run L4 GPU service."},
                        HTTPStatus.BAD_REQUEST,
                    )
                    return
                qs_raw = urllib.parse.parse_qs(parsed.query)
                flat_qs = {k: v[0] for k, v in qs_raw.items() if v}
                self.send_response(HTTPStatus.OK)
                self.send_header("Content-Type", "text/event-stream; charset=utf-8")
                self.send_header("Cache-Control", "no-cache, no-transform")
                self.send_header("Connection", "close")
                self.send_header("X-Accel-Buffering", "no")
                self.end_headers()
                stop_evt = threading.Event()
                try:
                    self.wfile.write((": " + (" " * 2048) + "\n\n").encode("utf-8"))
                    self.wfile.flush()
                    for evt in engine.live_streamer.stream_live_run(engine, flat_qs, stop_evt):
                        chunk = f"data: {json.dumps(evt)}\n\n".encode("utf-8")
                        self.wfile.write(chunk)
                        self.wfile.flush()
                except (BrokenPipeError, ConnectionResetError, OSError):
                    stop_evt.set()
                except Exception as exc:
                    stop_evt.set()
                    try:
                        err_chunk = f"data: {json.dumps({'type': 'error', 'error': str(exc)})}\n\n".encode("utf-8")
                        self.wfile.write(err_chunk)
                        self.wfile.flush()
                    except OSError:
                        pass
                finally:
                    stop_evt.set()
                return
            self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)

        def do_POST(self) -> None:
            parsed = urllib.parse.urlparse(self.path)
            if parsed.path == "/api/trace":
                length = int(self.headers.get("Content-Length", "0"))
                raw = self.rfile.read(length) if length > 0 else b"{}"
                try:
                    payload = json.loads(raw.decode("utf-8"))
                    out = engine.run_trace(payload)
                    self._send_json(out)
                except (ResidualParseError, ValueError, KeyError, FileNotFoundError) as exc:
                    self._send_json({"error": str(exc)}, HTTPStatus.BAD_REQUEST)
                return
            self._send_json({"error": "Not found"}, HTTPStatus.NOT_FOUND)

    return CorkTelemetryHandler


def create_server(
    host: str = "127.0.0.1",
    port: int = 8765,
    *,
    engine: TelemetryEngine | None = None,
) -> ThreadingHTTPServer:
    eng = engine or TelemetryEngine()
    handler_cls = make_handler(eng)
    return ThreadingHTTPServer((host, port), handler_cls)


def main() -> None:
    default_host = "0.0.0.0" if os.environ.get("PORT") else "127.0.0.1"
    default_port = int(os.environ.get("PORT", "8765"))
    parser = argparse.ArgumentParser(description="Launch Cork CellGemma Pipeline Map UI")
    parser.add_argument("--host", default=default_host)
    parser.add_argument("--port", type=int, default=default_port)
    parser.add_argument("--open-browser", action="store_true")
    args = parser.parse_args()

    srv = create_server(args.host, args.port)
    actual_port = srv.server_address[1]
    url = f"http://{args.host}:{actual_port}/"
    print(f"CORK // Pipeline Map UI listening at {url}", flush=True)
    if args.open_browser:
        webbrowser.open(url)
    try:
        srv.serve_forever()
    except KeyboardInterrupt:
        pass
    finally:
        srv.server_close()


if __name__ == "__main__":
    main()
