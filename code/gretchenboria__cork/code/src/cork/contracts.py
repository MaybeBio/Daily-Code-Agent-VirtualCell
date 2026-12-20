"""Typed immutable boundary contracts for the Cork M0b two-pass pipeline."""
from __future__ import annotations

from dataclasses import dataclass, field
from typing import Literal

PerturbationKind = Literal["small_molecule", "genetic", "cytokine", "combinatorial"]
GeneticDirection = Literal["knockdown", "activation"]


@dataclass(frozen=True)
class CellSentence:
    """Top-K positively expressed uppercase HGNC symbols ranked highest to lowest."""
    dataset_key: str
    cell_identifier: str
    ranked_genes: tuple[str, ...]
    total_positive_genes: int
    oov_count: int = 0

    def as_space_separated(self) -> str:
        return " ".join(self.ranked_genes)


@dataclass(frozen=True)
class SmallMoleculePerturbation:
    """Chemical perturbation specified by compound name, canonical SMILES, and micromolar dose."""
    drug_name: str
    canonical_smiles: str
    concentration_um: float
    rung_index: int | None = None
    mw_da: float | None = None

    @property
    def kind(self) -> PerturbationKind:
        return "small_molecule"


@dataclass(frozen=True)
class GeneticPerturbation:
    """CRISPRi knockdown or CRISPRa activation perturbation backed by a KG interactome entry."""
    hgnc_symbol: str
    direction: GeneticDirection
    is_genotype_proxy: bool = False
    genotype_proxy_label: str | None = None
    assumed_effect_note: str | None = None

    @property
    def kind(self) -> PerturbationKind:
        return "genetic"


@dataclass(frozen=True)
class CytokinePerturbation:
    """Cytokine ligand perturbation resolved through configs/cytokine_symbol_map.yaml."""
    display_label: str
    hgnc_symbols: tuple[str, ...]

    @property
    def kind(self) -> PerturbationKind:
        return "cytokine"


@dataclass(frozen=True)
class CombinatorialPerturbation:
    """Ordered composition of perturbations (e.g. genotype_proxy + provocation)."""
    components: tuple[
        SmallMoleculePerturbation | GeneticPerturbation | CytokinePerturbation,
        ...,
    ]

    @property
    def kind(self) -> PerturbationKind:
        return "combinatorial"


AnyPerturbation = (
    SmallMoleculePerturbation
    | GeneticPerturbation
    | CytokinePerturbation
    | CombinatorialPerturbation
)


@dataclass(frozen=True)
class PromptBundle:
    """Assembled and validated Gemma-4 wire prompt ready for the LM pass."""
    decoder_key: str
    cell_identifier: str
    perturbation_kind: PerturbationKind
    perturbation_block: str
    source_sentence: CellSentence
    mean_global_sentence: CellSentence
    raw_user_prompt: str
    wrapped_wire_prompt: str
    sha256_digest: str
    estimated_gene_native_tokens: int
    estimated_bpe_tokens_without_extension: int


@dataclass(frozen=True)
class ResidualPrediction:
    """Parsed signed residual gene sequence emitted by the LM pass."""
    raw_text: str
    up_genes: tuple[str, ...]
    down_genes: tuple[str, ...]
    dropped_unknown_genes: tuple[str, ...]
    duplicate_genes: tuple[str, ...]
    is_synthetic_fixture: bool = False


@dataclass(frozen=True)
class DecoderTraceSample:
    """Diagnostic snapshot of a single gene's exact 13-D inputs, 96 hidden ReLU activations, and real weight fluxes."""
    gene_symbol: str
    is_up: float
    rank_zero_based: int
    baseline_expr: float
    control_expr: float
    bn0_out: tuple[float, ...]
    hidden_l1_active: int
    hidden_l2_active: int
    hidden_l3_active: int
    raw_pre_clamp: float
    bounded_residual_delta: float
    predicted_expr: float
    predicted_lfc: float
    raw_inputs: tuple[float, ...] = ()
    hidden_l1_post_relu: tuple[float, ...] = ()
    hidden_l2_post_relu: tuple[float, ...] = ()
    hidden_l3_post_relu: tuple[float, ...] = ()
    top_edges_bn_to_l1: tuple[tuple[int, int, float], ...] = ()
    top_edges_l1_to_l2: tuple[tuple[int, int, float], ...] = ()
    top_edges_l2_to_l3: tuple[tuple[int, int, float], ...] = ()
    edges_l3_to_out: tuple[tuple[int, int, float], ...] = ()
    out_bias: float = 0.0


@dataclass(frozen=True)
class DecodedExpression:
    """Continuous expression and natural-log1p fold-change vectors produced by the decode pass."""
    decoder_key: str
    genes: tuple[str, ...]
    control_expr: tuple[float, ...]
    mean_shift_baseline: tuple[float, ...]
    predicted_expr: tuple[float, ...]
    predicted_lfc: tuple[float, ...]
    trace_samples: tuple[DecoderTraceSample, ...] = field(default_factory=tuple)
    is_synthetic_lm_fixture: bool = False


@dataclass(frozen=True)
class SeparationEvaluation:
    """Four-arm §8.2/§8.3 readout evaluation with frozen tau floor checks."""
    ifn_score: float
    humoral_score: float
    apc_score: float
    inflammasome_score: float
    separation_index_cellular: float
    separation_index_humoral: float
    separation_index_apc: float
    tau_cellular: float
    tau_humoral: float
    tau_apc: float
    passes_tau_cellular: bool
    passes_tau_humoral: bool
    passes_tau_apc: bool
    per_panel_gene_lfcs: dict[str, dict[str, float]]
    confound_banner: str
    disclaimer_banner: str
