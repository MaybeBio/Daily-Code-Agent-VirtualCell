"""Perturbation block renderers for small molecules, CRISPRi/a, cytokines, and combinations."""
from __future__ import annotations

from typing import Mapping

from cork.contracts import (
    AnyPerturbation,
    CombinatorialPerturbation,
    CytokinePerturbation,
    GeneticPerturbation,
    SmallMoleculePerturbation,
)
from cork.data.kg_sentences import KgSentenceIndex


class InvalidPerturbationError(ValueError):
    """Raised when a perturbation cannot be faithfully represented in CellGemma's input space."""


def format_concentration_um(concentration_um: float) -> str:
    if concentration_um <= 0.0:
        raise InvalidPerturbationError(f"Concentration must be positive, got {concentration_um}")
    formatted = f"{concentration_um:g}"
    return f"{formatted} uM"


def render_small_molecule(pert: SmallMoleculePerturbation) -> str:
    name = pert.drug_name.strip()
    smiles = pert.canonical_smiles.strip()
    if not name or not smiles:
        raise InvalidPerturbationError("SmallMoleculePerturbation requires non-empty drug_name and canonical_smiles")
    if "\n" in name or "\n" in smiles:
        raise InvalidPerturbationError("Newlines are forbidden inside drug_name or canonical_smiles")
    return (
        f"Drug name: {name}\n"
        f"Drug SMILES: {smiles}\n"
        f"Concentration: {format_concentration_um(pert.concentration_um)}"
    )


def render_genetic(pert: GeneticPerturbation, kg_index: KgSentenceIndex) -> str:
    sym = pert.hgnc_symbol.strip()
    # kg_index.get_sentence(sym) already begins with "{SYMBOL}\n{SYMBOL} functional ..."
    kg_block = kg_index.get_sentence(sym)
    prefix = "Gene knockdown" if pert.direction == "knockdown" else "Gene activation"
    return f"{prefix}: {kg_block}"


def resolve_cytokine_perturbation(
    display_label: str,
    cytokine_map: Mapping[str, tuple[str, ...] | None],
) -> CytokinePerturbation:
    if display_label not in cytokine_map:
        raise InvalidPerturbationError(
            f"Cytokine label {display_label!r} not registered in configs/cytokine_symbol_map.yaml"
        )
    syms = cytokine_map[display_label]
    if syms is None:
        raise InvalidPerturbationError(
            f"{display_label!r} is the unperturbed vehicle control and has no cytokine perturbation prompt"
        )
    return CytokinePerturbation(display_label=display_label, hgnc_symbols=syms)


def render_cytokine(pert: CytokinePerturbation, kg_index: KgSentenceIndex) -> str:
    if not pert.hgnc_symbols:
        raise InvalidPerturbationError("CytokinePerturbation requires at least one HGNC symbol")
    # Each kg_index entry already starts with "{SYMBOL}\n{SYMBOL} functional ...";
    # never prepend the symbol a second time.
    blocks = [kg_index.get_sentence(sym) for sym in pert.hgnc_symbols]
    return "\n".join(blocks)


def render_perturbation(pert: AnyPerturbation, kg_index: KgSentenceIndex) -> str:
    if isinstance(pert, SmallMoleculePerturbation):
        return render_small_molecule(pert)
    if isinstance(pert, GeneticPerturbation):
        return render_genetic(pert, kg_index)
    if isinstance(pert, CytokinePerturbation):
        return render_cytokine(pert, kg_index)
    if isinstance(pert, CombinatorialPerturbation):
        if len(pert.components) < 2:
            raise InvalidPerturbationError("CombinatorialPerturbation requires >= 2 components")
        return "\n".join(render_perturbation(c, kg_index) for c in pert.components)
    raise InvalidPerturbationError(f"Unsupported perturbation type: {type(pert)!r}")
