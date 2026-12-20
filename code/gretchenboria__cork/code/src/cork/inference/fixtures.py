"""Deterministic, explicitly badged CPU fixture residual streams for offline testing and UI inspection.

REPORTING-INTEGRITY RULE: Every prediction returned here sets `is_synthetic_fixture=True`
and is badged `[SYNTHETIC LM FIXTURE -> REAL PRETRAINED DECODER]` so a fixture trace can
never be mistaken for a live GPU CellGemma generation.
"""
from __future__ import annotations

from cork.contracts import (
    AnyPerturbation,
    CombinatorialPerturbation,
    CytokinePerturbation,
    GeneticPerturbation,
    SmallMoleculePerturbation,
)

# Deterministic biologically-grounded test streams for exercising the real pretrained
# ExpressionDecoder MLP and four-arm §8.3 separation scorer on CPU before GPU quota arrives.
SYNTHETIC_SCENARIO_STREAMS: dict[str, str] = {
    "m2_zero_residual_control": "",
    "adjuvant_provocation_reference": (
        "+IFIT1 +IL1B +ISG15 +IL6 +CXCL10 +CXCL8 +MX1 +TNF +RSAD2 +PTGS2 "
        "+OAS1 +S100A8 +CD86 +S100A9 +NLRC5 +CD40 +HLA-A +TNFSF13B +B2M +TAP1 "
        "+HLA-B +ICOSLG +PRDM1 +XBP1 +JCHAIN +CD163 -MYC -RPL13A"
    ),
    "m4c_pycard_knockdown_dissociation": (
        "+IFIT1 +ISG15 +CXCL10 +MX1 +RSAD2 +OAS1 +CD86 +NLRC5 +CD40 +HLA-A "
        "+B2M +TAP1 +HLA-B +TNFSF13B +ICOSLG +PRDM1 +XBP1 +JCHAIN +CD163 "
        "-PYCARD -IL1B -IL6 -PTGS2 -CXCL8 -S100A8 -S100A9 -TNF"
    ),
    "tier_a_nlrp3_gof_overreactor": (
        "+IL1B +CXCL8 +IL6 +S100A8 +S100A9 +PTGS2 +TNF +NLRP3 "
        "+IFIT1 +ISG15 +CXCL10 +MX1 +RSAD2 +OAS1 +CD86 +NLRC5 +CD40 +HLA-A +B2M +TAP1"
    ),
    "tier_b_sting1_hypomorph_contested": (
        "-STING1 -IFIT1 -ISG15 -MX1 -RSAD2 -OAS1 -CXCL10 -NLRC5 -IL1B -IL6 "
        "+CD40 +TNFSF13B +ICOSLG +JCHAIN -TNF -PTGS2"
    ),
    "dexamethasone_orthogonal_control": (
        "+FKBP5 +TSC22D3 -IL1B -IL6 -TNF -CXCL8 -CXCL10 -PTGS2 -IFIT1 -CD86"
    ),
}


def synthesize_fixture_residual_text(perturbation: AnyPerturbation) -> tuple[str, str]:
    """Return (scenario_name, signed_residual_stream) for deterministic CPU pipeline tracing."""
    if isinstance(perturbation, SmallMoleculePerturbation):
        low_name = perturbation.drug_name.lower()
        if "dexamethasone" in low_name:
            return "dexamethasone_orthogonal_control", SYNTHETIC_SCENARIO_STREAMS["dexamethasone_orthogonal_control"]
        if "sulforaphane" in low_name or "acetylcysteine" in low_name:
            return "cytoprotective_nrf2_control", "+HMOX1 +NQO1 +GCLC -IL1B -IL6 -PTGS2 -CXCL8 -S100A8"
        rung = perturbation.rung_index if perturbation.rung_index is not None else 1
        dose_boost = 1 if perturbation.concentration_um >= 1.0 else 0
        if rung == 0:
            return "oligo_rung0_deacetylated_lincs", "+HMOX1 -IL1B -CXCL8 -PTGS2"
        if rung == 1:
            return "oligo_rung1_glcnac_monomer", "+CD86 +HLA-A -CXCL8" if dose_boost else "+HLA-A"
        if rung == 2:
            return (
                "oligo_rung2_minimal_acetyl_ligand",
                "+IFIT1 +ISG15 +CXCL10 +CD86 +IL1B +CXCL8 +NLRC5 +CD40"
                if dose_boost
                else "+IFIT1 +CD86 +CXCL10",
            )
        if rung == 3:
            return (
                "oligo_rung3_627da_manifold_boundary",
                "+IFIT1 +IL1B +ISG15 +IL6 +CXCL10 +CXCL8 +MX1 +CD86 +NLRC5 +CD40 +TNF +PTGS2"
                if dose_boost
                else "+IFIT1 +ISG15 +IL1B +CXCL10",
            )
        # Pre-registered manifold-edge flattening hypothesis for n >= 4 (>600 Da)
        if rung == 4:
            return "oligo_rung4_831da_ood_attenuated", "+IFIT1 +CXCL8 +CD86" if dose_boost else "+IFIT1"
        if rung == 5:
            return "oligo_rung5_1034da_ood_near_null", "+CXCL8" if dose_boost else ""
        return "oligo_rung6_1237da_ood_collapse", ""

    if isinstance(perturbation, CytokinePerturbation):
        syms = set(perturbation.hgnc_symbols)
        if "IFNB1" in syms or "IFNA1" in syms:
            return (
                "cytokine_type1_ifn_preserve_anchor",
                "+IFIT1 +ISG15 +MX1 +RSAD2 +OAS1 +CXCL10 +CD86 +CD163 +HLA-A +HLA-B +B2M +TAP1 +NLRC5 +STAT1",
            )
        if "IL1B" in syms or "TNF" in syms:
            return (
                "cytokine_reactogenic_oppose_anchor",
                "+CXCL8 +IL6 +IL1B +PTGS2 +S100A8 +S100A9 +TNF +NFKB1 -CD163",
            )
        if "IL6" in syms:
            return (
                "cytokine_il6_deterministic_zeroshot_anchor",
                "+STAT1 +S100A8 +S100A9 +IL6 +PRDM1 +XBP1 +JCHAIN +CXCL8",
            )
        return (
            f"cytokine_{perturbation.display_label}",
            f"+{perturbation.hgnc_symbols[0]} +CD86 +HLA-A +STAT1 -MYC",
        )

    if isinstance(perturbation, GeneticPerturbation):
        sym = perturbation.hgnc_symbol
        if sym in ("PYCARD", "CARD8", "CASP1"):
            return "m4c_pycard_knockdown_dissociation", SYNTHETIC_SCENARIO_STREAMS["m4c_pycard_knockdown_dissociation"]
        if sym == "STING1":
            return "tier_b_sting1_hypomorph_contested", SYNTHETIC_SCENARIO_STREAMS["tier_b_sting1_hypomorph_contested"]
        if sym == "NLRP3" and perturbation.direction == "activation":
            return "tier_a_nlrp3_gof_overreactor", SYNTHETIC_SCENARIO_STREAMS["tier_a_nlrp3_gof_overreactor"]
        sign = "-" if perturbation.direction == "knockdown" else "+"
        return f"genetic_{perturbation.direction}_{sym}", f"{sign}{sym} +HLA-A +CD86 -MYC"

    if isinstance(perturbation, CombinatorialPerturbation):
        gen_syms = [
            (c.hgnc_symbol, c.direction)
            for c in perturbation.components
            if isinstance(c, GeneticPerturbation)
        ]
        for sym, direction in gen_syms:
            if sym in ("PYCARD", "CARD8", "CASP1") and direction == "knockdown":
                return "m4c_pycard_knockdown_dissociation", SYNTHETIC_SCENARIO_STREAMS["m4c_pycard_knockdown_dissociation"]
            if sym == "STING1" and direction == "knockdown":
                return "tier_b_sting1_hypomorph_contested", SYNTHETIC_SCENARIO_STREAMS["tier_b_sting1_hypomorph_contested"]
            if sym == "NLRP3" and direction == "activation":
                return "tier_a_nlrp3_gof_overreactor", SYNTHETIC_SCENARIO_STREAMS["tier_a_nlrp3_gof_overreactor"]
        return "combinatorial_provocation", SYNTHETIC_SCENARIO_STREAMS["adjuvant_provocation_reference"]

    return "adjuvant_provocation_reference", SYNTHETIC_SCENARIO_STREAMS["adjuvant_provocation_reference"]
