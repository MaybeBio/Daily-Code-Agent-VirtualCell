"""Unit tests for pre-registered causal human perturbation validation."""

from __future__ import annotations

from vitiligo.cellgemma.benchmark import IFN_JAK_MODULE
from vitiligo.models.follicular_score import MCSC_CORE_GENES, MEL_DIFF_GENES
from vitiligo.models.human_perturbation import (
    ALL_PERTURB_TRACKED_GENES,
    PerturbationSample,
    evaluate_human_perturbations,
)


def _mk_sample(
    series: str, sid: str, arm: str, donor: str | None, overrides: dict[str, float]
) -> PerturbationSample:
    tpm = dict.fromkeys(ALL_PERTURB_TRACKED_GENES, 10.0)
    tpm.update({"ACTB": 2000.0, "GAPDH": 2000.0, "RPLP0": 2000.0, "S1PR1": 40.0})
    tpm.update(overrides)
    return PerturbationSample(series=series, sample_id=sid, arm=arm, donor_id=donor, gene_tpm=tpm)


def test_evaluate_human_perturbations_mechanical_verdicts() -> None:
    explants: list[PerturbationSample] = []
    for rep in range(1, 5):
        jitter = rep * 0.5
        explants.append(
            _mk_sample(
                "GSE234070",
                f"U_NTC_{rep}",
                "siNTC_Unstimulated",
                f"rep_{rep}",
                {"JAK1": 100.0 + jitter, "JAK2": 50.0, "JAK3": 20.0, "TYK2": 30.0, "IL1B": 15.0},
            )
        )
        explants.append(
            _mk_sample(
                "GSE234070",
                f"U_3033_{rep}",
                "si3033_Unstimulated",
                f"rep_{rep}",
                {"JAK1": 15.0 + jitter, "JAK2": 48.0, "JAK3": 19.0, "TYK2": 29.0, "IL1B": 16.0},
            )
        )
        stim_ntc = dict.fromkeys(IFN_JAK_MODULE, 400.0 + jitter)
        stim_ntc.update({"JAK1": 120.0 + jitter, "IL15": 60.0 + jitter, "IL1B": 25.0 + jitter})
        explants.append(
            _mk_sample("GSE234070", f"S_NTC_{rep}", "siNTC_Stimulated", f"rep_{rep}", stim_ntc)
        )
        stim_3033 = dict.fromkeys(IFN_JAK_MODULE, 30.0 + jitter)
        stim_3033.update({"JAK1": 18.0 + jitter, "IL15": 12.0 + jitter, "IL1B": 24.0 + jitter})
        explants.append(
            _mk_sample("GSE234070", f"S_3033_{rep}", "si3033_Stimulated", f"rep_{rep}", stim_3033)
        )

    mels: list[PerturbationSample] = []
    for idx, donor in enumerate(("NFS_19", "NFS_21", "NFS_22", "NFS_23")):
        pbs = dict.fromkeys(IFN_JAK_MODULE, 8.0 + idx)
        for g in MEL_DIFF_GENES:
            pbs[g] = 500.0 + idx * 15.0
        for g in MCSC_CORE_GENES:
            pbs[g] = 80.0 + idx * 5.0
        mels.append(_mk_sample("GSE129921", f"{donor}_PBS", "PBS", donor, pbs))

        ifng = dict.fromkeys(IFN_JAK_MODULE, 600.0 + idx * 10.0)
        for g in MEL_DIFF_GENES:
            ifng[g] = 120.0 + idx * 10.0
        for g in MCSC_CORE_GENES:
            ifng[g] = 40.0 + idx * 4.0
        mels.append(_mk_sample("GSE129921", f"{donor}_IFNg", "IFNg", donor, ifng))

        if donor != "NFS_23":
            dmso = dict(pbs)
            dmso["STAT1"] = 9.0 + idx
            mels.append(_mk_sample("GSE129921", f"{donor}_DMSO", "DMSO", donor, dmso))

    rep = evaluate_human_perturbations(
        gse234070_samples=explants,
        gse129921_samples=mels,
        prereg_sha256="abcdef",
    )
    assert rep["decision"]["jak1_pd_verdict"] == "JAK1_SIRNA_CAUSAL_PD_CONFIRMED"
    assert rep["decision"]["il1b_escape_verdict"] == "IL1B_JAK1_INDEPENDENT_ESCAPE_CONFIRMED"
    assert rep["decision"]["melanocyte_verdict"] == "MELANOCYTE_AUTONOMOUS_IFN_DEDIFFERENTIATION"
    assert rep["p2_escape_cytokines"]["il15_or_il15ra_suppressed_by_si3033"] is True
    assert rep["p3_melanocyte_ifng"]["p3c_pass"] is True
    assert rep["p5_explant_s1pr1_constancy"]["s1pr1_constant_abs_lfc_lt_0_5"] is True
