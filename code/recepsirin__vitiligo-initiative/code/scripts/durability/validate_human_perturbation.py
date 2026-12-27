#!/usr/bin/env python3
"""Run pre-registered causal human perturbation validation (GSE234070 & GSE129921).

Verifies the SHA-256 cryptographic seal of
``docs/durability/human-perturbation-preregistration.md`` before loading
``GSE234070_RAW.tar`` and ``GSE129921_tpm.mel.csv.gz`` and writes deterministic
strict RFC 8259 JSON results to
``docs/durability/data/human-perturbation-validation.json``.
"""

from __future__ import annotations

import hashlib
import json
import re
import sys
from pathlib import Path

from vitiligo.models.human_perturbation import (
    DEFAULT_GSE129921_TPM,
    DEFAULT_GSE234070_TAR,
    DEFAULT_OUTPUT_JSON,
    DEFAULT_PREREG_DOC,
    DEFAULT_PREREG_SEAL,
    evaluate_human_perturbations,
    load_gse129921_melanocytes,
    load_gse234070_explants,
)


def _verify_seal(doc_path: Path, seal_path: Path) -> str:
    text = doc_path.read_text(encoding="utf-8")
    sealed_hash = seal_path.read_text(encoding="utf-8").split()[0]
    original = re.sub(r"## Amendments\n\n[\s\S]*\Z", "## Amendments\n\nNone yet.\n", text)
    actual = hashlib.sha256(original.encode("utf-8")).hexdigest()
    if actual != sealed_hash:
        raise RuntimeError(
            f"Pre-registration seal mismatch for {doc_path}: expected {sealed_hash}, got {actual}"
        )
    return sealed_hash


def main() -> int:
    sha = _verify_seal(DEFAULT_PREREG_DOC, DEFAULT_PREREG_SEAL)
    print(f"Pre-registration seal verified: {sha[:12]}...")

    print("Loading GSE234070 (28 ex vivo human skin explant RSEM profiles)...")
    explants = load_gse234070_explants(DEFAULT_GSE234070_TAR)
    print(f"Loaded {len(explants)} GSE234070 explants.")

    print("Loading GSE129921 (12 primary human melanocyte TPM profiles)...")
    mels = load_gse129921_melanocytes(DEFAULT_GSE129921_TPM)
    print(f"Loaded {len(mels)} GSE129921 melanocyte samples.")

    report = evaluate_human_perturbations(
        gse234070_samples=explants,
        gse129921_samples=mels,
        prereg_sha256=sha,
    )
    DEFAULT_OUTPUT_JSON.parent.mkdir(parents=True, exist_ok=True)
    DEFAULT_OUTPUT_JSON.write_text(
        json.dumps(report, indent=2, allow_nan=False) + "\n", encoding="utf-8"
    )

    p1 = report["p1_jak1_sirna_pd"]
    p2 = report["p2_escape_cytokines"]
    p3 = report["p3_melanocyte_ifng"]
    p4 = report["p4_barrier_ecm_causal_diagnostic"]
    p5 = report["p5_explant_s1pr1_constancy"]
    dec = report["decision"]

    j1 = p1["p1a_jak_family_stim"]["JAK1"]
    print(
        f"\nP1a JAK1 knockdown (stim): LFC={j1['log2fc_a_minus_b']:+.2f} "
        f"({j1['mean_tpm_siNTC']:.1f} -> {j1['mean_tpm_si3033']:.1f} TPM, p={j1['p_one_sided']:.4f}) -> pass={p1['p1a_pass']}"
    )
    print(
        f"P1b IFN_JAK module: induction={p1['p1b_ifn_jak_induction']['log2fc_a_minus_b']:+.2f} "
        f"(p={p1['p1b_ifn_jak_induction']['p_one_sided']:.4f}), "
        f"reversal={p1['p1b_reversal_fraction']:.1%} "
        f"(LFC={p1['p1b_ifn_jak_reversal']['log2fc_a_minus_b']:+.2f}, "
        f"p={p1['p1b_ifn_jak_reversal']['p_one_sided']:.4f}) -> pass={p1['p1b_pass']}"
    )
    print(
        f"P2 Escape: IL15/IL15RA suppressed={p2['il15_or_il15ra_suppressed_by_si3033']} | "
        f"IL1B escapes={p2['il1b_escapes_jak1_only_silencing']} "
        f"(IL1B LFC={p2['genes']['IL1B']['suppression_si3033_vs_siNTC']['log2fc_a_minus_b']:+.2f}, "
        f"p={p2['genes']['IL1B']['suppression_si3033_vs_siNTC']['p_one_sided']:.4f})"
    )
    print(
        f"P3 Melanocytes (n={p3['p3a_ifn_jak_paired']['n_pairs']} pairs): "
        f"IFN_JAK={p3['p3a_ifn_jak_paired']['mean_diff_a_minus_b']:+.2f} "
        f"(p={p3['p3a_ifn_jak_paired']['p_one_sided']:.4f}, pass={p3['p3a_pass']}) | "
        f"MEL_DIFF={p3['p3b_mel_diff_paired']['mean_diff_a_minus_b']:+.2f} "
        f"(p={p3['p3b_mel_diff_paired']['p_one_sided']:.4f}, pass={p3['p3b_mel_diff_pass']}) | "
        f"MCSC={p3['p3b_mcsc_core_paired']['mean_diff_a_minus_b']:+.2f} "
        f"(p={p3['p3b_mcsc_core_paired']['p_one_sided']:.4f}, pass={p3['p3b_mcsc_pass']}) | "
        f"DMSO ctrl={p3['p3c_dmso_negative_control']['mean_diff_a_minus_b']:+.2f} (pass={p3['p3c_pass']})"
    )
    p4_ex_pde = p4["gse234070_explant"]["PDE4B"]
    p4_mel_pde = p4["gse129921_melanocyte"]["PDE4B"]
    print(
        f"P4 PDE4B: explant stim LFC={p4_ex_pde['stim_vs_unstim']['log2fc_a_minus_b']:+.2f}, "
        f"si3033 LFC={p4_ex_pde['si3033_vs_siNTC_stim']['log2fc_a_minus_b']:+.2f} | "
        f"melanocyte IFNg LFC={p4_mel_pde['mean_diff_a_minus_b']:+.2f} (p2={p4_mel_pde['p_two_sided']:.4f})"
    )
    print(
        f"P5 Explant S1PR1 constant={p5['s1pr1_constant_abs_lfc_lt_0_5']} "
        f"(TPM unstim={p5['genes']['S1PR1']['mean_tpm_siNTC_unstim']:.1f}, "
        f"stim={p5['genes']['S1PR1']['mean_tpm_siNTC_stim']:.1f}, "
        f"si3033={p5['genes']['S1PR1']['mean_tpm_si3033_stim']:.1f})"
    )
    print(
        f"\nVERDICTS: JAK1={dec['jak1_pd_verdict']} | "
        f"IL1B={dec['il1b_escape_verdict']} | MEL={dec['melanocyte_verdict']}"
    )
    print(f"Wrote {DEFAULT_OUTPUT_JSON}")
    return 0


if __name__ == "__main__":
    sys.exit(main())
