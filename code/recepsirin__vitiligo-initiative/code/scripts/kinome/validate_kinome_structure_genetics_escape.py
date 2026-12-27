#!/usr/bin/env python3
"""Run pre-registered Seal #27 (3D AlphaFold RSA/pLDDT, Open Targets genetics, JAK1-escape).

Usage:
    python scripts/kinome/validate_kinome_structure_genetics_escape.py
    python scripts/kinome/validate_kinome_structure_genetics_escape.py --offline
"""

from __future__ import annotations

import argparse
import json
from pathlib import Path

from vitiligo.kinome.structure_genetics_escape import (
    ROOT,
    render_seal27_markdown,
    run_seal27_validation,
)

OUT_JSON = ROOT / "docs" / "kinome" / "data" / "kinome-structure-genetics-escape-validation.json"
OUT_MD = ROOT / "docs" / "kinome" / "kinome-structure-genetics-escape-result.md"


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("--offline", action="store_true", help="Require local caches only.")
    parser.add_argument("--out-json", default=str(OUT_JSON))
    parser.add_argument("--out-md", default=str(OUT_MD))
    args = parser.parse_args()

    res = run_seal27_validation(allow_network=not args.offline)
    Path(args.out_json).parent.mkdir(parents=True, exist_ok=True)
    Path(args.out_json).write_text(json.dumps(res, indent=2) + "\n", encoding="utf-8")
    Path(args.out_md).write_text(render_seal27_markdown(res), encoding="utf-8")

    a1 = res["arm1_gate_sg1_3d_structure_and_modres"]
    a2 = res["arm2_gate_sg2_human_genetics_and_mgi"]
    a3 = res["arm3_gate_sg3_jak1_escape_and_105_biopsies"]
    print(f"Seal #27 ({res['seal_sha256'][:12]}): verified={res['seal_verified']}")
    print(
        f"  SG1a={a1['sg1a_verdict']} (RSA {a1['median_predicted_rsa']:.3f} vs {a1['median_background_rsa']:.3f}, "
        f"p={a1['rsa_mw_p_greater']:.2e}; buried={a1['n_buried_folded_core_all']}/{a1['n_unique_predicted_sites']})"
    )
    print(
        f"  SG1b={a1['sg1b_verdict']} (MOD_RES {a1['uniprot_mod_res_enrichment']['predicted_known']}/{a1['n_unique_predicted_sites']}, "
        f"OR={a1['uniprot_mod_res_enrichment']['odds_ratio']}, p={a1['uniprot_mod_res_enrichment']['fisher_p']:.2e})"
    )
    print(
        f"  SG2a={a2['sg2a_verdict']} ({a2['tier1b_constrained_count']}/{a2['tier1b_total']} T1B constrained, "
        f"med LOEUF={a2['tier1b_median_loeuf']}) | SG2b={a2['sg2b_verdict']} ({a2['val_kinome_mgi_immune_skin_count']}/{a2['val_kinome_total']})"
    )
    print(
        f"  SG3a={a3['sg3a_verdict']} (JAK1 KD={a3['jak1_positive_knockdown_control']['pct_retained']}%, "
        f"T1A persist={a3['tier1a_persistent_count']}/{a3['tier1a_total']}, dep={a3['jak1_dependent_kinases']})"
    )
    print(
        f"  SG3b={a3['sg3b_verdict']} ({a3['val_kinome_border_ls_expressed_count']}/{a3['val_kinome_total']} VAL targets >=5 CPM in PL & LS)"
    )


if __name__ == "__main__":
    main()
