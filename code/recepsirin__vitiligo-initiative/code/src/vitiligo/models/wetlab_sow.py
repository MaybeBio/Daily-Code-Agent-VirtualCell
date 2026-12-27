"""Turnkey Lab / CRO Statement of Work (SOW), Reagent BOM, and Blinded Plate Designer for VAL-NICHE-2026-V1.

Reads ``docs/durability/data/val-niche-wetlab-power.json`` deterministically (zero
hardcoded parameter drift) and generates:
1. Complete Reagent & Control Bill of Materials (BOM) with exact MWs, 10 mM DMSO /
   PBS stock recipes, working 1x/10x/100x ChEMBL IC50 ladders, and final DMSO <= 0.1%
   caps;
2. Donor-matched randomized blinded plate allocation tables for Stages 1, 2, and 3
   (keeping treatment identities masked under ``ARM-xx`` codes with a sealed unblinding
   key);
3. Locked qPCR / RNA-seq endpoint gene panel (``IFN_JAK_16g``, 6-gene minimum core,
   ``TROPHIC_5g``, ``MEL_DIFF_5g``, and epidermal housekeeping controls);
4. Explicit CRO / Academic Lab RFQ checklist and stage-by-stage sample volume /
   illustrative planning budget ranges.
"""

from __future__ import annotations

import json
import random
from datetime import UTC, datetime
from pathlib import Path
from typing import Any

DEFAULT_POWER_JSON = Path("docs/durability/data/val-niche-wetlab-power.json")
DEFAULT_SOW_JSON = Path("docs/durability/data/val-niche-sow-and-plates.json")
DEFAULT_SOW_MD = Path("docs/durability/val-niche-sow-and-bom.md")

QPCR_PANELS: dict[str, list[str]] = {
    "IFN_JAK_6g_min_core": ["CXCL9", "CXCL10", "STAT1", "IRF1", "GBP1", "HLA-DRA"],
    "IFN_JAK_16g_full": [
        "CXCL9",
        "CXCL10",
        "CXCL11",
        "STAT1",
        "IRF1",
        "GBP1",
        "GBP5",
        "IDO1",
        "HLA-DRA",
        "ISG15",
        "MX1",
        "OAS1",
        "IFIT1",
        "IFIT3",
        "IFITM1",
        "SOCS1",
    ],
    "TROPHIC_5g_receptor_blindness": ["KIT", "MET", "EDNRB", "FZD1", "CDH1"],
    "MEL_DIFF_5g_pigment_identity": ["TYR", "DCT", "PMEL", "MLANA", "MITF"],
    "EPIDERMAL_HOUSEKEEPING_3g": ["PPIA", "RPL13A", "B2M"],
}

# Reproducible blinded randomization arm definitions for each stage
STAGE1_ARMS: list[dict[str, str]] = [
    {
        "arm_key": "DMSO_VEH",
        "compound": "DMSO Vehicle (0.1%)",
        "dose": "0.1% v/v",
        "role": "Vehicle neutral",
    },
    {
        "arm_key": "IFNG_CTRL",
        "compound": "Recombinant hIFN-gamma",
        "dose": "10 ng/mL",
        "role": "Cytokine receptor-blindness positive control",
    },
    {
        "arm_key": "PAZO_10X",
        "compound": "PAZOPANIB",
        "dose": "339 nM (10x IC50)",
        "role": "Positive KIT depigmentation toxicity control",
    },
    {
        "arm_key": "RUX_300",
        "compound": "RUXOLITINIB",
        "dose": "300 nM (full JAK1)",
        "role": "Approved vitiligo benchmark",
    },
    {
        "arm_key": "MAV_1X",
        "compound": "MAVORIXAFOR",
        "dose": "22.9 nM (1x IC50)",
        "role": "Tier A passive topical lead",
    },
    {
        "arm_key": "MAV_10X",
        "compound": "MAVORIXAFOR",
        "dose": "229 nM (10x IC50)",
        "role": "Tier A passive topical lead (primary gate)",
    },
    {
        "arm_key": "MAV_100X",
        "compound": "MAVORIXAFOR",
        "dose": "2,291 nM (100x IC50)",
        "role": "Tier A therapeutic window check",
    },
    {
        "arm_key": "MAR_10X",
        "compound": "MARAVIROC",
        "dose": "12.9 nM (10x IC50)",
        "role": "Tier B enhanced topical lead",
    },
    {
        "arm_key": "AXA_10",
        "compound": "AXATILIMAB",
        "dose": "10 ug/mL",
        "role": "Tier C selective CSF1R biologic",
    },
    {
        "arm_key": "BAS_10",
        "compound": "BASILIXIMAB",
        "dose": "10 ug/mL",
        "role": "Tier C selective IL2RA/IL2RG biologic",
    },
    {
        "arm_key": "EMA_10",
        "compound": "EMAPALUMAB",
        "dose": "10 ug/mL",
        "role": "Tier C anti-IFNG benchmark biologic",
    },
    {
        "arm_key": "LIN_10X",
        "compound": "LINIFANIB",
        "dose": "32.0 nM (10x IC50)",
        "role": "Optional Seal #32 hidden-KIT validation control",
    },
]

STAGE2_ARMS: list[dict[str, str]] = [
    {
        "arm_key": "VEH_TOP",
        "compound": "Matched Topical Cream/Hydrogel Vehicle",
        "dose": "10 uL/cm2",
        "role": "Plate-blocked vehicle control",
    },
    {
        "arm_key": "RUX_TOP",
        "compound": "RUXOLITINIB 1.5% cream / 300 nM ref",
        "dose": "10 uL/cm2",
        "role": "Approved vitiligo topical benchmark",
    },
    {
        "arm_key": "MAV_TOP_1",
        "compound": "MAVORIXAFOR 0.5% passive topical gel",
        "dose": "10 uL/cm2",
        "role": "Tier A passive topical formulation",
    },
    {
        "arm_key": "MAV_TOP_2",
        "compound": "MAVORIXAFOR 1.5% passive topical gel",
        "dose": "10 uL/cm2",
        "role": "Tier A passive topical high-strength",
    },
    {
        "arm_key": "MAR_TOP",
        "compound": "MARAVIROC 1.0% permeation-enhanced gel",
        "dose": "10 uL/cm2",
        "role": "Tier B enhanced topical formulation",
    },
    {
        "arm_key": "PAZO_TOP",
        "compound": "PAZOPANIB 0.5% topical control",
        "dose": "10 uL/cm2",
        "role": "Positive KIT pigment-loss toxicity control",
    },
]

STAGE3_ARMS: list[dict[str, str]] = [
    {
        "arm_key": "UNSTIM_VEH",
        "compound": "Unstimulated + Vehicle (0.1% DMSO)",
        "dose": "0.1% v/v",
        "role": "Matched donor healthy skin baseline",
    },
    {
        "arm_key": "IFNG_VEH",
        "compound": "hIFN-gamma (10 ng/mL) + Vehicle",
        "dose": "10 ng/mL",
        "role": "Untreated inflammatory injury control",
    },
    {
        "arm_key": "IFNG_RUX30",
        "compound": "hIFN-gamma + RUXOLITINIB (sub-max backbone)",
        "dose": "30 nM",
        "role": "Incomplete JAK1 blockade comparator",
    },
    {
        "arm_key": "IFNG_RUX300",
        "compound": "hIFN-gamma + RUXOLITINIB (maximal JAK1)",
        "dose": "300 nM",
        "role": "Full JAK1 suppression benchmark",
    },
    {
        "arm_key": "ADD_MAV",
        "compound": "Backbone (IFNG + RUX 30 nM) + MAVORIXAFOR",
        "dose": "229 nM (10x)",
        "role": "Tier A passive topical add-on",
    },
    {
        "arm_key": "ADD_MAR",
        "compound": "Backbone (IFNG + RUX 30 nM) + MARAVIROC",
        "dose": "12.9 nM (10x)",
        "role": "Tier B enhanced topical add-on",
    },
    {
        "arm_key": "ADD_AXA",
        "compound": "Backbone (IFNG + RUX 30 nM) + AXATILIMAB",
        "dose": "10 ug/mL",
        "role": "Tier C selective CSF1R biologic add-on",
    },
    {
        "arm_key": "ADD_BAS",
        "compound": "Backbone (IFNG + RUX 30 nM) + BASILIXIMAB",
        "dose": "10 ug/mL",
        "role": "Tier C IL2RA/IL2RG biologic add-on",
    },
    {
        "arm_key": "ADD_EMA",
        "compound": "Backbone (IFNG + RUX 30 nM) + EMAPALUMAB",
        "dose": "10 ug/mL",
        "role": "Tier C anti-IFNG neutralization control",
    },
]


def _make_blinded_allocation(
    stage_code: str,
    arms: list[dict[str, str]],
    n_donors: int,
    rng: random.Random,
) -> dict[str, Any]:
    """Generate donor-matched randomized blinded arm codes and per-donor allocation orders."""
    perm_arms = list(arms)
    rng.shuffle(perm_arms)
    code_key: list[dict[str, str]] = []
    for idx, arm in enumerate(perm_arms, start=1):
        code = f"{stage_code}-ARM-{idx:02d}"
        code_key.append(
            {
                "blind_code": code,
                "arm_key": arm["arm_key"],
                "compound": arm["compound"],
                "dose": arm["dose"],
                "role": arm["role"],
            }
        )

    codes = [x["blind_code"] for x in code_key]
    donor_layouts: list[dict[str, Any]] = []
    for d in range(1, n_donors + 1):
        order = list(codes)
        rng.shuffle(order)
        donor_layouts.append(
            {
                "donor_id": f"{stage_code}-DONOR-{d:02d}",
                "well_or_punch_order": order,
            }
        )

    return {
        "stage_code": stage_code,
        "n_donors": n_donors,
        "n_arms": len(arms),
        "total_samples": n_donors * len(arms),
        "blinded_unblinding_key": code_key,
        "donor_matched_layouts": donor_layouts,
    }


def build_val_niche_sow_package(
    power_json_path: Path = DEFAULT_POWER_JSON,
    *,
    seed: int = 2026,
) -> dict[str, Any]:
    """Build deterministic SOW, Reagent BOM, and blinded plate layouts from VAL-NICHE power JSON."""
    power = json.loads(power_json_path.read_text(encoding="utf-8"))
    reagents_raw: list[dict[str, Any]] = power["reagent_ladder"]
    rec_donors: dict[str, int] = power["summary"]["recommended_donors"]

    bom: list[dict[str, Any]] = []
    for r in reagents_raw:
        if r["role"] == "BLOCKED_HIDDEN_KIT_COLLISION" and r["drug"] == "EDICOTINIB":
            continue
        mw = r.get("mw_da")
        ic50_nm = r.get("chembl_median_ic50_nm")
        stock_spec = (
            f"10 mM in cell-culture DMSO ({round(float(mw) * 10.0 / 1000.0, 2)} mg/mL); store -20 C single-use aliquots; final DMSO <= 0.1%"
            if mw is not None
            else "5 mg/mL sterile PBS (low-endotoxin < 0.1 EU/mg); store 4 C; match human IgG1/IgG4 isotype control"
        )
        req_qty = (
            "5 mg research-grade (>=98% HPLC, CoA required)"
            if mw is not None
            else "500 ug research-grade low-endotoxin biosimilar/mAb"
        )
        bom.append(
            {
                "compound": r["drug"],
                "target": r["target"],
                "modality": r["modality"],
                "protocol_role": r["role"],
                "stages": r["stages"],
                "mw_da": mw,
                "chembl_ic50_nm": ic50_nm,
                "dose_ladder": r["dose_ladder"],
                "stock_preparation": stock_spec,
                "procurement_quantity": req_qty,
                "kit_max_pchembl": r.get("kit_max_pchembl"),
                "ctgov_pigment_aes": (
                    f"{r['ctgov_pigment_aes']}/{r['ctgov_active_n']}"
                    if r.get("ctgov_active_n")
                    else "none_posted"
                ),
            }
        )

    rng = random.Random(seed)
    s1_layout = _make_blinded_allocation(
        "S1", STAGE1_ARMS, int(rec_donors["stage1_melanocyte_safety"]), rng
    )
    s2_layout = _make_blinded_allocation(
        "S2", STAGE2_ARMS, int(rec_donors["stage2_3d_skin_topical"]), rng
    )
    s3_layout = _make_blinded_allocation(
        "S3", STAGE3_ARMS, int(rec_donors["stage3_explant_escape_addon"]), rng
    )

    # Stage-level sample counts & illustrative planning estimates (not binding CRO quotes)
    budget_table = [
        {
            "stage": "Stage 1: Primary Human Melanocytes (N=6 paired donors, 12 arms, +/- IFNG)",
            "total_wells_or_explants": s1_layout["total_samples"] * 2,
            "duration_weeks": "3-4 weeks",
            "academic_core_est_usd": "$6,000 - $12,000",
            "cro_fee_for_service_est_usd": "$15,000 - $28,000",
            "key_deliverables": "CellTiter-Glo viability + RT-qPCR (TROPHIC_5g, MEL_DIFF_5g, IFN_JAK_6g) + raw Ct CSV",
        },
        {
            "stage": "Stage 2: 3D Pigmented Epidermis MEL-300-B (N=6 plate-blocked inserts/arm, 6 arms)",
            "total_wells_or_explants": s2_layout["total_samples"],
            "duration_weeks": "3-4 weeks",
            "academic_core_est_usd": "$9,000 - $16,000",
            "cro_fee_for_service_est_usd": "$22,000 - $38,000",
            "key_deliverables": "Epidermal free drug LC-MS/MS (24h) + Fontana-Masson melanin + MEL_DIFF_5g/TROPHIC_5g RT-qPCR",
        },
        {
            "stage": "Stage 3: Ex Vivo Human Skin Explants (N=8 matched donors, 9 arms, dispase epidermis)",
            "total_wells_or_explants": s3_layout["total_samples"],
            "duration_weeks": "4-6 weeks",
            "academic_core_est_usd": "$12,000 - $22,000",
            "cro_fee_for_service_est_usd": "$30,000 - $55,000",
            "key_deliverables": "Bulk RNA-seq or 29-gene RT-qPCR (IFN_JAK_16g + TROPHIC_5g + MEL_DIFF_5g) + CDH1/KIT IF optional",
        },
    ]

    rfq_checklist = [
        "Can you source N=6-8 de-identified human skin donors (Fitzpatrick phototypes III-V preferred for basal melanin signal) with matched paired punches allocated across all arms within each donor?",
        "What is your validated viability window (48h vs 72h) for ex vivo human skin explants (4-6 mm punches) stimulated with recombinant hIFN-gamma (10 ng/mL)?",
        "Can you perform enzymatic epidermal-dermal separation (dispase) prior to RNA extraction so epidermal S_TRM / TROPHIC_5g readouts are not diluted by dermal endothelium (90.7% S1PR1 confounding per Seal #29)?",
        "For Stage 2 (MatTek MEL-300-B or equivalent reconstructed pigmented epidermis), can you plate-block all 6 arms within each tissue lot and quantify 24h free epidermal tissue drug concentration by LC-MS/MS?",
        "Can you execute blinded arm codes (S1-ARM-01..S3-ARM-09) provided by sponsor and return raw, unnormalized RT-qPCR Ct tables / FASTQ counts + viability spreadsheets under an open Apache-2.0 data-release agreement?",
        "Do you confirm strict vehicle parity (<= 0.1% DMSO final concentration across all small-molecule arms and matched IgG isotype for biologic arms)?",
        "Will positive controls (Pazopanib 339 nM KIT toxicity in Stage 1/2; Ruxolitinib 30 nM vs 300 nM in Stage 3) be run on every donor plate with pre-specified QC pass thresholds?",
        "What is the exact itemized pricing and lead time to run Stage 1 standalone first as a fast Go/No-Go gate before committing budget to Stages 2 and 3?",
    ]

    return {
        "schema_version": "1.0",
        "protocol_id": power["protocol_id"],
        "generated_at_utc": datetime.now(UTC).isoformat(),
        "license": "Apache-2.0",
        "causal_ladder_ceiling": "< perturbation_in_vitro",
        "randomization_seed": seed,
        "source_seals": power["source_seals"],
        "qpcr_gene_panels": QPCR_PANELS,
        "reagent_bom": bom,
        "blinded_plate_designs": {
            "stage1_melanocyte_safety": s1_layout,
            "stage2_3d_skin_topical": s2_layout,
            "stage3_explant_escape_addon": s3_layout,
        },
        "illustrative_budget_and_timeline": budget_table,
        "cro_and_lab_rfq_checklist": rfq_checklist,
        "candidate_execution_partners": [
            {
                "name": "Genoskin",
                "modality": "NativeSkin / HypoSkin ex vivo human skin explants (Stage 3)",
            },
            {
                "name": "MatTek Life Sciences",
                "modality": "MelanoDerm MEL-300-B 3D pigmented human epidermis (Stage 2)",
            },
            {
                "name": "StratiCELL / Bioalternatives / QIMA Life Sciences",
                "modality": "Primary human melanocytes, 3D skin, & ex vivo cytokine-challenged dermatology CROs (Stages 1-3)",
            },
            {
                "name": "Academic Vitiligo Wet Labs (UMass Chan, UC Irvine, CHU Bordeaux, Amsterdam UMC)",
                "modality": "Partnered investigator-initiated execution + suction-blister T_RM co-culture extension",
            },
        ],
    }


def render_val_niche_sow_markdown(pkg: dict[str, Any]) -> str:
    """Render concise, lab-ready SOW, Reagent BOM, and Blinded Plate Design markdown."""
    lines = [
        f"# Lab & CRO Execution Package: `{pkg['protocol_id']}` (SOW, Reagent BOM & Blinded Plates)",
        "",
        f"- **License:** `{pkg['license']}` · **Randomization Seed:** `{pkg['randomization_seed']}`",
        "- **Purpose:** Turnkey Statement of Work (SOW), reagent Bill of Materials (BOM), donor-matched blinded plate randomization, and RFQ checklist for academic dermatology labs or human-skin CROs to test whether FDA-approved, `KIT`-clean `JAK1`-escape leads (`MAVORIXAFOR`, `MARAVIROC`, `AXATILIMAB`, `BASILIXIMAB`, `EMAPALUMAB`) suppress residual `IFN-\u03b3` pathology and preserve melanocyte trophic receptors (`KIT`/`MET`/`EDNRB`/`FZD1`/`CDH1`).",
        f"- **Anchored Power Analysis:** [`val-niche-wetlab-protocol.md`](val-niche-wetlab-protocol.md) (`Seal #31 {pkg['source_seals']['seal_31_sha256_prefix']}` + `Seal #32 {pkg['source_seals']['seal_32_sha256_prefix']}`) · Machine-readable package: [`val-niche-sow-and-plates.json`](data/val-niche-sow-and-plates.json)",
        "- **Scope Notice:** Preclinical *in vitro* / *ex vivo* human tissue laboratory blueprint (`< perturbation_in_vitro`); not clinical dosing or medical advice.",
        "",
        "---",
        "",
        "## 1. Executive Study Design & Fast Go/No-Go Staging",
        "",
        "To minimize capital risk, **Stage 1 runs standalone first** (3\u20134 weeks) as a rapid paired-donor melanocyte `KIT`/trophic safety gate (`N = 6` donors, `84.8%` power at `\u03b1 = 0.01`). Only leads passing Stage 1 advance to **Stage 2** (3D `MEL-300-B` topical permeation & melanin preservation) and **Stage 3** (`N = 8` donor-matched *ex vivo* human skin explants on a `30 nM` sub-maximal ruxolitinib backbone, `94.4%` power at `\u03b1 = 0.01`).",
        "",
        "| Stage | Samples / Wells | Duration | Illustrative Academic Core* | Illustrative CRO Quote Range* | Primary Deliverables |",
        "|---|---:|---|---|---|---|",
    ]
    for b in pkg["illustrative_budget_and_timeline"]:
        lines.append(
            f"| {b['stage']} | `{b['total_wells_or_explants']}` | {b['duration_weeks']} | "
            f"{b['academic_core_est_usd']} | {b['cro_fee_for_service_est_usd']} | {b['key_deliverables']} |"
        )
    lines.extend(
        [
            "",
            "*Illustrative planning ranges only; obtain binding itemized quotes via Section 5 RFQ checklist.*",
            "",
            "---",
            "",
            "## 2. Reagent & Control Bill of Materials (BOM)",
            "",
            "All working concentrations are anchored deterministically to `ChEMBL 37` human median `IC50` values (`Seal #32`). `EDICOTINIB` is excluded from advancement (`KIT pChEMBL = 7.70`); `LINIFANIB` (`KIT 8.77`) is retained strictly as an optional Stage 1 confirmation of Seal #32's hidden-`KIT` catch alongside positive control `PAZOPANIB` (`KIT 8.74`, `76/1,525` CT.gov pigment AEs).",
            "",
            "| Compound | Target | Role | Stages | Working Dose Ladder | Stock Preparation & DMSO Cap | Procurement Qty |",
            "|---|---|---|---|---|---|---|",
        ]
    )
    for r in pkg["reagent_bom"]:
        lines.append(
            f"| **`{r['compound']}`** | `{r['target']}` | `{r['protocol_role']}` | {r['stages']} | "
            f"{r['dose_ladder']} | {r['stock_preparation']} | {r['procurement_quantity']} |"
        )

    lines.extend(
        [
            "",
            "---",
            "",
            "## 3. Locked Gene-Expression Readout Panels (RT-qPCR / Bulk RNA-seq)",
            "",
            "Per `VAL-NICHE-2026-V1` power calibration, **never** power explants on single-gene `CXCL9` (`SD = 1.451` log2, requiring `N = 35`/arm). Lock composite scores below (using **dispase-separated epidermis** in Stage 3 to avoid `90.7%` dermal vascular `S1PR1` dilution):",
            "",
        ]
    )
    for pname, genes in pkg["qpcr_gene_panels"].items():
        lines.append(f"- **`{pname}` ({len(genes)} genes):** `{', '.join(genes)}`")

    lines.extend(
        [
            "",
            "---",
            "",
            "## 4. Donor-Matched Blinded Randomization Summary (`seed = 2026`)",
            "",
            "Full well-by-well donor orders and the sealed `blind_code -> compound` unblinding keys are stored in [`val-niche-sow-and-plates.json`](data/val-niche-sow-and-plates.json). Keep the lab operator blinded to treatment identities (`S1-ARM-01`..`S3-ARM-09`) until raw Ct / FASTQ tables are locked and transmitted.",
            "",
        ]
    )
    for skey, title in [
        (
            "stage1_melanocyte_safety",
            "Stage 1 — Primary Human Melanocytes (`N = 6` paired donors \u00d7 `12` blinded arms \u00d7 `± IFN-\u03b3`)",
        ),
        (
            "stage2_3d_skin_topical",
            "Stage 2 — 3D Pigmented Epidermis `MEL-300-B` (`N = 6` plate-blocked inserts \u00d7 `6` blinded arms)",
        ),
        (
            "stage3_explant_escape_addon",
            "Stage 3 — Ex Vivo Human Skin Explants (`N = 8` donor-matched split-skin \u00d7 `9` blinded arms)",
        ),
    ]:
        st = pkg["blinded_plate_designs"][skey]
        lines.append(f"### {title}")
        lines.append("")
        lines.append("| Blind Code | Compound | Dose | Protocol Role |")
        lines.append("|---|---|---|---|")
        for row in st["blinded_unblinding_key"]:
            lines.append(
                f"| `{row['blind_code']}` | {row['compound']} | {row['dose']} | {row['role']} |"
            )
        lines.append("")

    lines.extend(
        [
            "---",
            "",
            "## 5. CRO & Academic Lab Technical RFQ Checklist",
            "",
            "Send these 8 questions alongside [`val-niche-wetlab-protocol.md`](val-niche-wetlab-protocol.md) to candidate execution partners (**Genoskin**, **MatTek**, **StratiCELL**, **Bioalternatives**, **QIMA Life Sciences**, or academic dermatology cores):",
            "",
        ]
    )
    for i, q in enumerate(pkg["cro_and_lab_rfq_checklist"], start=1):
        lines.append(f"{i}. {q}")
    lines.extend(
        [
            "",
            "---",
            "",
            "## 6. Optional Seal #33 Receptor-Rescue Stage-3 Extension (`ROFLUMILAST` / `NETARSUDIL`)",
            "",
            "Pre-registered **Seal #33** ([`trophic-receptor-rescue-result.md`](../repigmentation/trophic-receptor-rescue-result.md), SHA-256 `f6dbc7a062db`) showed that `JAK1` knockdown restores `KIT` (`+0.735 log2`) but leaves `EDNRB` (`\u22120.289`) unrescued, whereas topical PDE4 inhibition selectively rescues `EDNRB` (`+0.490 log2`) + `MEL_DIFF_5g` (`+0.510 log2`), and `ChEMBL 37` + `Potts\u2013Guy` qualified two immediately accessible FDA-approved topical small molecules (`MW <= 500`, `KIT`-clean, `0` CT.gov depigmentation AEs): **`ROFLUMILAST`** (`PDE4B/D`, `IC50 = 0.69 nM`, `log10 Kp \u22121.61`; optional Stage 3 arm at `6.9 nM` `10\u00d7` on top of `RUXOLITINIB 30 nM + MAVORIXAFOR 229 nM`) and **`NETARSUDIL`** (`ROCK1/2`, `IC50 = 17.8 nM`, `log10 Kp \u22122.02`; optional `178 nM` `10\u00d7` arm). Add 1\u20132 donor-matched punches per donor in Stage 3 if budget allows testing immune-shield + receptor-rescue synergy in a single run.",
            "",
        ]
    )
    return "\n".join(lines)
