"""Run all evaluations

Usage:
    python evaluations/run_contexst_mlp_probing.py --checkpoint ContexST_full

    python evaluations/run_contexst_mlp_probing.py \
        --run test --checkpoint ContexST_full

    python evaluations/run_contexst_mlp_probing.py --checkpoint ContexST_full \
        --only human_bowel nanostring_lung iss_mouse liver
"""
import argparse
import os
import sys

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from _common import (
    run_mouse_msbrain,
    run_human_embryo,
    run_human_bowel,
    run_human_lung,
    run_mouse_retina,
    STDS243_SECTIONS,
    NANOSTRING_LUNG_SECTIONS,
)
from _common import run_mouse_iss, ISS_MOUSE_GROUPS, ISS_MOUSE_LEVEL_FIELDS
from _common import (
    run_liver_sample,
    run_liver_cross,
    run_liver_genepred_all,
    LIVER_SAMPLE_STEM,
    LIVER_CROSS_TRAIN,
    LIVER_CROSS_TEST,
)


EVAL_FAMILIES = (
    "msbrain_cross",   # cross-section 1<->4, easy/medium/hard
    "stds243_loo",     # leave-one-out on 4 STDS sections, celltype (organ-level)
    "human_bowel",     # b<->c niche
    "nanostring_lung", # 3-way LOO niche
    "iss_mouse",       # scilifelab ISS mouse EAE/CNTRL cell-type annotation (R01+R02 -> R03)
    "liver",           # STDS0000239 liver signature score prediction (within + cross)
    "retina",          # mouse_retina DV<->TN author_cell_type
    "liver_genepred",  # spatial gene-expression imputation on heg/hvg masked inputs (LOO cross-slice)
)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--checkpoint", default="ContexST_full",
                    help="checkpoint folder name")
    ap.add_argument("--run", default=None,
                    help="optional contexst run folder to pin")
    ap.add_argument("--only", nargs="*", default=None,
                    choices=EVAL_FAMILIES,
                    help="run only these eval families")
    ap.add_argument("--skip", nargs="*", default=(),
                    choices=EVAL_FAMILIES,
                    help="skip these eval families")
    ap.add_argument("--genepred_tags", nargs="+", default=["heg", "hvg"],
                    help="matching targets npz (default: heg hvg)")
    args = ap.parse_args()

    families = set(args.only) if args.only else set(EVAL_FAMILIES)
    families -= set(args.skip)

    if args.run:
        MODEL = f"contexst/{args.run}/{args.checkpoint}"
    else:
        MODEL = f"contexst/{args.checkpoint}"   
    print(f"=== contexst checkpoint: {MODEL} ===")
    print(f"results to: results/{MODEL}/")
    print(f"families: {sorted(families)}")

    if "msbrain_cross" in families:
        for tr, te in [("msbrain_1_0", "msbrain_4_0"),
                       ("msbrain_4_0", "msbrain_1_0")]:
            for lvl in ("easy", "medium", "hard"):
                run_mouse_msbrain(model=MODEL, train_alias=tr,
                            test_alias=te, level=lvl)

    if "stds243_loo" in families:
        for sec in STDS243_SECTIONS:
            run_human_embryo(model=MODEL, test_stem=sec)

    if "human_bowel" in families:
        for d in ("b_to_c", "c_to_b"):
            run_human_bowel(model=MODEL, direction=d, label_col="niche")

    if "nanostring_lung" in families:
        for sec in NANOSTRING_LUNG_SECTIONS:
            run_human_lung(model=MODEL, test_stem=sec, label_col="niche")

    if "iss_mouse" in families:
        for group in ISS_MOUSE_GROUPS:
            for lvl in ISS_MOUSE_LEVEL_FIELDS:
                run_mouse_iss(model=MODEL, group=group, level=lvl)

    if "liver" in families:
        run_liver_sample(model=MODEL, stem=LIVER_SAMPLE_STEM)
        run_liver_cross(
            model=MODEL,
            train_stem=LIVER_CROSS_TRAIN,
            test_stem=LIVER_CROSS_TEST,
            task_name="liver_cross_dy1_to_dt2",
        )
        run_liver_cross(
            model=MODEL,
            train_stem=LIVER_CROSS_TEST,
            test_stem=LIVER_CROSS_TRAIN,
            task_name="liver_cross_dt2_to_dy1",
        )

    if "retina" in families:
        for direction in ("dv_to_tn", "tn_to_dv"):
            run_mouse_retina(model=MODEL, direction=direction,
                             label_col="author_cell_type")

    if "liver_genepred" in families:
        run_liver_genepred_all(model=MODEL, tags=args.genepred_tags)


if __name__ == "__main__":
    main()
