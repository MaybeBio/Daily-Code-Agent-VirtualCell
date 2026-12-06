"""Convert training checkpoints into the released weight files (README, "Model weights").

CellPFN: a training checkpoint (model kwargs, weights, optimizer state and training records) becomes a .safetensors file
with the weights and the model configuration only. TabICLv2 and Kumo checkpoints are copied unchanged (they are already
in the format their libraries load).

  python scripts/export_weights.py --cellpfn-dir <dir with <paper id>.pt> --tabular-dir <dir> --out weights/
"""
import argparse
import shutil
from pathlib import Path

CELLPFN = {
    "G1v2p": "cellpfn",
    "C1v2p": "cellpfn_no_operator",
    "C0": "cellpfn_baseline_prior",
    "R10K": "cellpfn_parent_80k",
    "D1v2p": "cellpfn_diagonal_operator",
    "G1v2p_088000": "cellpfn_88k",
    "G1v2p_080000": "cellpfn_80k_operator_fork",
    "GS1_100000": "cellpfn_100k",
    "GL1_100000": "cellpfn_100k_celltype_donor",
    "ABL_RUN1": "cellpfn_ablation_study_observation",
    "ABL_RUN2": "cellpfn_ablation_large_studies",
    "ABL_RUN3": "cellpfn_ablation_wide_panels",
    "ABL_RUN4": "cellpfn_ablation_combined",
    "C1v2pT": "cellpfn_technical_noise",
    "C1v2pS": "cellpfn_technical_noise_control",
}
TABULAR = {"c2b40k.ckpt": "tabiclv2_cellular_prior.ckpt", "k2b_l40k.pt": "kumo_l_cellular_prior.pt"}
KUMO_S_ARMS = ("S42", "S43", "S44", "L", "G", "D", "A43", "A44", "DB43", "DB44", "NL43", "NL44")


def kumo_s_sources(arm):
    """Local file names of an arm's 625- and 2,500-update checkpoints."""
    late = "K2bS_u2500" if arm == "S42" else f"{arm}_u2500"
    early = arm if arm in ("S42", "S43", "S44", "L", "G", "D") else f"{arm}_u625"
    return {f"{early}.pt": f"kumo_s_{arm.lower()}_u625.pt", f"{late}.pt": f"kumo_s_{arm.lower()}_u2500.pt"}


def main():
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--cellpfn-dir", type=Path, required=True)
    parser.add_argument("--tabular-dir", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    from scpfn.model import load_checkpoint, save_release

    args.out.mkdir(parents=True, exist_ok=True)
    for paper_id, name in CELLPFN.items():
        model = load_checkpoint(args.cellpfn_dir / f"{paper_id}.pt")
        save_release(model, args.out / f"{name}.safetensors", extra_metadata={"paper_id": paper_id})
        print(f"{paper_id:>14} -> {name}.safetensors")
    copies = dict(TABULAR)
    for arm in KUMO_S_ARMS:
        copies.update(kumo_s_sources(arm))
    for source, name in copies.items():
        shutil.copyfile(args.tabular_dir / source, args.out / name)
        print(f"{source:>14} -> {name}")


if __name__ == "__main__":
    main()
