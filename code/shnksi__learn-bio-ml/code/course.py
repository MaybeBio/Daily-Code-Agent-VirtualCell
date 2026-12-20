"""Run from this directory with Python 3.12. See README.md for the 16-unit frontier bio-AI study path."""
import argparse
from dataclasses import dataclass
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import platform
import sys
from time import perf_counter

import numpy as np
import torch

from bioml import attention, capstone, foundations, genomics, imaging, singlecell, spatial, structure, systems, uncertainty
from bioml.data import DATA, ROOT, SPLIT_SEED, load_study

LABS = [
    ("The experimental unit", foundations.units),
    ("Gradients from first principles", foundations.gradients),
    ("Training a neural network", foundations.optimization),
    ("Population structure and ancestry shift", foundations.ancestry_shift),
    ("Count likelihoods and overdispersion", foundations.counts),
    ("Sequence transformers and zero-shot VEP", attention.sequence_mlm),
    ("Regulatory DNA, RC-CNNs and ISM", genomics.regulatory_dna),
    ("Modern training systems and restarts", systems.systems),
    ("Conditional flow matching and denoising", imaging.denoising),
    ("Single-cell count VAEs and perturbations", singlecell.singlecell),
    ("Spatial tissue graph networks", spatial.spatial),
    ("Multi-modal contrastive alignment", spatial.contrastive),
    ("3D protein geometry and SE(3) EGNN", structure.structure),
    ("LoRA adaptation under homology splits", attention.transfer),
    ("Calibration, abstention and active learning", uncertainty.calibration),
    ("The frozen held-out study", capstone.freeze),
]


@dataclass
class Config:
    device: str
    seed: int
    epochs: int | None
    out: Path
    rng: np.random.Generator

    def steps(self, default):
        return default if self.epochs is None else self.epochs


def run(args, experiment=None):
    mps = torch.backends.mps.is_available()
    device = ("mps" if mps else "cpu") if args.device == "auto" else args.device
    if device == "mps" and not mps:
        raise ValueError("MPS is unavailable in this environment. Choose --device cpu.")
    if args.epochs is not None and args.epochs < 1:
        raise ValueError("--epochs must be positive.")
    directory = args.out or ROOT / "runs" / (f"{args.lab:02}" if isinstance(args.lab, int) else str(args.lab))
    directory.mkdir(parents=True, exist_ok=True)
    torch.manual_seed(args.seed)
    torch.set_num_threads(2)
    c = Config(device, args.seed, args.epochs, directory, np.random.default_rng(args.seed))
    name, entry = experiment or LABS[args.lab - 1]
    start = perf_counter()
    results = entry(c)
    if device == "mps":
        torch.mps.synchronize()
    record = {
        "lab": args.lab, "name": name, "seed": args.seed, "split_seed": SPLIT_SEED,
        "device": device, "framework": str(torch.__version__), "numpy": np.__version__,
        "python": platform.python_version(), "epoch_override": args.epochs,
        "seconds": round(perf_counter() - start, 3),
        "timestamp": datetime.now(timezone.utc).isoformat(), "results": results,
    }
    (directory / "metrics.json").write_text(json.dumps(record, indent=2, allow_nan=False) + "\n")
    return record


def doctor():
    s = load_study()
    digest = hashlib.sha256(DATA.read_bytes()).hexdigest()
    if digest != "486fe7c754bd425fbced307b55f4677ded3645124987141ab6f9e809355985c4":
        raise ValueError("The course data checksum differs from the distributed CSV.")
    bundled = sorted(p.name for p in (ROOT / "data").glob("*") if p.suffix in (".gz", ".npz"))
    return {
        "platform": platform.platform(), "python": platform.python_version(),
        "torch": str(torch.__version__), "mps_available": torch.backends.mps.is_available(),
        "units": len(LABS), "rows": len(s.y), "features": len(s.features),
        "mice_per_split": {k: len(set(s.mouse[v])) for k, v in s.split.items()},
        "bundled_datasets": bundled, "data_sha256": digest,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    sub.add_parser("doctor")
    sub.add_parser("list")
    train = sub.add_parser("run")
    train.add_argument("lab", type=int, choices=range(1, len(LABS) + 1))
    train.add_argument("--device", choices=["auto", "mps", "cpu"], default="auto")
    train.add_argument("--seed", type=int, default=17)
    train.add_argument("--epochs", type=int, help="override the main loop's epoch or update count")
    train.add_argument("--out", type=Path)
    score = sub.add_parser("final")
    score.add_argument("--out", type=Path, default=ROOT / "runs" / "16")
    infer = sub.add_parser("predict")
    infer.add_argument("input", type=Path)
    infer.add_argument("output", type=Path)
    infer.add_argument("--out", type=Path, default=ROOT / "runs" / "16")
    args = parser.parse_args()
    if args.cmd == "list":
        for i, (name, _) in enumerate(LABS, 1):
            print(f"{i:02}  {name}")
        return
    try:
        if args.cmd == "doctor":
            result = doctor()
        elif args.cmd == "run":
            result = run(args)
        elif args.cmd == "final":
            result = capstone.final(args.out)
        else:
            capstone.predict(args.out, args.input, args.output)
            result = {"output": str(args.output)}
        print(json.dumps(result, indent=2, allow_nan=False))
    except (ValueError, FileNotFoundError) as err:
        sys.exit(f"Course: {err}")


if __name__ == "__main__":
    main()
