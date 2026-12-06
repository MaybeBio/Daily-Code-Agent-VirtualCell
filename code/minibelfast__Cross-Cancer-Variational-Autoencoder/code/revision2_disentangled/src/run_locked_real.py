"""Run one locked model on an untouched donor fold or transductive cohort."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")


def main():
    p = argparse.ArgumentParser()
    p.add_argument("family", choices=["hd", "scvi"])
    p.add_argument("cohort", choices=["validation", "discovery"])
    p.add_argument("--seed", type=int, required=True)
    p.add_argument("--mode", choices=["grouped", "transductive"], default="grouped")
    p.add_argument("--epochs", type=int, default=100)
    p.add_argument("--variant", default="full")
    args = p.parse_args()
    locked = json.loads((BASE / "real" / "validation" / "development" / "locked_models.json").read_text())
    selected = locked[args.family]
    method = args.variant if args.family == "hd" else selected["method"]
    config = selected["config"]
    split_seed = locked["development_protocol"]["final_validation_split_seed"] if args.cohort == "validation" else 0
    split = BASE / "real" / args.cohort / f"donor_split_seed_{split_seed}"
    dir_name = args.family if args.variant == "full" else f"{args.family}_{args.variant}"
    out = BASE / "real" / args.cohort / f"{args.mode}_locked" / f"seed_{args.seed}" / dir_name
    if (out / "shared.npy").exists() and (out / "run_metadata.json").exists():
        print(f"SKIP {out}", flush=True)
        return
    cmd = [sys.executable, str(BASE / "src" / "run_real_model.py"), args.cohort, method,
           "--seed", str(args.seed), "--epochs", str(args.epochs),
           "--config-json", json.dumps(config), "--output", str(out)]
    if args.mode == "transductive":
        cmd.append("--transductive")
    else:
        cmd += ["--split-dir", str(split)]
    log = BASE / "logs" / f"locked_{args.family}_{args.cohort}_{args.mode}_seed_{args.seed}_{args.variant}.log"
    with log.open("w") as handle:
        subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
    print(f"DONE {out}", flush=True)


if __name__ == "__main__":
    main()
