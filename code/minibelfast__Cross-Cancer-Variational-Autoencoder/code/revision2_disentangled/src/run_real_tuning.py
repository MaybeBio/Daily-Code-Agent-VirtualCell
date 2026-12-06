"""Execute the preregistered equal-budget real-data development trials."""
import argparse
import json
import subprocess
import sys
from pathlib import Path

BASE = Path("/mnt/data3/STrnaseq/script/SCbatch/revision2_disentangled")
SRC = BASE / "src"


def main():
    p = argparse.ArgumentParser()
    p.add_argument("family", choices=["hd", "scvi"])
    args = p.parse_args()
    protocol = json.loads((SRC / "real_tuning_protocol.json").read_text())
    trials = protocol[f"{args.family}_trials"]
    if len(trials) != protocol["trials_per_family"]:
        raise ValueError("Trial budget mismatch")
    cohort = protocol["development_cohort"]
    split = BASE / "real" / cohort / f"donor_split_seed_{protocol['split_seed']}"
    root = BASE / "real" / cohort / "development" / args.family
    root.mkdir(parents=True, exist_ok=True)
    for i, trial in enumerate(trials):
        out = root / f"{trial['method']}_{trial['name']}"
        if (out / "shared.npy").exists() and (out / "run_metadata.json").exists():
            print(f"SKIP {out}", flush=True)
            continue
        cmd = [sys.executable, str(SRC / "run_real_model.py"), cohort, trial["method"],
               "--seed", str(protocol["model_seed"]), "--epochs", str(protocol["epochs"]),
               "--split-dir", str(split), "--config-json", json.dumps(trial["config"]),
               "--output", str(out)]
        log = BASE / "logs" / f"real_dev_{args.family}_{i}.log"
        with log.open("w") as handle:
            subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
        print(f"DONE {trial['name']} {out}", flush=True)
    cmd = [sys.executable, str(SRC / "evaluate_real_hd.py"), cohort, str(root),
           "--mode", "grouped", "--split-dir", str(split), "--seed", str(protocol["model_seed"])]
    log = BASE / "logs" / f"real_dev_{args.family}_evaluation.log"
    with log.open("w") as handle:
        subprocess.run(cmd, stdout=handle, stderr=subprocess.STDOUT, check=True)
    print(f"EVALUATION DONE {root / 'metrics_grouped.csv'}", flush=True)


if __name__ == "__main__":
    main()
