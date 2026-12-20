#!/usr/bin/env python3
"""Train and score: pretrained vs untrained vs PCA, per configuration and seed.

Same configuration names as run_budget.py.  Resumable through
results/sweep.jsonl.  Scores are on VALIDATION donors (test donors are used
once, in notebook 04).

    python scripts/run_sweep.py                # all, seeds 0 and 1
    python scripts/run_sweep.py --seeds 0 regime:default
"""
import argparse
import logging
import sys
import time
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP))
from lib import runlib as rl  # noqa: E402
from scripts.run_budget import configs  # noqa: E402

import torch  # noqa: E402

torch.set_num_threads(1)
logging.basicConfig(level=logging.WARNING)
OUT = EXP / "results" / "sweep.jsonl"
EPOCHS = 10


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("names", nargs="*")
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1])
    a = ap.parse_args()
    prev = rl.read_jsonl(OUT)
    done = set(zip(prev.get("name", []), prev.get("seed", [])))
    allc = dict(configs())
    allc["arm:presence:default"] = dict(regime="default", stem="presence")
    allc["real:presence"] = dict(real=True, stem="presence")
    todo = [(s, n, c) for s in a.seeds for n, c in allc.items()
            if not n.startswith("conv:") and (not a.names or n in a.names)]
    for seed, name, cfg in todo:
        if (name, seed) in done:
            print("skip", name, seed, flush=True)
            continue
        t = time.time()
        cfg = dict(cfg); stem = cfg.pop("stem", "expression")
        dm = rl.make_dm(seed=seed, **cfg)
        mcfg = rl.model_cfg(stem=stem)
        curve = []

        def cb(epoch, model, dm, device, record):
            if seed == 0 and epoch % 2 == 1:
                s = rl.scores(model, dm)
                curve.append({"epoch": epoch, "val_loss": record.get("val/loss"), **s})
            return None

        model, hist = rl.train(dm, mcfg, epochs=EPOCHS, seed=seed, callbacks=[cb])
        pre = rl.scores(model, dm, seed=seed)
        ctrl = rl.scores(rl.untrained(dm, mcfg, seed=seed), dm, seed=seed)
        pca = rl.pca_scores(dm, seed=seed)
        rec = {"name": name, "seed": seed, "epochs": EPOCHS,
               "val_loss_final": hist[-1]["val/loss"],
               "val_loss_curve": [h["val/loss"] for h in hist],
               "train_loss_curve": [h["train/loss"] for h in hist],
               "curve": curve,
               **{f"pre_{k}": v for k, v in pre.items()},
               **{f"untrained_{k}": v for k, v in ctrl.items()},
               **{f"pca_{k}": v for k, v in pca.items()},
               "n_train": int(dm.splits["train"].size), "n_val": int(dm.splits["val"].size),
               "seconds": time.time() - t}
        rec["gain"] = rec["pre_probe_f1"] - rec["untrained_probe_f1"]
        rec["gap_to_pca"] = rec["pre_probe_f1"] - rec["pca_probe_f1"]
        rl.append_jsonl(OUT, rec)
        print(f"{name} s{seed}: pre {pre['probe_f1']:.3f} untrained {ctrl['probe_f1']:.3f} "
              f"pca {pca['probe_f1']:.3f} gain {rec['gain']:+.3f} ({time.time() - t:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
