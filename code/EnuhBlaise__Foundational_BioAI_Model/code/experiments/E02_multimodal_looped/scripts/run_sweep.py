#!/usr/bin/env python3
"""RQ2 + RQ3 training sweep.  Resumable through results/sweep.jsonl.

Job = (data, arm, backbone, seed).  RQ2: every arm with the reference
backbone ``std2``.  RQ3: backbones std1 / looped1x4 / std4 on arms B and C.
Scores are on VALIDATION groups (test groups are used once, notebook 05).

    python scripts/run_sweep.py [--data sim real] [--seeds 0 1] [--only rq2|rq3]
"""
import argparse, logging, sys, time
from pathlib import Path
EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP))
from mmlib import runlib as rl  # noqa: E402
import torch  # noqa: E402

torch.set_num_threads(1)
logging.basicConfig(level=logging.WARNING)
OUT = EXP / "results" / "sweep.jsonl"
BASE_OUT = EXP / "results" / "baselines.jsonl"
EPOCHS = 10          # simulated: 1,793 train cells -> ~140 optimizer steps
EPOCHS_REAL = 70     # real: 223 train cells -> ~140 steps, matched to simulated
LOOP_EVAL = (1, 2, 3, 4, 6, 8, 12)


def jobs(datas, seeds, only, rq3_arms=("B_both_values", "C_rnapres_maskadt"), rq2_arms=None):
    out = []
    for seed in seeds:
        for data in datas:
            if only in (None, "rq2"):
                for arm in (rq2_arms or rl.ARMS):
                    out.append((data, arm, "std2", seed))
            if only in (None, "rq3"):
                for arm in rq3_arms:
                    for bk in ("std1", "looped1x4", "std4"):
                        out.append((data, arm, bk, seed))
    return out


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--data", nargs="+", default=["real", "sim"])
    ap.add_argument("--seeds", type=int, nargs="+", default=[0, 1])
    ap.add_argument("--only", default=None)
    ap.add_argument("--rq3_arms", nargs="+", default=["B_both_values", "C_rnapres_maskadt"])
    ap.add_argument("--rq2_arms", nargs="+", default=None)
    ap.add_argument("--epochs", type=int, default=None, help="override; recorded as backbone@<n>ep")
    a = ap.parse_args()
    prev = rl.read_jsonl(OUT)
    done = set(zip(prev.get("data", []), prev.get("arm", []), prev.get("backbone", []), prev.get("seed", [])))
    bprev = rl.read_jsonl(BASE_OUT)
    bdone = set(zip(bprev.get("data", []), bprev.get("seed", [])))
    for data, arm, bk, seed in jobs(a.data, a.seeds, a.only, a.rq3_arms, a.rq2_arms):
        tag = bk if a.epochs is None else f"{bk}@{a.epochs}ep"
        if (data, arm, tag, seed) in done:
            continue
        t = time.time()
        spec = dict(rl.ARMS[arm])
        rv, av = spec.pop("rna_values", True), spec.pop("adt_values", True)
        bind = spec.pop("bind_values", False)
        dm = rl.make_dm(real=(data == "real"), seed=seed, **spec)
        if (data, seed) not in bdone:
            rl.append_jsonl(BASE_OUT, {"data": data, "seed": seed, **rl.baseline_scores(dm, seed=seed)})
            bdone.add((data, seed))
        mcfg = rl.model_cfg(dm, bk, rna_values=rv, adt_values=av, bind_values=bind)
        curve = []
        epochs = a.epochs or (EPOCHS_REAL if data == "real" else EPOCHS)
        every = max(1, epochs // 5)

        def cb(epoch, model, dm, device, record):
            if seed == 0 and epoch % every == every - 1:
                curve.append({"epoch": epoch, "val_loss": record.get("val/loss"), **rl.scores(model, dm)})
            return None

        model, hist = rl.train(dm, mcfg, epochs=epochs, seed=seed, callbacks=[cb])
        pre = rl.scores(model, dm, seed=seed)
        ce = rl.masked_ce_by_modality(model, dm)
        ctrl_model = rl.untrained(dm, mcfg, seed=seed)
        ctrl = rl.scores(ctrl_model, dm, seed=seed)
        rec = {"data": data, "arm": arm, "backbone": tag, "seed": seed, "epochs": epochs,
               "params_backbone": rl.n_params(model),
               "val_loss_final": hist[-1]["val/loss"],
               "val_loss_curve": [h["val/loss"] for h in hist], "curve": curve,
               **{f"pre_{k}": v for k, v in pre.items()},
               **{f"untrained_{k}": v for k, v in ctrl.items()},
               **{f"val_{k}": v for k, v in ce.items()},
               "n_train": int(dm.splits["train"].size), "n_val": int(dm.splits["val"].size)}
        rec["gain"] = rec["pre_probe_f1"] - rec["untrained_probe_f1"]
        if spec.get("mask_modality") in ("adt", "both") and spec.get("include_rna", True):
            ro = rl.readout_scores(model, dm, seed=seed)
            ro_u = rl.readout_scores(ctrl_model, dm, seed=seed)
            rec.update({f"readout_{k}": v for k, v in ro.items()})
            rec.update({f"readout_untrained_{k}": v for k, v in ro_u.items()})
        if bk.startswith("looped"):
            loops = {}
            base_n = model.backbone.n_loops
            for L in LOOP_EVAL:
                model.backbone.n_loops = L
                loops[str(L)] = {**rl.scores(model, dm, seed=seed), **rl.masked_ce_by_modality(model, dm)}
            model.backbone.n_loops = base_n
            rec["loop_eval"] = loops
        rec["seconds"] = time.time() - t
        rl.append_jsonl(OUT, rec)
        print(f"{data} {arm} {bk} s{seed}: pre {pre['probe_f1']:.3f} untr {ctrl['probe_f1']:.3f} "
              f"gain {rec['gain']:+.3f} ce {ce} ({rec['seconds']:.0f}s)", flush=True)


if __name__ == "__main__":
    main()
