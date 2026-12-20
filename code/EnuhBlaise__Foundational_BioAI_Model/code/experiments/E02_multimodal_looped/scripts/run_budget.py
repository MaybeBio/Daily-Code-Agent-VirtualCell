#!/usr/bin/env python3
"""RQ1: per-modality pretext budget.  Resumable via results/budget.jsonl.

Configurations: simulated CITE-seq with protein per-protein bins (as arm B)
and per-cell bins (as arm F); real ECCITE-seq likewise (no batch factor:
one run; samples are the held-out groups).
"""
import logging, sys, time
from pathlib import Path
EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP))
from mmlib import runlib as rl  # noqa: E402
from mmlib import budget2 as bg  # noqa: E402
import torch  # noqa: E402
torch.set_num_threads(1)
logging.basicConfig(level=logging.WARNING)
OUT = EXP / "results" / "budget.jsonl"

CONFIGS = {
    "sim:per_protein": dict(real=False, mask_modality="both", adt_binning="per_protein"),
    "sim:per_cell": dict(real=False, mask_modality="both", adt_binning="per_cell"),
    "real:per_protein": dict(real=True, mask_modality="both", adt_binning="per_protein"),
    "real:per_cell": dict(real=True, mask_modality="both", adt_binning="per_cell"),
}

if __name__ == "__main__":
    names = sys.argv[1:]
    done = set(rl.read_jsonl(OUT).get("name", []))
    for name, cfg in CONFIGS.items():
        if (names and name not in names) or name in done:
            continue
        t = time.time()
        cfg = dict(cfg); real = cfg.pop("real")
        dm = rl.make_dm(real=real, seed=0, **cfg)
        factors = ("depth", "type") if real else bg.FACT
        res = bg.modality_budget(dm, factors=factors, train_passes=4 if real else 2)
        rec = {"name": name, "factors": list(factors), "seconds": time.time() - t, **res}
        rl.append_jsonl(OUT, rec)
        print(name, {m: {k: round(v, 4) for k, v in r.items() if isinstance(v, float)} for m, r in res.items()},
              f"({time.time() - t:.0f}s)", flush=True)
