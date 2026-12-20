#!/usr/bin/env python3
"""Shortcut oracle: masked-position CE with and without the histogram of the
cell's visible bins.  Resumable via results/shortcut.jsonl.

    python scripts/run_shortcut.py [config names from run_budget.configs()]
"""
import logging, sys, time
from pathlib import Path
EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP))
from lib import runlib as rl, budget as bg  # noqa: E402
from scripts.run_budget import configs  # noqa: E402
import torch  # noqa: E402
torch.set_num_threads(1)
logging.basicConfig(level=logging.WARNING)
OUT = EXP / "results" / "shortcut.jsonl"

if __name__ == "__main__":
    names = sys.argv[1:]
    done = set(rl.read_jsonl(OUT).get("name", []))
    for name, cfg in configs().items():
        if name.startswith("conv:") or (names and name not in names) or name in done:
            continue
        t = time.time()
        dm = rl.make_dm(seed=0, **cfg)
        sets = None
        if cfg.get("real"):
            sets = {k: (d, [c for c in cats if c != "batch"]) for k, (d, cats) in bg.SHORTCUT_SETS.items()}
        res = bg.shortcut_budget(dm, sets=sets)
        res["name"] = name; res["seconds"] = time.time() - t
        rl.append_jsonl(OUT, res)
        print(name, {k: round(v, 4) if isinstance(v, float) else v for k, v in res.items()}, flush=True)
