#!/usr/bin/env python3
"""Oracle budget for every configuration of the study (RQ1-RQ3).

Resumable: each configuration is one line in results/budget.jsonl and is
skipped if already present.  Run from the experiment folder:

    python scripts/run_budget.py            # all
    python scripts/run_budget.py regime:default real:binned
"""
import logging
import sys
import time
from pathlib import Path

EXP = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(EXP))
from lib import runlib as rl  # noqa: E402
from lib import budget as bg  # noqa: E402
from lib.regimes import REGIMES  # noqa: E402

import numpy as np  # noqa: E402
import torch  # noqa: E402

torch.set_num_threads(1)
logging.basicConfig(level=logging.WARNING)
OUT = EXP / "results" / "budget.jsonl"


def configs():
    out = {}
    for r in REGIMES:
        out[f"regime:{r}"] = dict(regime=r)
    out["arm:thin_q10:default"] = dict(regime="default", thin_quantile=0.10)
    out["arm:module32:default"] = dict(regime="default", tokenizer="module_binned", n_modules=32)
    out["arm:global:default"] = dict(regime="default", tokenizer="global_binned")
    out["real:binned"] = dict(real=True)
    out["real:thin_q10"] = dict(real=True, thin_quantile=0.10)
    out["real:module32"] = dict(real=True, tokenizer="module_binned", n_modules=32)
    out["real:global"] = dict(real=True, tokenizer="global_binned")
    out["conv:default:n12000"] = dict(regime="default", n_cells_override=12000)
    out["conv:default:n6000"] = dict(regime="default", n_cells_override=6000)
    return out


def build(cfg):
    cfg = dict(cfg)
    n = cfg.pop("n_cells_override", None)
    if n is None:
        return rl.make_dm(seed=0, **cfg)
    from lib.regimes import DM_KW, source_cfg
    from src.data.datamodule import SingleCellDataModule
    kw = dict(DM_KW)
    tok = {"name": "binned", "n_bins": kw.pop("n_bins"), "max_genes": kw.pop("max_genes")}
    return SingleCellDataModule(source_cfg=source_cfg(cfg["regime"], seed=0, n_cells=n),
                                splitter_cfg=rl.splitter(0), tokenizer_cfg=tok, seed=0,
                                **kw).setup()


def main(names):
    done = set(rl.read_jsonl(OUT).get("name", []))
    for name, cfg in configs().items():
        if names and name not in names:
            continue
        if name in done:
            print("skip", name, flush=True)
            continue
        t = time.time()
        dm = build(cfg)
        real = cfg.get("real", False)
        factors = ("depth", "type") if real else bg.FACTORS
        res = bg.mlp_budget_for_dm(dm, factors=factors)
        obs = dm.obs.iloc[dm.splits["train"]]
        res.update(name=name, cfg={k: v for k, v in cfg.items()}, seconds=time.time() - t,
                   median_depth=float(obs["library_size"].median()),
                   depth_log_sd=float(np.log(obs["library_size"].to_numpy(float)).std()),
                   tokens_per_cell=res["n_train_tokens"] / len(obs))
        rl.append_jsonl(OUT, res)
        print(f"{name}: reducible {res['reducible']:.4f} ratio {res['context_ratio']:.4f} "
              f"share {res['share']} ({time.time() - t:.0f}s)", flush=True)


if __name__ == "__main__":
    main(sys.argv[1:])
