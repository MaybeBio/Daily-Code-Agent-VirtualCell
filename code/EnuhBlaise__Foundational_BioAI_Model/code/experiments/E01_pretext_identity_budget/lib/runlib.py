"""Thin plumbing: build data modules, train with the repo runner, score.

No training or evaluation logic lives here.  Training is
``src.runners.pretrain.pretrain``; probes and metrics are ``src.eval``.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, Optional

import numpy as np

EXP = Path(__file__).resolve().parents[1]
ROOT = EXP.parents[1]
for p in (str(ROOT), str(EXP)):
    if p not in sys.path:
        sys.path.insert(0, p)

from src.core.registry import autodiscover  # noqa: E402

autodiscover()
from lib import thinning  # noqa: E402,F401  (registers the 'thinned' source)
from lib import module_tokenizer  # noqa: E402,F401  (registers 'module_binned')
from lib import global_tokenizer  # noqa: E402,F401  (registers 'global_binned')
from lib import presence_stem  # noqa: E402,F401  (registers stem 'presence')
from lib.regimes import DM_KW, source_cfg  # noqa: E402

PBMC_PATH = EXP / "data" / "pbmc3k_counts.h5ad"


def splitter(seed: int = 0, real: bool = False) -> dict:
    if real:
        # PBMC3k is ONE donor: a donor split is impossible.  A random split is
        # the only option; every real-data number is labelled as such.
        return {"name": "random", "val": 0.15, "test": 0.25, "seed": seed}
    return {"name": "donor_held_out", "val": 0.15, "test": 0.25, "seed": seed,
            "stratify_key": "cell_type", "min_groups": 3}


def make_dm(regime: Optional[str] = "default", seed: int = 0, thin_quantile: Optional[float] = None,
            real: bool = False, tokenizer: str = "binned", data_seed: Optional[int] = None,
            n_modules: int = 32, **dm_overrides):
    """Data module for a regime (synthetic) or for PBMC3k (``real=True``)."""
    from src.data.datamodule import SingleCellDataModule

    kw = {**DM_KW, **dm_overrides}
    if real:
        src = {"name": "h5ad", "path": str(PBMC_PATH)}
    else:
        src = source_cfg(regime, seed=seed if data_seed is None else data_seed)
    if thin_quantile is not None:
        src = {"name": "thinned", "inner": src, "target_quantile": thin_quantile, "seed": seed}
    tok = {"name": tokenizer, "max_genes": kw.pop("max_genes")}
    n_bins = kw.pop("n_bins")
    if tokenizer in ("binned", "module_binned", "global_binned"):
        tok["n_bins"] = n_bins
    if tokenizer == "module_binned":
        tok["n_modules"] = n_modules
        tok["seed"] = seed
    return SingleCellDataModule(
        source_cfg=src, splitter_cfg=splitter(seed, real), tokenizer_cfg=tok,
        seed=seed, fail_on_leakage=not real, **kw,
    ).setup()


def model_cfg(d_model: int = 64, n_layers: int = 2, n_heads: int = 4, stem: str = "expression",
              objective: str = "classification") -> dict:
    stem_cfg = {"name": stem, "n_genes": "AUTO"}
    if stem in ("expression", "presence"):
        stem_cfg["n_value_bins"] = "AUTO"
    mv = {"name": "masked_value", "mode": objective,
          "n_value_bins": "AUTO" if objective == "classification" else 1}
    return {"d_model": d_model, "stem": stem_cfg,
            "backbone": {"name": "set_transformer", "n_layers": n_layers, "n_heads": n_heads},
            "heads": {"masked_value": mv}}


def train(dm, mcfg: dict, epochs: int = 12, lr: float = 1e-3, seed: int = 0, callbacks=None):
    from src.runners.pretrain import pretrain
    from src.utils.seed import seed_everything
    seed_everything(seed)
    cfg = {"model": mcfg, "execution": {"device": "cpu"},
           "train": {"epochs": epochs, "lr": lr, "warmup_steps": 20,
                     "early_stop_patience": 0, "restore_best": False}}
    model, _, hist = pretrain(cfg, dm=dm, callbacks=callbacks, save=False)
    return model, hist


def untrained(dm, mcfg: dict, seed: int = 0):
    import torch
    from src.models import build_model
    torch.manual_seed(seed)
    return build_model(mcfg, n_genes=dm.vocab_size, n_value_bins=dm.n_value_bins,
                       n_classes=max(dm.n_classes, 2), n_batches=max(dm.n_batches, 2))


def scores(model, dm, fit: str = "train", score: str = "val", seed: int = 0) -> Dict[str, float]:
    """Probe F1, depth R2 and batch PCR of a model's frozen embedding."""
    import torch
    from src.eval.metrics import library_size_leakage, pcr_batch
    from src.eval.probes import linear_probe
    from src.runners.pretrain import embed_split
    dev = torch.device("cpu")
    tr, te = embed_split(model, dm, fit, dev), embed_split(model, dm, score, dev)
    out = {"probe_f1": linear_probe(tr["Z"], tr["y"], te["Z"], te["y"], seed=seed, n_boot=0)["macro_f1"],
           "depth_r2": library_size_leakage(te["Z"], te["library_size"])}
    if te["obs"]["batch_id"].nunique() > 1:
        out["batch_pcr"] = pcr_batch(te["Z"], te["obs"]["batch_id"])
    return out


def pca_scores(dm, fit: str = "train", score: str = "val", k: int = 30, seed: int = 0) -> Dict[str, float]:
    from sklearn.decomposition import TruncatedSVD
    from src.eval.metrics import library_size_leakage
    from src.eval.probes import linear_probe
    Xtr, otr = dm.dense_split(fit)
    Xte, ote = dm.dense_split(score)
    svd = TruncatedSVD(n_components=k, random_state=seed).fit(Xtr)
    Ztr, Zte = svd.transform(Xtr), svd.transform(Xte)
    cmap = dm.label_maps["cell_type"]
    ytr = np.array([cmap.get(v, -100) for v in otr["cell_type"].astype(str)])
    yte = np.array([cmap.get(v, -100) for v in ote["cell_type"].astype(str)])
    return {"probe_f1": linear_probe(Ztr, ytr, Zte, yte, seed=seed, n_boot=0)["macro_f1"],
            "depth_r2": library_size_leakage(Zte, ote["library_size"])}


def append_jsonl(path: Path, rec: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as f:
        f.write(json.dumps(rec, default=float) + "\n")


def read_jsonl(path: Path):
    import pandas as pd
    if not Path(path).exists():
        return pd.DataFrame()
    return pd.DataFrame([json.loads(l) for l in open(path) if l.strip()])
