"""Plumbing for E02: data modules, model configs, training, scoring.

Training is the repo's ``src.runners.pretrain.pretrain``; probes and metrics
are ``src.eval``.  Nothing here changes how a model learns.
"""
from __future__ import annotations

import json
import sys
import time
from pathlib import Path
from typing import Any, Dict, Optional, Sequence

import numpy as np

EXP = Path(__file__).resolve().parents[1]
ROOT = EXP.parents[1]
for p in (str(ROOT), str(EXP)):
    if p not in sys.path:
        sys.path.insert(0, p)

from src.core.registry import autodiscover  # noqa: E402

autodiscover()
from mmlib import mm_data, models  # noqa: E402,F401  (registers source, stem, backbone)
from mmlib.mm_data import MultimodalDataModule, clr  # noqa: E402

REAL_PATH = EXP / "data" / "eccite_pbmc.h5ad"
SIM_BASE = dict(n_cells=3000, n_genes=1000, n_donors=12)
DM_KW = dict(n_hvg=300, batch_size=128, mask_ratio=0.15)
TOK = {"name": "binned", "n_bins": 21, "max_genes": 256}

#: arms of RQ2: data/masking choices; the stem flags travel with the arm
ARMS = {
    "A_rna_only":        dict(include_adt=False, mask_modality="rna", rna_values=True),
    "B_both_values":     dict(mask_modality="both", rna_values=True),
    "C_rnapres_maskadt": dict(mask_modality="adt", rna_values=False),
    "D_rnapres_maskboth": dict(mask_modality="both", rna_values=False),
    "E_adt_only":        dict(include_rna=False, mask_modality="adt", rna_values=False),
    "F_adt_percell":     dict(mask_modality="both", rna_values=True, adt_binning="per_cell"),
    # added after notebook 02 (binding problem of fixed-panel tokens):
    "G_bound_maskadt":   dict(mask_modality="adt", rna_values=False, bind_values=True),
    "H_bound_adt_only":  dict(include_rna=False, mask_modality="adt", rna_values=False, bind_values=True),
    # added after notebook 04's readout result: with 25 % of proteins masked
    # the model predicts proteins from the other proteins; masking ALL
    # proteins leaves RNA as the only route (pure cross-modal prediction)
    "I_rnapres_to_all_adt": dict(mask_modality="adt", adt_mask_ratio=1.0, rna_values=False),
    "J_rnavals_to_all_adt": dict(mask_modality="adt", adt_mask_ratio=1.0, rna_values=True),
}

#: backbones of RQ3 (d_model = 64 throughout)
BACKBONES = {
    "std2":     {"name": "set_transformer", "n_layers": 2, "n_heads": 4},
    "std1":     {"name": "set_transformer", "n_layers": 1, "n_heads": 4},
    "looped1x4": {"name": "looped_set_transformer", "block_layers": 1, "n_loops": 4, "n_heads": 4},
    "std4":     {"name": "set_transformer", "n_layers": 4, "n_heads": 4},
}


def splitter(seed: int = 0) -> dict:
    return {"name": "donor_held_out", "val": 0.15, "test": 0.25, "seed": seed,
            "stratify_key": "cell_type", "min_groups": 3}


def make_dm(real: bool = False, seed: int = 0, sim: Optional[dict] = None, **arm) -> MultimodalDataModule:
    arm = {k: v for k, v in arm.items() if k not in ("rna_values", "adt_values", "bind_values")}
    if real:
        src = {"name": "h5ad", "path": str(REAL_PATH)}
        spl = {"name": "donor_held_out", "val": 0.25, "test": 0.25, "seed": seed, "min_groups": 3}
        labels = ("cell_type", "batch_id", "label_rna", "label_adt", "label_joint")
    else:
        src = {"name": "citeseq_synthetic", **SIM_BASE, **(sim or {}), "seed": seed}
        spl = splitter(seed)
        labels = ("cell_type", "batch_id")
    return MultimodalDataModule(source_cfg=src, splitter_cfg=spl, tokenizer_cfg=dict(TOK),
                                seed=seed, label_columns=labels, **DM_KW, **arm).setup()


def model_cfg(dm, backbone: str = "std2", rna_values: bool = True, adt_values: bool = True,
              d_model: int = 64, bind_values: bool = False) -> dict:
    return {"d_model": d_model,
            "stem": {"name": "mm_expression", "n_genes": "AUTO", "n_value_bins": "AUTO",
                     "adt_base": int(dm.adt_base), "rna_values": rna_values, "adt_values": adt_values,
                     "bind_values": bind_values},
            "backbone": dict(BACKBONES[backbone]),
            "heads": {"masked_value": {"name": "masked_value", "mode": "classification",
                                       "n_value_bins": "AUTO"}}}


def train(dm, mcfg, epochs: int = 10, lr: float = 1e-3, seed: int = 0, callbacks=None):
    from src.runners.pretrain import pretrain
    from src.utils.seed import seed_everything
    seed_everything(seed)
    cfg = {"model": mcfg, "execution": {"device": "cpu"},
           "train": {"epochs": epochs, "lr": lr, "warmup_steps": 20,
                     "early_stop_patience": 0, "restore_best": False}}
    model, _, hist = pretrain(cfg, dm=dm, callbacks=callbacks, save=False)
    return model, hist


def untrained(dm, mcfg, seed: int = 0):
    import torch
    from src.models import build_model
    torch.manual_seed(seed)
    return build_model(mcfg, n_genes=dm.vocab_size, n_value_bins=dm.n_value_bins,
                       n_classes=max(dm.n_classes, 2), n_batches=max(dm.n_batches, 2))


def n_params(model) -> int:
    return sum(p.numel() for p in model.backbone.parameters())


def _labels(dm, obs, col):
    if col == "cell_type":
        cmap = dm.label_maps["cell_type"]
    else:
        tr = dm.obs.iloc[dm.splits["train"]][col].astype(str)
        cmap = {v: i for i, v in enumerate(sorted(tr.unique()))}
    return np.array([cmap.get(v, -100) for v in obs[col].astype(str)])


def probe_all(Ztr, otr, Zte, ote, dm, seed=0) -> Dict[str, float]:
    from src.eval.metrics import library_size_leakage
    from src.eval.probes import linear_probe
    cols = [c for c in ("cell_type", "label_rna", "label_adt", "label_joint") if c in otr]
    out = {}
    for c in cols:
        key = "probe_f1" if c == "cell_type" else f"probe_f1_{c}"
        out[key] = linear_probe(Ztr, _labels(dm, otr, c), Zte, _labels(dm, ote, c),
                                seed=seed, n_boot=0)["macro_f1"]
    out["depth_r2"] = library_size_leakage(Zte, ote["library_size"].to_numpy())
    if "adt_library_size" in ote:
        out["adt_depth_r2"] = library_size_leakage(Zte, ote["adt_library_size"].to_numpy() + 1)
    return out


def scores(model, dm, fit="train", score="val", seed=0) -> Dict[str, float]:
    import torch
    from src.runners.pretrain import embed_split
    dev = torch.device("cpu")
    tr, te = embed_split(model, dm, fit, dev), embed_split(model, dm, score, dev)
    return probe_all(tr["Z"], tr["obs"], te["Z"], te["obs"], dm, seed)


def baseline_scores(dm, fit="train", score="val", seed=0) -> Dict[str, Dict[str, float]]:
    """PCA on RNA, PCA on protein (CLR), and a joint PCA (blocks scaled equally)."""
    from sklearn.decomposition import PCA
    out = {}
    blocks = {}
    for mod, k in (("rna", 30), ("adt", 15)):
        Xtr, otr = dm.dense_split(fit, mod)
        Xte, ote = dm.dense_split(score, mod)
        mu, sd = Xtr.mean(0), Xtr.std(0) + 1e-6
        k = min(k, Xtr.shape[1] - 1, Xtr.shape[0] - 1)
        pca = PCA(n_components=k, random_state=seed).fit((Xtr - mu) / sd)
        Ztr, Zte = pca.transform((Xtr - mu) / sd), pca.transform((Xte - mu) / sd)
        out[f"pca_{mod}"] = probe_all(Ztr, otr, Zte, ote, dm, seed)
        s = np.sqrt((Ztr ** 2).sum(1).mean())
        blocks[mod] = (Ztr / s, Zte / s, otr, ote)
    Ztr = np.concatenate([blocks["rna"][0], blocks["adt"][0]], 1)
    Zte = np.concatenate([blocks["rna"][1], blocks["adt"][1]], 1)
    out["pca_joint"] = probe_all(Ztr, blocks["rna"][2], Zte, blocks["rna"][3], dm, seed)
    return out


def masked_ce_by_modality(model, dm, split="val") -> Dict[str, float]:
    """Masked-token CE and accuracy, separately for RNA and protein tokens."""
    import torch
    import torch.nn.functional as F
    model.eval()
    acc = {"rna": [0.0, 0, 0.0], "adt": [0.0, 0, 0.0]}
    with torch.no_grad():
        for b in dm.loader(split, shuffle=False):
            st = model.backbone(model.stem(b), b.pad_mask)
            logits = model.heads["masked_value"].net(st)
            m = b.mask_positions
            is_adt = b.gene_ids >= dm.adt_base
            for mod, sel in (("rna", m & ~is_adt), ("adt", m & is_adt)):
                if sel.any():
                    lg, y = logits[sel], b.targets["value_bins"][sel]
                    acc[mod][0] += float(F.cross_entropy(lg, y, reduction="sum"))
                    acc[mod][1] += int(sel.sum())
                    acc[mod][2] += float((lg.argmax(-1) == y).sum())
    out = {}
    for mod, (s, n, c) in acc.items():
        if n:
            out[f"ce_{mod}"] = s / n
            out[f"acc_{mod}"] = c / n
    return out


def append_jsonl(path: Path, rec: Dict[str, Any]) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    with open(path, "a") as f:
        f.write(json.dumps(rec, default=float) + "\n")


def read_jsonl(path: Path):
    import pandas as pd
    if not Path(path).exists():
        return pd.DataFrame()
    return pd.DataFrame([json.loads(l) for l in open(path) if l.strip()])


def imputed_protein_profile(model, dm, split: str):
    """Mask EVERY protein token and read the model's predicted protein profile.

    Returns ``[n_cells, n_proteins]`` expected bin per protein, predicted from
    the RNA tokens alone (a cross-modal imputation).  This reads the
    information the masked-protein objective trains into the token states and
    head, instead of the mean-pooled embedding.
    """
    import dataclasses
    import torch
    model.eval()
    P = len(dm.adt_names)
    out = np.zeros((dm.splits[split].size, P), dtype=np.float32)
    with torch.no_grad():
        for b in dm.loader(split, shuffle=False, masked=False):
            adt = b.gene_ids >= dm.adt_base
            vb = b.value_bins.clone(); vb[adt] = 0
            b2 = dataclasses.replace(b, value_bins=vb, mask_positions=adt & b.pad_mask)
            st = model.backbone(model.stem(b2), b2.pad_mask)
            prob = torch.softmax(model.heads["masked_value"].net(st), -1)
            eb = (prob * torch.arange(prob.shape[-1], dtype=prob.dtype)).sum(-1)
            pid = (b.gene_ids - dm.adt_base).clamp(min=0)
            for r in range(b.batch_size):
                m = adt[r]
                out[b.meta["index"][r], pid[r, m].numpy()] = eb[r, m].numpy()
    return out


def readout_scores(model, dm, fit="train", score="val", seed=0) -> Dict[str, float]:
    """Probe the imputed protein profile (see ``imputed_protein_profile``)."""
    Ztr, Zte = imputed_protein_profile(model, dm, fit), imputed_protein_profile(model, dm, score)
    mu, sd = Ztr.mean(0), Ztr.std(0) + 1e-6
    otr = dm.obs.iloc[dm.splits[fit]].reset_index(drop=True)
    ote = dm.obs.iloc[dm.splits[score]].reset_index(drop=True)
    return probe_all((Ztr - mu) / sd, otr, (Zte - mu) / sd, ote, dm, seed)
