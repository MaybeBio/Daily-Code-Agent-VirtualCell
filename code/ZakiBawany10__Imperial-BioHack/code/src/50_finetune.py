"""Packet C (Finn) — C2: fine-tune Geneformer, Healthy vs CD_inflamed, on Modal.

    modal run src/50_finetune.py::tokenize        # CPU, 1 h timeout (once)
    modal run src/50_finetune.py::finetune        # A10G, 2 h timeout, resumable per epoch

Design (see docs/packet_C_models.md, C2):
- Cells: fibroblast + macrophage subset made by src/modal_app.py::make_subset (cap 300/donor/group).
- Train Healthy (0) vs CD_inflamed (1). CD_uninflamed (-1) is never trained on; scored afterwards.
- Split BY DONOR: ~22% of donors held out, drawn separately within each class so both classes
  are in the test set. Pooled fibroblast + macrophage training; metrics per cell type.
- Class-weighted cross-entropy (232 healthy vs 64 inflamed donors).
- helical's train() has no per-epoch hook, so we call it one epoch at a time and save a
  checkpoint + metrics to the volume after each epoch. A rerun resumes from the last epoch.
"""
import json
import os

import modal

VOL_DIR = "/vol"
SUBSET_PATH = f"{VOL_DIR}/data/subset_fibro_macro.h5ad"
TOK_DIR = f"{VOL_DIR}/data/tokenized_gf6L"
RUN_DIR = f"{VOL_DIR}/runs/ft_gf6L"
MODEL_NAME = "gf-6L-10M-i2048"
LABELS = {"Healthy": 0, "CD_inflamed": 1, "CD_uninflamed": -1}
TEST_FRAC = 0.22
SEED = 0
EPOCHS = 4
LR = 5e-5
BATCH = 24
FREEZE = 2

app = modal.App("biohack-c-finetune")
vol = modal.Volume.from_name("biohack", create_if_missing=True)
image = (
    modal.Image.debian_slim(python_version="3.11")
    .apt_install("git", "curl")
    .pip_install("helical", extra_index_url="https://download.pytorch.org/whl/cu128")
    .pip_install("scanpy", "scikit-learn")
    .env({"HF_HOME": f"{VOL_DIR}/hf_cache"})
)


@app.function(image=image, volumes={VOL_DIR: vol}, timeout=3600, cpu=8, memory=32768)
def tokenize():
    """Tokenise the subset once (raw counts, Ensembl IDs) and save to the volume."""
    import anndata as ad
    import numpy as np
    from helical.models.geneformer import Geneformer, GeneformerConfig

    if os.path.exists(f"{TOK_DIR}/dataset_info.json"):
        print("already tokenised:", TOK_DIR)
        return
    a = ad.read_h5ad(SUBSET_PATH)
    a.obs["label"] = a.obs["condition"].astype(str).map(LABELS).astype(int)
    a.obs["cell_id"] = np.arange(a.n_obs)
    a.obs["donor"] = a.obs["individual_id"].astype(str)
    a.obs["cond"] = a.obs["condition"].astype(str)
    a.obs["grp"] = a.obs["group"].astype(str)
    cfg = GeneformerConfig(
        model_name=MODEL_NAME, device="cpu", nproc=8, batch_size=BATCH,
        custom_attr_name_dict={k: k for k in ("label", "cell_id", "donor", "cond", "grp")},
    )
    gf = Geneformer(cfg)
    # Atlas Ensembl IDs are already unique (recon). helical's duplicate-collapse step rebuilds the
    # AnnData without var['ensembl_id'] (KeyError), so: keep only genes in Geneformer's vocab and
    # switch the collapse off.
    a.var_names = a.var["ensembl_id"].values
    in_vocab = a.var["ensembl_id"].isin(set(gf.tk.gene_token_dict))
    print(f"genes in Geneformer vocab: {in_vocab.sum()} of {a.n_vars}")
    a = a[:, in_vocab.values].copy()
    gf.tk.collapse_gene_ids = False
    ds = gf.process_data(a, gene_names="ensembl_id", use_raw_counts=True)
    ds.save_to_disk(TOK_DIR)
    vol.commit()
    print(ds)
    lens = np.array(ds["length"])
    print(f"tokenised {len(ds)} of {a.n_obs} cells; length median {np.median(lens):.0f}, "
          f"max {lens.max()}")


def donor_split(meta):
    """Hold out ~TEST_FRAC of donors within each class (so both classes are in test)."""
    import numpy as np

    rng = np.random.default_rng(SEED)
    train_lab = meta[meta.label >= 0]
    donor_cls = train_lab.groupby("donor")["label"].first()
    test = []
    for cls in (0, 1):
        ds = np.array(sorted(donor_cls[donor_cls == cls].index))
        n = max(1, int(round(TEST_FRAC * len(ds))))
        test.extend(rng.choice(ds, n, replace=False))
    return set(test)


def evaluate(meta, prob):
    """Cell- and donor-level AUROC / balanced accuracy per cell type, plus CD_uninflamed check."""
    import numpy as np
    from sklearn.metrics import balanced_accuracy_score, roc_auc_score

    m = meta.copy()
    m["p_cd"] = prob
    out = {}
    test = m[m.split == "test"]
    for grp, g in list(test.groupby("grp")) + [("pooled", test)]:
        r = {"n_cells": int(len(g)), "n_donors": int(g.donor.nunique()),
             "n_donors_cd": int(g[g.label == 1].donor.nunique())}
        if g.label.nunique() == 2:
            r["auroc_cell"] = float(roc_auc_score(g.label, g.p_cd))
            r["bal_acc_cell"] = float(balanced_accuracy_score(g.label, g.p_cd > 0.5))
            d = g.groupby("donor").agg(label=("label", "first"), p=("p_cd", "mean"))
            if d.label.nunique() == 2:
                r["auroc_donor"] = float(roc_auc_score(d.label, d.p))
        out[grp] = r
    # Where do held-out conditions score? (CD_uninflamed should sit between the two)
    unl = m[(m.split == "test") | (m.label == -1)]
    out["mean_p_cd_by_condition"] = {
        f"{grp}|{c}": float(v) for (grp, c), v in unl.groupby(["grp", "cond"]).p_cd.mean().items()
    }
    return out


@app.function(image=image, volumes={VOL_DIR: vol}, gpu="A10G", timeout=7200, memory=32768)
def finetune(epochs: int = EPOCHS):
    import numpy as np
    import pandas as pd
    import torch
    from datasets import load_from_disk
    from helical.models.geneformer import GeneformerConfig, GeneformerFineTuningModel
    from scipy.special import softmax

    os.makedirs(RUN_DIR, exist_ok=True)
    ds = load_from_disk(TOK_DIR)
    meta = pd.DataFrame({k: ds[k] for k in ("label", "cell_id", "donor", "cond", "grp")})

    split_path = f"{RUN_DIR}/split.csv"
    if os.path.exists(split_path):
        test_donors = set(pd.read_csv(split_path).query("split == 'test'").donor.astype(str))
    else:
        test_donors = donor_split(meta)
    meta["split"] = np.where(meta.label < 0, "uninflamed",
                             np.where(meta.donor.isin(test_donors), "test", "train"))
    meta.groupby("donor").split.first().reset_index().to_csv(split_path, index=False)
    assert not set(meta[meta.split == "train"].donor) & set(meta[meta.split == "test"].donor)
    print(meta.groupby(["split", "grp", "cond"]).agg(cells=("donor", "size"),
                                                     donors=("donor", "nunique")).to_string())

    idx = {s: np.where(meta.split == s)[0] for s in ("train", "test", "uninflamed")}
    train_ds = ds.select(idx["train"]).shuffle(seed=SEED)
    eval_idx = np.concatenate([idx["test"], idx["uninflamed"]])
    eval_ds = ds.select(eval_idx)
    eval_meta = meta.iloc[eval_idx].reset_index(drop=True)

    # class weights: inverse frequency over training cells
    n = np.bincount(meta.label[meta.split == "train"], minlength=2).astype(float)
    w = torch.tensor(n.sum() / (2 * n), dtype=torch.float32, device="cuda")
    print("class counts", n, "weights", w.tolist())

    cfg = GeneformerConfig(model_name=MODEL_NAME, device="cuda", batch_size=BATCH)
    model = GeneformerFineTuningModel(cfg, "classification", output_size=2)

    state_path = f"{RUN_DIR}/state.json"
    state = json.load(open(state_path)) if os.path.exists(state_path) else {"epochs_done": 0,
                                                                              "history": []}
    if state["epochs_done"] > 0:
        model.load_model(f"{RUN_DIR}/ckpt_last")
        print("resumed from epoch", state["epochs_done"])

    for ep in range(state["epochs_done"], epochs):
        model.train(train_dataset=train_ds, optimizer_params={"lr": LR},
                    loss_function=torch.nn.CrossEntropyLoss(weight=w),
                    label="label", epochs=1, freeze_layers=FREEZE)
        logits = model.get_outputs(eval_ds, silent=True)
        prob = softmax(logits, axis=1)[:, 1]
        metrics = evaluate(eval_meta, prob)
        model.save_model(f"{RUN_DIR}/ckpt_last")
        model.save_model(f"{RUN_DIR}/ckpt_ep{ep + 1}")
        pd.DataFrame({**{c: eval_meta[c] for c in eval_meta.columns}, "p_cd": prob}).to_csv(
            f"{RUN_DIR}/preds_ep{ep + 1}.csv", index=False)
        state["epochs_done"] = ep + 1
        state["history"].append({"epoch": ep + 1, **metrics})
        json.dump(state, open(state_path, "w"), indent=1)
        vol.commit()
        print(f"== epoch {ep + 1}:", json.dumps(metrics, indent=1))
    return state


@app.local_entrypoint()
def main(epochs: int = EPOCHS):
    tokenize.remote()
    state = finetune.remote(epochs)
    print(json.dumps(state["history"][-1], indent=1))
