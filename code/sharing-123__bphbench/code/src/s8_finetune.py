"""Step 8: fine-tune Geneformer V1-10M for lineage classification on CPU.

  * Internal: 3-fold donor-grouped stratified CV inside D (S1-S4).
  * External: train on D, test on E (S5, a different platform), never used for early stopping.
  * Control: identical architecture trained from random initialisation (does pre-training matter?).
Inputs are the top-`LEN` rank tokens (prefix of the stored 512-token encodings). Training cells are
class-capped for CPU speed; the cap, epochs and learning rate are fixed in advance (no tuning on E).
Usage: python -m src.s8_finetune <cv0|cv1|cv2|ext_pre|ext_scratch|agg>  (run the five jobs in parallel, then agg)
"""
import json
import pickle
import sys
import time

import anndata as ad
import numpy as np
import pandas as pd
import torch
from sklearn.metrics import balanced_accuracy_score, f1_score
from sklearn.model_selection import StratifiedGroupKFold
from transformers import BertConfig, BertForSequenceClassification

from .common import H5AD, OUT
from .gf import MODEL_DIR

LEN, EPOCHS, LR, BS = 128, 2, 5e-5, 32
CAP_PER_CLASS, EVAL_CAP = 600, 6000
EXTERNAL = "S5"
SEED = 0


def pad_batch(seqs, ids):
    L = max(1, max(len(seqs[i]) for i in ids))
    x = torch.zeros((len(ids), L), dtype=torch.long)
    for r, i in enumerate(ids):
        s = seqs[i][:LEN]
        x[r, : len(s)] = torch.from_numpy(s)
    return x, (x != 0).long()


def make_model(n_labels, pretrained):
    if pretrained:
        return BertForSequenceClassification.from_pretrained(MODEL_DIR, num_labels=n_labels)
    cfg = BertConfig.from_pretrained(MODEL_DIR)
    cfg.num_labels = n_labels
    return BertForSequenceClassification(cfg)


def train(model, seqs, y, idx, class_w, log):
    torch.manual_seed(SEED)
    opt = torch.optim.AdamW(model.parameters(), lr=LR, weight_decay=0.001)
    steps = EPOCHS * int(np.ceil(len(idx) / BS))
    sched = torch.optim.lr_scheduler.LambdaLR(opt, lambda s: min(1.0, (s + 1) / (0.1 * steps)) * max(0.0, 1 - s / steps))
    lossf = torch.nn.CrossEntropyLoss(weight=class_w)
    model.train()
    rng = np.random.default_rng(SEED)
    t0, step = time.time(), 0
    for ep in range(EPOCHS):
        perm = rng.permutation(idx)
        for b in range(0, len(perm), BS):
            ids = perm[b : b + BS]
            x, m = pad_batch(seqs, ids)
            loss = lossf(model(input_ids=x, attention_mask=m).logits, torch.from_numpy(y[ids]))
            loss.backward()
            torch.nn.utils.clip_grad_norm_(model.parameters(), 1.0)
            opt.step(); sched.step(); opt.zero_grad()
            step += 1
            if step % 20 == 0:
                log(f"  step {step}/{steps} loss {loss.item():.3f} ({time.time()-t0:.0f}s)")
    return model


@torch.inference_mode()
def predict(model, seqs, idx):
    model.eval()
    order = idx[np.argsort([len(seqs[i]) for i in idx])]
    out = {}
    for b in range(0, len(order), 64):
        ids = order[b : b + 64]
        x, m = pad_batch(seqs, ids)
        for i, p in zip(ids, model(input_ids=x, attention_mask=m).logits.argmax(-1).numpy()):
            out[i] = int(p)
    return np.array([out[i] for i in idx])


def cap_per_class(idx, y, cap, rng):
    keep = []
    for c in np.unique(y[idx]):
        ci = idx[y[idx] == c]
        keep.extend(rng.choice(ci, size=min(cap, len(ci)), replace=False))
    return np.array(sorted(keep))


def metrics(y, p):
    return dict(macro_f1=f1_score(y, p, average="macro"), bal_acc=balanced_accuracy_score(y, p), n=len(y))


def setup(tok_len):
    a = ad.read_h5ad(H5AD / "combined.h5ad", backed="r")
    tk = pickle.load(open(OUT / f"gf_tokens_L{tok_len}.pkl", "rb"))
    seqs = tk["seqs"]
    obs = a.obs.iloc[: len(seqs)]
    classes = sorted(c for c in obs.lineage.unique() if c != "ambiguous")
    cmap = {c: i for i, c in enumerate(classes)}
    y = np.array([cmap.get(c, -1) for c in obs.lineage.values])
    D = np.flatnonzero((y >= 0) & (obs.study != EXTERNAL).values)
    E = np.flatnonzero((y >= 0) & (obs.study == EXTERNAL).values)
    return seqs, obs, classes, y, D, E


def run_job(job, tok_len=512):
    """job in {cv0,cv1,cv2,ext_pre,ext_scratch}; each job is independent so they can run in parallel."""
    log = lambda s: print(s, flush=True)
    torch.set_num_threads(8)
    seqs, obs, classes, y, D, E = setup(tok_len)
    donors = obs.donor.values
    rng = np.random.default_rng(SEED)

    def weights(tr):
        cnt = np.bincount(y[tr], minlength=len(classes)).astype(float)
        w = 1 / np.sqrt(np.maximum(cnt, 1))
        return torch.tensor(w / w.mean(), dtype=torch.float32)

    if job.startswith("cv"):
        f = int(job[2:])
        skf = StratifiedGroupKFold(n_splits=3, shuffle=True, random_state=SEED)
        tr_i, te_i = list(skf.split(D, y[D], donors[D]))[f]
        tr = cap_per_class(D[tr_i], y, CAP_PER_CLASS, rng)
        te = D[te_i]
        te = te if len(te) <= EVAL_CAP else np.sort(rng.choice(te, EVAL_CAP, replace=False))
        pre, name = True, "Geneformer fine-tuned"
    else:
        tr = cap_per_class(D, y, CAP_PER_CLASS, rng)
        te = E if len(E) <= EVAL_CAP else np.sort(rng.choice(E, EVAL_CAP, replace=False))
        pre = job == "ext_pre"
        name = "Geneformer fine-tuned" if pre else "Geneformer from scratch (no pre-training)"
    log(f"[{job}] {name}: train {len(tr)} test {len(te)} classes {classes}")
    m = train(make_model(len(classes), pre), seqs, y, tr, weights(tr), log)
    p = predict(m, seqs, te)
    labs = np.unique(y[te])
    res = dict(job=job, method=name, **metrics(y[te], p),
               per_class=dict(zip([classes[i] for i in labs], f1_score(y[te], p, labels=labs, average=None).round(3).tolist())))
    json.dump(res, open(OUT / f"ft_{job}.json", "w"), indent=1)
    log(str(res))


def aggregate():
    cv = [json.load(open(OUT / f"ft_cv{f}.json")) for f in range(3)]
    ext = [json.load(open(OUT / f"ft_{j}.json")) for j in ("ext_pre", "ext_scratch")]
    pd.DataFrame([{k: v for k, v in r.items() if k != "per_class"} for r in cv]).to_csv(OUT / "finetune_internal_cv.csv", index=False)
    pd.DataFrame([{k: v for k, v in r.items() if k != "per_class"} for r in ext]).to_csv(OUT / "finetune_external.csv", index=False)
    json.dump({r["method"]: r["per_class"] for r in ext}, open(OUT / "finetune_external_per_class.json", "w"), indent=1)
    f1 = np.array([r["macro_f1"] for r in cv])
    print("Internal 3-fold macro-F1: %.3f +- %.3f" % (f1.mean(), f1.std(ddof=1)))
    for r in ext:
        print(r["method"], round(r["macro_f1"], 3), round(r["bal_acc"], 3))


if __name__ == "__main__":
    a = sys.argv[1] if len(sys.argv) > 1 else "agg"
    if a == "agg":
        aggregate()
    else:
        for j in a.split(","):  # several jobs can be queued in one process: cv0,cv1,ext_scratch
            run_job(j)
