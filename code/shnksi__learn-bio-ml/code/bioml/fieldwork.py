"""Real-data field labs. Run via python fieldwork.py sequence or cells."""
import gzip
from itertools import product
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

from .common import batches, fit_binary, logits, tensor
from .data import ROOT

BASES = "ACGT"
COMPLEMENT = str.maketrans(BASES, "TGCA")


def canonical(s):
    return min(s, s.translate(COMPLEMENT)[::-1])


def words(s, k):
    return (canonical(s[i:i+k]) for i in range(len(s)-k+1))


def spectrum(seqs, k):
    vocab = sorted({canonical("".join(p)) for p in product(BASES, repeat=k)})
    index = {word: i for i, word in enumerate(vocab)}
    x = np.zeros((len(seqs), len(index)), dtype="float32")
    for row, seq in enumerate(seqs):
        x[row] = np.bincount([index[w] for w in words(seq, k)], minlength=len(index)) / (len(seq)-k+1)
    return x


def sequence(c, word_length=4):
    train, dev = [], []
    for label, accession in enumerate(["NC_000932.1", "NC_001879.2"]):
        with gzip.open(ROOT / "data" / (accession+".fa.gz"), "rt") as f:
            next(f)
            seq = "".join(line.strip() for line in f)
        for block, start in enumerate(range(0, len(seq), 4096)):
            region = seq[start:start+4096]
            partition = dev if block % 5 == 2 else train
            for i in range(0, len(region)-127, 128):
                window = region[i:i+128]
                if set(window) <= set(BASES):
                    partition.append((window, label))
    seen = {k for s, _ in train for k in words(s, 25)}
    valid = [(s, y) for s, y in dev if not any(w in seen for w in words(s, 25))]
    x, y = zip(*train)
    v, truth = zip(*valid)
    truth = np.asarray(truth)
    report = {"train_windows": len(x), "dev_before_exclusion": len(dev), "dev_after_exclusion": len(v),
              "dev_windows_per_reference": np.bincount(truth).tolist()}
    for k in [1, word_length]:
        a, b = spectrum(x, k), spectrum(v, k)
        mean, scale = a.mean(0), a.std(0).clip(1e-5)
        model = nn.Linear(a.shape[1], 1)
        fit_binary(model, (a-mean)/scale, np.array(y), c.device, c.steps(14), c.seed)
        pred = logits(model, (b-mean)/scale, c.device) >= 0
        report[f"k{k}_balanced_accuracy"] = float(np.mean([(pred[truth == i] == i).mean() for i in (0, 1)]))
    report["word_balanced_accuracy"] = report[f"k{word_length}_balanced_accuracy"]
    return report


def cells(c, bottleneck=24):
    with np.load(ROOT / "data" / "pbmc_panel.npz") as dataset:
        counts, train = dataset["counts"], dataset["train"]
    # Binomial split creates two disjoint sets of observed molecules.
    a = c.rng.binomial(counts, .5).astype("float32")
    b = (counts-a).astype("float32")
    prior = b[train].sum(0) + 1
    prior /= prior.sum()
    def features(view):
        return np.log1p(1000*view / view.sum(1, keepdims=True).clip(1)).astype("float32")
    x, y = tensor(features(a), c.device), tensor(b, c.device)
    d = a.shape[1]
    model = nn.Sequential(nn.Linear(d, 64), nn.GELU(), nn.Linear(64, bottleneck), nn.GELU(), nn.Linear(bottleneck, d)).to(c.device)
    opt = torch.optim.AdamW(model.parameters(), lr=.003)
    rows = np.flatnonzero(train)
    for _ in range(c.steps(18)):
        for idx in batches(len(rows), 96, c.rng):
            sel = tensor(rows[idx], c.device)
            logp = F.log_softmax(model(x[sel]), dim=1)
            loss = -(logp*y[sel]).sum() / y[sel].sum().clamp_min(1)
            opt.zero_grad()
            loss.backward()
            opt.step()
    target = b[~train]
    def nll(logp):
        return float(-(target*logp).sum()/target.sum())
    smooth = a[~train]+15*prior
    smooth /= smooth.sum(1, keepdims=True)
    with torch.no_grad():
        pred = F.log_softmax(model(x[tensor(np.flatnonzero(~train), c.device)]), dim=1).cpu().numpy()
    return {"train_cells": int(train.sum()), "dev_cells": int((~train).sum()), "genes": d,
            "prior_nats_per_molecule": nll(np.log(prior)), "smoothed_observed_nats": nll(np.log(smooth)),
            "learned_nats": nll(pred), "donors": 1}
