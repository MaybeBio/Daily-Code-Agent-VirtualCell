"""Test and train any of the six learner-built frontier bio-AI primitives on real data."""
import argparse
import json
from pathlib import Path
import sys

import numpy as np
import torch
import torch.nn.functional as F

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
import builders
from bioml.attention import LoRALinear as RefLoRA, SequenceTransformer as RefTransformer, pretrain_lm, VOCAB_AA
from bioml.common import batches, classifier, fit_binary, logits, sigmoid, tensor
from bioml.data import development, load_dna, load_folds, load_pbmc, load_proteins, pool
from bioml.genomics import RC_INDEX, RCEquivariantCNN as RefCNN, one_hot_dna, rc_one_hot
from bioml.singlecell import CountVAE as RefVAE
from bioml.structure import EGNNLayer as RefEGNN, _random_so3
from course import run


def reference_epoch(model, optimizer, x, y, minibatches):
    model.train()
    total = 0.0
    for idx in minibatches:
        loss = F.binary_cross_entropy_with_logits(model(x[idx]).flatten(), y[idx])
        optimizer.zero_grad(set_to_none=True)
        loss.backward()
        optimizer.step()
        total += float(loss.detach()) * len(idx)
    return total / len(x)


def build_trainer(c, reference):
    fn = reference_epoch if reference else builders.train_epoch
    probe = torch.nn.Linear(1, 1, bias=False).to(c.device)
    with torch.no_grad():
        probe.weight.fill_(1.0)
    x = tensor(np.array([[0.], [0.], [2.]], dtype="float32"), c.device)
    y = torch.zeros(3, device=c.device)
    val = fn(probe, torch.optim.SGD(probe.parameters(), lr=0), x, y,
             [torch.arange(2, device=c.device), torch.arange(2, 3, device=c.device)])
    np.testing.assert_allclose(float(val), (2 * np.log(2) + np.logaddexp(0, 2)) / 3, rtol=1e-5)

    x, y, _, v, vy, mice = development()
    model = classifier(x.shape[1]).to(c.device)
    train_x, train_y = tensor(x, c.device), tensor(y.astype("float32"), c.device)
    opt = torch.optim.AdamW(model.parameters(), lr=.003)
    history = []
    for _ in range(c.steps(12)):
        groups = [tensor(i, c.device) for i in batches(len(x), 64, c.rng)]
        history.append(float(fn(model, opt, train_x, train_y, groups)))
    assert history[-1] < history[0] or len(history) == 1, "Loss did not fall over the run."
    p, truth, _ = pool(sigmoid(logits(model, v, c.device)), vy, mice)
    return {"epoch_loss": history, "dev_mouse_brier": float(np.mean((p - truth) ** 2))}


def build_transformer(c, reference):
    cls = RefTransformer if reference else builders.SequenceTransformer
    model = cls(VOCAB_AA + 1, 16, 4).to(c.device)
    ids = torch.arange(10, device=c.device).repeat(3, 1)
    h = model(ids)
    assert h.shape == (3, 10, 16) and model.decode(h).shape == (3, 10, 20), "Check token and channel dimensions."
    model.eval()
    with torch.no_grad():
        base = model(ids)[0]
        changed = ids.clone()
        changed[1:] = 0
        torch.testing.assert_close(model(changed)[0], base)
    tokens, _, _, is_dev, _ = load_proteins()
    _, stats = pretrain_lm(tokens[~is_dev], tokens[is_dev], c, factory=lambda: cls(VOCAB_AA + 1, 32, 4))
    return stats


def build_dnacnn(c, reference):
    cls = RefCNN if reference else builders.RCEquivariantCNN
    model = cls(24, 7).to(c.device)
    probe = torch.zeros((4, 4, 32), device=c.device)
    bases = torch.randint(0, 4, (4, 32), device=c.device)
    probe.scatter_(1, bases.unsqueeze(1), 1.0)
    model.eval()
    with torch.no_grad():
        out = model(probe)
        assert out.shape == (4, 1), f"Expected [4, 1], got {tuple(out.shape)}"
        rc_err = float((out - model(rc_one_hot(probe))).abs().max())
        assert rc_err < 1e-5, f"Model is not reverse-complement invariant (max diff {rc_err})"
    seqs, labels, blocks = load_dna()
    dev_mask = (blocks % 5) == 2
    tr_oh, dv_oh = one_hot_dna(seqs[~dev_mask]), one_hot_dna(seqs[dev_mask])
    fit_binary(model, tr_oh, labels[~dev_mask], c.device, c.steps(12), c.seed, lr=0.003)
    dv_z = logits(model, dv_oh, c.device)
    ok = (dv_z >= 0) == labels[dev_mask]
    return {
        "rc_invariance_error": rc_err,
        "dev_balanced_accuracy": float(np.mean([ok[labels[dev_mask] == k].mean() for k in (0, 1)])),
    }


def build_countvae(c, reference):
    cls = RefVAE if reference else builders.CountVAE
    model = cls(genes=128, latent=16, hidden=64).to(c.device)
    counts, _, train = load_pbmc()
    a = c.rng.binomial(counts, 0.5).astype("float32")
    b = (counts - a).astype("float32")
    x_log = np.log1p(1000.0 * a / a.sum(1, keepdims=True).clip(1.0)).astype("float32")
    probe_x = tensor(x_log[:8], c.device)
    probe_y = tensor(b[:8], c.device)
    log_rho, mu, logvar = model(probe_x)
    assert log_rho.shape == (8, 128) and mu.shape == (8, 16) and logvar.shape == (8, 16)
    torch.testing.assert_close(log_rho.exp().sum(dim=-1), torch.ones(8, device=c.device), atol=1e-4, rtol=1e-4)
    loss0, _ = model.loss(probe_x, probe_y)
    assert loss0.shape == () and loss0.requires_grad

    opt = torch.optim.AdamW(model.parameters(), lr=0.003)
    tx, ty = tensor(x_log, c.device), tensor(b, c.device)
    rows = np.flatnonzero(train)
    for _ in range(c.steps(12)):
        model.train()
        for idx in batches(len(rows), 96, c.rng):
            sel = tensor(rows[idx], c.device)
            loss, _ = model.loss(tx[sel], ty[sel])
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
    model.eval()
    with torch.no_grad():
        dev_logp, _, _ = model(tx[tensor(np.flatnonzero(~train), c.device)])
        target = b[~train]
        dev_nats = float(-(target * dev_logp.cpu().numpy()).sum() / target.sum())
    return {"dev_nats_per_molecule": dev_nats}


def build_egnn(c, reference):
    cls = RefEGNN if reference else builders.EGNNLayer
    layer = cls(32).to(c.device)
    # Put non-zero weights on coord_mlp so equivariance test is non-trivial even before training!
    for m in layer.modules():
        if isinstance(m, torch.nn.Linear) and m.out_features == 1:
            torch.nn.init.normal_(m.weight, std=0.05)
    layer.eval()
    xyz, _, _ = load_folds()
    x = tensor(xyz[:12], c.device)
    h = torch.randn((12, 5, 32), device=c.device)
    rot = tensor(_random_so3(), c.device)
    shift = tensor(np.array([5.2, -3.1, 2.7], dtype="float32"), c.device)
    with torch.no_grad():
        h1, x1 = layer(h, x)
        h2, x2 = layer(h, x @ rot + shift)
        assert h1.shape == h.shape and x1.shape == x.shape
        h_err = float((h1 - h2).abs().max())
        x_err = float((x2 - (x1 @ rot + shift)).abs().max())
        assert h_err < 1e-4, f"Node features not SE(3)-invariant: {h_err}"
        assert x_err < 1e-4, f"Coordinates not SE(3)-equivariant: {x_err}"
    return {"node_invariance_error": h_err, "coord_equivariance_error_angstrom": x_err}


def build_lora(c, reference):
    cls = RefLoRA if reference else builders.LoRALinear
    base = torch.nn.Linear(16, 24).to(c.device)
    base_snapshot = base.weight.detach().clone()
    h = torch.randn((5, 16), device=c.device)
    expected = base(h).detach()
    wrapped = cls(base, rank=4).to(c.device)
    # 1. Exact identity preservation at initialization
    torch.testing.assert_close(wrapped(h), expected, atol=1e-5, rtol=1e-5)
    # 2. Base weights must be frozen; only adapter weights trainable
    assert not any(p.requires_grad for p in wrapped.base.parameters()), "Base linear weights must be frozen."
    trainable = sum(p.numel() for p in wrapped.parameters() if p.requires_grad)
    assert trainable == 4 * 16 + 24 * 4, f"Expected 160 trainable adapter params, got {trainable}"
    # 3. One gradient step changes output without changing base weight
    opt = torch.optim.SGD([p for p in wrapped.parameters() if p.requires_grad], lr=0.1)
    loss = (wrapped(h) - 1.0).pow(2).mean()
    loss.backward()
    opt.step()
    torch.testing.assert_close(wrapped.base.weight, base_snapshot)
    return {"trainable_params": int(trainable), "post_step_delta": float((wrapped(h) - expected).detach().abs().max())}


PROJECTS = {
    "trainer": build_trainer,
    "transformer": build_transformer,
    "dnacnn": build_dnacnn,
    "countvae": build_countvae,
    "egnn": build_egnn,
    "lora": build_lora,
}


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("project", choices=list(PROJECTS))
    p.add_argument("--reference", action="store_true")
    p.add_argument("--device", choices=["auto", "mps", "cpu"], default="auto")
    p.add_argument("--seed", type=int, default=17)
    p.add_argument("--epochs", type=int)
    p.add_argument("--out", type=Path)
    args = p.parse_args()
    args.lab = "build-" + args.project
    args.out = args.out or ROOT / "runs" / (args.lab + ("-reference" if args.reference else "-learner"))
    entry = PROJECTS[args.project]
    try:
        print(json.dumps(run(args, (args.lab, lambda c: entry(c, args.reference))), indent=2))
    except NotImplementedError as ex:
        sys.exit(str(ex))
