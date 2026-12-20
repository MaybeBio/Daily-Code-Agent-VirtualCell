"""Experiments 11–12. Spatial tissue graphs and multi-modal single-cell contrastive alignment."""
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

from .common import batches, dual_loss, tensor
from .data import load_pbmc


def slides(rng, n, cells=48):
    coord = rng.uniform(-1, 1, (n, cells, 2)).astype("float32")
    signals = rng.normal(size=(n, cells, 3)).astype("float32")
    adj = adjacency(coord)
    label = ((adj @ signals)[:, :, 0] + .12 * signals[:, :, 1] > 0).astype("float32")
    return coord, signals, label


def adjacency(x, neighbors_count=5):
    distance = ((x[:, :, None] - x[:, None, :]) ** 2).sum(-1)
    diag = np.arange(x.shape[1])
    distance[:, diag, diag] = np.inf
    neighbors = np.argsort(distance, axis=-1)[:, :, :neighbors_count]
    edges = np.zeros_like(distance)
    np.put_along_axis(edges, neighbors, 1 / neighbors_count, axis=2)
    return edges


class GraphNet(nn.Module):
    def __init__(self):
        super().__init__()
        self.network = nn.Sequential(nn.Linear(6, 24), nn.SiLU(), nn.Linear(24, 1))

    def forward(self, x, edges):
        return self.network(torch.cat([x, edges @ x], -1)).squeeze(-1)


def spatial(c, neighbors=5):
    """Experiment 11. Spatial k-NN message passing with rotation, permutation, and edge-scramble tests."""
    coord, x, y = slides(c.rng, 64)
    vc, vx, vy = slides(c.rng, 24)
    graph = tensor(adjacency(coord, neighbors), c.device)
    x, y = tensor(x, c.device), tensor(y, c.device)
    model = GraphNet().to(c.device)
    opt = torch.optim.AdamW(model.parameters(), lr=.015)
    for _ in range(c.steps(100)):
        loss = F.binary_cross_entropy_with_logits(model(x, graph), y)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()
    vx = tensor(vx, c.device)
    vg = tensor(adjacency(vc, neighbors), c.device)
    with torch.no_grad():
        normal = model(vx, vg)
        rotated = vc @ np.array([[0., -1.], [1., 0.]], dtype="float32")
        rigid = model(vx, tensor(adjacency(rotated, neighbors), c.device))
        shuffled = model(vx, vg[:, :, tensor(c.rng.permutation(vc.shape[1]), c.device)])
        order = c.rng.permutation(vc.shape[1])
        reindexed = model(vx[:, order], tensor(adjacency(vc[:, order], neighbors), c.device))
    return {
        "new_slide_accuracy": float(((normal.cpu().numpy() > 0) == vy).mean()),
        "shuffled_neighbors_accuracy": float(((shuffled.cpu().numpy() > 0) == vy).mean()),
        "rotation_max_error": float((normal - rigid).abs().max()),
        "permutation_max_error": float((normal[:, order] - reindexed).abs().max()),
    }


def contrastive(c, temperature=0.15):
    """Experiment 12. Multi-modal contrastive alignment across disjoint 64-gene views of real PBMC3k cells."""
    counts, _, train = load_pbmc()
    log_expr = np.log1p(1000.0 * counts / counts.sum(1, keepdims=True).clip(1.0)).astype("float32")
    # Disjoint feature modalities (even vs odd genes) for the same cells — analogous to CITE-seq / Multiome.
    tr_a, tr_b = log_expr[train, 0::2], log_expr[train, 1::2]
    dv_a, dv_b = log_expr[~train, 0::2], log_expr[~train, 1::2]

    ma, sa = tr_a.mean(0), tr_a.std(0).clip(1e-5)
    mb, sb = tr_b.mean(0), tr_b.std(0).clip(1e-5)
    tr_a, dv_a = (tr_a - ma) / sa, (dv_a - ma) / sa
    tr_b, dv_b = (tr_b - mb) / sb, (dv_b - mb) / sb

    d = tr_a.shape[1]
    enc_a = nn.Sequential(nn.Linear(d, 64), nn.GELU(), nn.Linear(64, 24)).to(c.device)
    enc_b = nn.Sequential(nn.Linear(d, 64), nn.GELU(), nn.Linear(64, 24)).to(c.device)
    opt = torch.optim.AdamW(list(enc_a.parameters()) + list(enc_b.parameters()), lr=0.003)

    ta, tb = tensor(tr_a, c.device), tensor(tr_b, c.device)
    last_loss = 0.0
    for _ in range(c.steps(24)):
        enc_a.train()
        enc_b.train()
        for idx in batches(len(tr_a), 64, c.rng):
            if len(idx) < 8:
                continue
            sel = tensor(idx, c.device)
            loss = dual_loss(enc_a(ta[sel]), enc_b(tb[sel]), temperature=temperature)
            opt.zero_grad(set_to_none=True)
            loss.backward()
            opt.step()
            last_loss = float(loss.detach())

    # Evaluate cross-modal retrieval in fixed pools of 32 held-out cells (same donor — single-donor caveat applies!).
    enc_a.eval()
    enc_b.eval()
    pool_size = 32
    eval_rng = np.random.default_rng(333)
    perm = eval_rng.permutation(len(dv_a))
    n_pools = len(perm) // pool_size

    raw_hits, learned_hits, top5_hits, shuf_hits = [], [], [], []
    with torch.no_grad():
        for p in range(n_pools):
            sl = perm[p * pool_size:(p + 1) * pool_size]
            va = tensor(dv_a[sl], c.device)
            vb = tensor(dv_b[sl], c.device)
            ea, eb = F.normalize(enc_a(va), dim=1), F.normalize(enc_b(vb), dim=1)
            learned = ea @ eb.T
            # Raw baseline: cosine similarity of the two 64-gene views (projected into shared 64-dim space)
            raw = F.normalize(va, dim=1) @ F.normalize(vb, dim=1).T
            order = torch.arange(pool_size, device=c.device)
            rand_order = tensor(eval_rng.permutation(pool_size), c.device)
            raw_hits.append(float((raw.argmax(1) == order).float().mean()))
            learned_hits.append(float((learned.argmax(1) == order).float().mean()))
            top5 = learned.topk(5, dim=1).indices
            top5_hits.append(float((top5 == order[:, None]).any(dim=1).float().mean()))
            shuf_hits.append(float((learned.argmax(1) == rand_order).float().mean()))

    return {
        "pool_size": pool_size,
        "held_out_cells": int(n_pools * pool_size),
        "donors": 1,
        "temperature": float(temperature),
        "chance_top1": 1.0 / pool_size,
        "raw_cosine_top1": float(np.mean(raw_hits)),
        "learned_top1": float(np.mean(learned_hits)),
        "learned_top5": float(np.mean(top5_hits)),
        "shuffled_label_top1": float(np.mean(shuf_hits)),
        "final_training_nats": last_loss,
    }
