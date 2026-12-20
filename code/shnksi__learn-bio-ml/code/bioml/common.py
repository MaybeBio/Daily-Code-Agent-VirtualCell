"""Small shared training routines. All tensors and model sizes fit on CPU."""
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F


def tensor(value, device):
    return torch.as_tensor(value, device=device)


def sigmoid(z):
    return 1 / (1 + np.exp(-np.clip(z, -60, 60)))


def bce(z, y):
    return float(np.mean(np.logaddexp(0, z) - y * z))


def classifier(d, linear=False, width=48, activation="GELU"):
    if linear:
        return nn.Linear(d, 1)
    gate = {"GELU": nn.GELU, "ReLU": nn.ReLU, "Identity": nn.Identity}[activation]
    return nn.Sequential(nn.Linear(d, width), gate(), nn.Linear(width, 1))


def batches(n, size, rng):
    indices = rng.permutation(n)
    return [indices[i:i + size] for i in range(0, n, size)]


def fit_binary(model, x, y, device, epochs, seed, lr=0.003, loss_fn=None):
    x, y = tensor(x, device), tensor(y.astype("float32"), device)
    model.to(device).train()
    optimizer = torch.optim.AdamW(model.parameters(), lr=lr)
    rng = np.random.default_rng(seed)
    curve = []
    for _ in range(epochs):
        total = 0.
        for batch in batches(len(x), 64, rng):
            idx = tensor(batch, device)
            z = model(x[idx]).flatten()
            bce_metric = F.binary_cross_entropy_with_logits(z, y[idx])
            loss = bce_metric if loss_fn is None else loss_fn(z, y[idx])
            optimizer.zero_grad(set_to_none=True)
            loss.backward()
            optimizer.step()
            total += float(bce_metric.detach()) * len(batch)
        curve.append(total / len(x))
    return curve


@torch.no_grad()
def logits(model, x, device):
    model.eval()
    return model(tensor(x, device)).flatten().cpu().numpy()


def dual_loss(a, b, temperature=0.15):
    scores = F.normalize(a, dim=1) @ F.normalize(b, dim=1).T / temperature
    pairs = torch.arange(len(a), device=a.device)
    return (F.cross_entropy(scores, pairs) + F.cross_entropy(scores.T, pairs)) / 2
