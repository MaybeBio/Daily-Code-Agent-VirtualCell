"""Experiment 9. Conditional rectified flow matching on 3D protein backbones and 2D microscopy denoising."""
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

from .common import tensor
from .data import load_folds


def phantoms(rng, n):
    yy, xx = np.mgrid[-1:1:20j, -1:1:20j]
    images = np.zeros((n, 1, 20, 20), dtype="float32")
    for image in images:
        for _ in range(rng.integers(2, 6)):
            u, v = rng.uniform(-.8, .8, 2)
            radius = rng.uniform(.12, .28)
            image[0] += np.exp(-((xx - u) ** 2 + (yy - v) ** 2) / (2 * radius ** 2))
    return images.clip(0, 1) * 2 - 1


class Denoiser(nn.Module):
    def __init__(self, kernel=3):
        super().__init__()
        pad = kernel // 2
        self.net = nn.Sequential(
            nn.Conv2d(2, 24, kernel, padding=pad), nn.SiLU(),
            nn.Conv2d(24, 24, kernel, padding=pad), nn.SiLU(),
            nn.Conv2d(24, 1, kernel, padding=pad),
        )

    def forward(self, image, level):
        return self.net(torch.cat((image, level.expand_as(image)), dim=1))


class BackboneFlowNet(nn.Module):
    """Velocity or noise predictor for 5-residue 3D C-alpha backbone coordinates [B, 5, 3]."""

    def __init__(self, hidden=64):
        super().__init__()
        self.net = nn.Sequential(
            nn.Linear(17, hidden), nn.SiLU(),
            nn.Linear(hidden, hidden), nn.SiLU(),
            nn.Linear(hidden, 15),
        )

    def forward(self, xyz, t, cond):
        # xyz: [B, 5, 3], t: [B, 1], cond: [B, 1] (0=sheet, 1=helix)
        flat = xyz.reshape(len(xyz), 15)
        out = self.net(torch.cat([flat, t, cond], dim=-1))
        return out.reshape(len(xyz), 5, 3)


def corrupt(clean, level, noise):
    return level.sqrt() * clean + (1 - level).sqrt() * noise


def pgm(path, array):
    image = np.asarray(((array.clip(-1, 1) + 1) * 127.5), dtype=np.uint8)
    path.write_bytes(f"P5\n{image.shape[1]} {image.shape[0]}\n255\n".encode() + image.tobytes())


def _backbone_generative(c, method="flow_matching"):
    xyz, labels, entry = load_folds()
    dev = np.isin(entry, ["1GFL", "1RBL", "1UBQ"])
    # Normalize coordinates by training RMS scale (about 3.8 Å) for clean velocity magnitudes.
    scale = float(np.sqrt((xyz[~dev] ** 2).mean()))
    tr_x = tensor(xyz[~dev] / scale, c.device)
    tr_y = tensor(labels[~dev].astype("float32")[:, None], c.device)
    dv_x = tensor(xyz[dev] / scale, c.device)
    dv_y = tensor(labels[dev].astype("float32")[:, None], c.device)

    model = BackboneFlowNet(64).to(c.device)
    opt = torch.optim.AdamW(model.parameters(), lr=0.003)
    for _ in range(c.steps(260)):
        idx = tensor(c.rng.integers(0, len(tr_x), 64), c.device)
        x0 = tr_x[idx]
        cond = tr_y[idx]
        eps = torch.randn_like(x0)
        if method == "flow_matching":
            # Rectified flow path x_t = (1 - t) * x0 + t * eps, target velocity v = eps - x0
            t = torch.rand((len(x0), 1), device=c.device)
            xt = (1.0 - t[:, :, None]) * x0 + t[:, :, None] * eps
            loss = F.mse_loss(model(xt, t, cond), eps - x0)
        else:
            # DDPM-style noise prediction at signal fraction alpha_bar in [0.08, 0.98]
            a = 0.08 + 0.90 * torch.rand((len(x0), 1), device=c.device)
            xt = a[:, :, None].sqrt() * x0 + (1.0 - a[:, :, None]).sqrt() * eps
            loss = F.mse_loss(model(xt, a, cond), eps)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()

    model.eval()
    with torch.no_grad():
        eps = torch.randn_like(dv_x)
        if method == "flow_matching":
            # Evaluate single-step conditional denoising from t=0.35 + 16-step Euler ODE generation from pure noise.
            t_eval = torch.full((len(dv_x), 1), 0.35, device=c.device)
            noisy = 0.65 * dv_x + 0.35 * eps
            restored = noisy - 0.35 * model(noisy, t_eval, dv_y)
            # Generate 64 new conditioned backbones from pure Gaussian noise (t=1 -> 0).
            gen = torch.randn((64, 5, 3), device=c.device)
            gen_cond = dv_y[:64]
            steps = 16
            dt = 1.0 / steps
            for s in range(steps):
                t_cur = torch.full((64, 1), 1.0 - s * dt, device=c.device)
                gen = gen - dt * model(gen, t_cur, gen_cond)
        else:
            a_eval = torch.full((len(dv_x), 1), 0.72, device=c.device)
            noisy = a_eval[:, :, None].sqrt() * dv_x + (1.0 - a_eval[:, :, None]).sqrt() * eps
            pred_eps = model(noisy, a_eval, dv_y)
            restored = (noisy - (1.0 - a_eval[:, :, None]).sqrt() * pred_eps) / a_eval[:, :, None].sqrt()
            gen = torch.randn((64, 5, 3), device=c.device)
            gen_cond = dv_y[:64]
            levels = np.linspace(0.08, 1.0, 17)
            for prev, nxt in zip(levels, levels[1:]):
                t_cur = torch.full((64, 1), float(prev), device=c.device)
                pe = model(gen, t_cur, gen_cond)
                x0_hat = (gen - (1.0 - prev) ** 0.5 * pe) / (prev ** 0.5)
                gen = (nxt ** 0.5) * x0_hat + (1.0 - nxt) ** 0.5 * pe

        noisy_rmsd = float(((noisy - dv_x).pow(2).sum(-1).mean(-1).sqrt()).mean() * scale)
        restored_rmsd = float(((restored - dv_x).pow(2).sum(-1).mean(-1).sqrt()).mean() * scale)
        # Physical check: adjacent C-alpha bond length in real proteins is ~3.8 Å.
        gen_ang = gen * scale
        bonds = (gen_ang[:, 1:] - gen_ang[:, :-1]).norm(dim=-1)
        real_bonds = (dv_x * scale)[:, 1:] - (dv_x * scale)[:, :-1]
        real_bond_mean = float(real_bonds.norm(dim=-1).mean())
        gen_bond_mean = float(bonds.mean())

    return {
        "method": method,
        "noisy_backbone_rmsd_angstrom": noisy_rmsd,
        "restored_backbone_rmsd_angstrom": restored_rmsd,
        "real_ca_bond_angstrom": real_bond_mean,
        "generated_ca_bond_angstrom": gen_bond_mean,
    }


def denoising(c, method="flow_matching", kernel=3):
    """Experiment 9. 3D PDB backbone flow matching / DDIM plus 2D microscopy phantom montage."""
    backbone_stats = _backbone_generative(c, method=method)

    model = Denoiser(kernel).to(c.device)
    opt = torch.optim.AdamW(model.parameters(), lr=.002)
    train = tensor(phantoms(c.rng, 384), c.device)
    for _ in range(c.steps(220)):
        clean = train[tensor(c.rng.integers(0, len(train), 32), c.device)]
        level = tensor(c.rng.uniform(.08, .98, (len(clean), 1, 1, 1)).astype("float32"), c.device)
        noise = torch.randn_like(clean)
        noisy = corrupt(clean, level, noise)
        loss = F.mse_loss(model(noisy, level), noise)
        opt.zero_grad(set_to_none=True)
        loss.backward()
        opt.step()

    model.eval()
    with torch.no_grad():
        truth = tensor(phantoms(c.rng, 48), c.device)
        level = torch.full((len(truth), 1, 1, 1), .5, device=c.device)
        obs = corrupt(truth, level, torch.randn_like(truth))
        clean = (obs - (1 - level).sqrt() * model(obs, level)) / level.sqrt()
        image = torch.randn((8, 1, 20, 20), device=c.device)
        levels = np.linspace(.08, 1., 17)
        for prev, nxt in zip(levels, levels[1:]):
            t = torch.full((len(image), 1, 1, 1), float(prev), device=c.device)
            noise = model(image, t)
            estimate = ((image - (1 - prev) ** .5 * noise) / prev ** .5).clamp(-1, 1)
            image = nxt ** .5 * estimate + (1 - nxt) ** .5 * noise
    montage = torch.cat([truth[:8], obs[:8], clean[:8], image])
    tiles = montage.cpu().numpy().reshape(4, 8, 20, 20).transpose(0, 2, 1, 3).reshape(80, 160)
    pgm(c.out / "phantoms.pgm", tiles)

    backbone_stats.update({
        "baseline_rescaled_noisy_mse": float(F.mse_loss(obs / level.sqrt(), truth)),
        "restored_mse": float(F.mse_loss(clean, truth)),
        "montage": "phantoms.pgm",
    })
    return backbone_stats
