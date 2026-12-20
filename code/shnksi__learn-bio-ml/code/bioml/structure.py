"""Experiment 13. 3D protein geometry: physical invariants vs E(n)-Equivariant Graph Neural Network (EGNN)."""
import numpy as np
import torch
from torch import nn
import torch.nn.functional as F

from .common import batches, classifier, fit_binary, logits, tensor
from .data import load_folds


def distances(x):
    left, right = np.triu_indices(5, k=1)
    return np.linalg.norm(x[:, left] - x[:, right], axis=2)


class EGNNLayer(nn.Module):
    """One E(n)-equivariant message-passing layer operating directly on 3D coordinates.

    Invariant scalar messages depend only on node states and squared pairwise distances ||x_i - x_j||^2.
    Coordinate updates move along relative displacements (x_i - x_j) weighted by scalar outputs,
    making h' invariant and x' strictly equivariant to 3D rotations and translations (SE(3)).
    """

    def __init__(self, width=32):
        super().__init__()
        self.edge_mlp = nn.Sequential(
            nn.Linear(2 * width + 1, width), nn.SiLU(),
            nn.Linear(width, width), nn.SiLU(),
        )
        self.coord_mlp = nn.Sequential(
            nn.Linear(width, width), nn.SiLU(),
            nn.Linear(width, 1),
        )
        # Initialize coordinate update near zero so early steps stay geometrically stable.
        nn.init.zeros_(self.coord_mlp[-1].weight)
        nn.init.zeros_(self.coord_mlp[-1].bias)
        self.node_mlp = nn.Sequential(
            nn.Linear(2 * width, width), nn.SiLU(),
            nn.Linear(width, width),
        )

    def forward(self, h, x):
        # h: [B, N, W], x: [B, N, 3]
        bsz, n, _ = x.shape
        diff = x[:, :, None, :] - x[:, None, :, :]          # [B, N, N, 3]
        dist2 = (diff ** 2).sum(dim=-1, keepdim=True)        # [B, N, N, 1]
        hi = h[:, :, None, :].expand(bsz, n, n, -1)
        hj = h[:, None, :, :].expand(bsz, n, n, -1)
        msg = self.edge_mlp(torch.cat([hi, hj, dist2], dim=-1))

        mask = ~torch.eye(n, dtype=torch.bool, device=x.device)[None, :, :, None]
        msg = msg * mask
        # Equivariant 3D coordinate update
        weights = self.coord_mlp(msg) * mask                 # [B, N, N, 1]
        dx = (diff * weights).sum(dim=2) / max(n - 1, 1)
        x_next = x + dx
        # Invariant node update
        agg = msg.sum(dim=2) / max(n - 1, 1)
        h_next = h + self.node_mlp(torch.cat([h, agg], dim=-1))
        return h_next, x_next


class BackboneEGNN(nn.Module):
    def __init__(self, width=32, layers=2):
        super().__init__()
        self.pos_embed = nn.Embedding(5, width)
        self.layers = nn.ModuleList([EGNNLayer(width) for _ in range(layers)])
        self.head = nn.Linear(width, 1)

    def forward_with_coords(self, xyz):
        # xyz: [B, 5, 3]
        pos = torch.arange(xyz.shape[1], device=xyz.device).unsqueeze(0).expand(len(xyz), -1)
        h = self.pos_embed(pos)
        x = xyz
        for layer in self.layers:
            h, x = layer(h, x)
        # Read out center residue representation for local helix/sheet classification.
        return self.head(h[:, 2, :]), x

    def forward(self, xyz):
        z, _ = self.forward_with_coords(xyz)
        return z


def _random_so3():
    # Deterministic non-trivial 3D rotation matrix (Rodrigues/orthogonal via QR)
    mat = np.array([[0.36, -0.80, 0.48], [0.48, 0.60, 0.64], [-0.80, 0.00, 0.60]], dtype="float32")
    return mat


def structure(c, width=32, layers=2):
    """Experiment 13. Compare 1-distance baseline, 10-distance MLP, SE(3) EGNN, and broken raw-XYZ MLP."""
    x, y, entry = load_folds()
    dev = np.isin(entry, ["1GFL", "1RBL", "1UBQ"])
    rot = _random_so3()
    shift = np.array([7.5, -3.2, 4.1], dtype="float32")

    d = distances(x)
    dist_error = float(np.abs(d - distances(x @ rot + shift)).max())
    report = {
        "training_chains": int(len(set(entry[~dev]))),
        "dev_chains": int(len(set(entry[dev]))),
        "dev_windows": int(dev.sum()),
        "rigid_distance_error_angstrom": dist_error,
    }

    # 1 & 2. Physical 1-distance baseline and 10-distance invariant MLP
    for name, features in [("end_to_end", d[:, 3:4]), ("all_pairs", d)]:
        mean, sd = features[~dev].mean(0), features[~dev].std(0).clip(1e-5)
        f_norm = (features - mean) / sd
        model = nn.Linear(1, 1) if name == "end_to_end" else classifier(f_norm.shape[1], width=width)
        fit_binary(model, f_norm[~dev], y[~dev], c.device, c.steps(24), c.seed)
        correct = (logits(model, f_norm[dev], c.device) >= 0) == y[dev]
        report[name] = {
            "balanced_accuracy": float(np.mean([correct[y[dev] == k].mean() for k in (0, 1)])),
            "accuracy_by_entry": {str(e): float(correct[entry[dev] == e].mean()) for e in np.unique(entry[dev])},
        }

    # 3. Broken control: flattened raw Cartesian coordinates tested under a 3D rotation
    flat_tr = x[~dev].reshape(-1, 15)
    flat_dv = x[dev].reshape(-1, 15)
    flat_dv_rot = (x[dev] @ rot).reshape(-1, 15)
    raw_model = classifier(15, width=width)
    fit_binary(raw_model, flat_tr, y[~dev], c.device, c.steps(24), c.seed)
    z_raw = logits(raw_model, flat_dv, c.device)
    z_raw_rot = logits(raw_model, flat_dv_rot, c.device)
    raw_ok = (z_raw >= 0) == y[dev]
    raw_rot_ok = (z_raw_rot >= 0) == y[dev]
    report["raw_xyz_unrotated_accuracy"] = float(np.mean([raw_ok[y[dev] == k].mean() for k in (0, 1)]))
    report["raw_xyz_rotated_accuracy"] = float(np.mean([raw_rot_ok[y[dev] == k].mean() for k in (0, 1)]))
    report["raw_xyz_rotation_logit_diff"] = float(np.abs(z_raw - z_raw_rot).max())

    # 4. E(n)-Equivariant GNN operating directly on 3D coordinates
    egnn = BackboneEGNN(width=width, layers=layers).to(c.device)
    fit_binary(egnn, x[~dev], y[~dev], c.device, c.steps(24), c.seed, lr=0.003)
    egnn.eval()
    with torch.no_grad():
        x_dev_t = tensor(x[dev], c.device)
        z_base, coord_base = egnn.forward_with_coords(x_dev_t)
        x_rot_t = tensor((x[dev] @ rot + shift).astype("float32"), c.device)
        z_rot, coord_rot = egnn.forward_with_coords(x_rot_t)
        rot_t = tensor(rot, c.device)
        shift_t = tensor(shift, c.device)
        expected_coord = coord_base @ rot_t + shift_t
        scalar_err = float((z_base - z_rot).abs().max())
        coord_err = float((coord_rot - expected_coord).abs().max())

    egnn_ok = (z_base.flatten().cpu().numpy() >= 0) == y[dev]
    report["egnn"] = {
        "balanced_accuracy": float(np.mean([egnn_ok[y[dev] == k].mean() for k in (0, 1)])),
        "scalar_invariance_error": scalar_err,
        "coord_equivariance_error_angstrom": coord_err,
        "accuracy_by_entry": {str(e): float(egnn_ok[entry[dev] == e].mean()) for e in np.unique(entry[dev])},
    }
    return report
