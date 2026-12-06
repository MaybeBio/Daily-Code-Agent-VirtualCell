"""Golden fixtures for the Rust ExpressionDecoder port.

Runs the model card's reference PyTorch `ExpressionDecoder` + `reconstruct` (copied
verbatim) on synthetic +/-GENE outputs for real decoders and control cells, and
writes expected predicted expression / LFC values.

Usage: python make_fixtures.py <hf model dir> <out json>
"""

from __future__ import annotations

import json
import sys
from pathlib import Path

import numpy as np
import safetensors.torch
import torch
from torch import nn


class ExpressionDecoder(nn.Module):  # verbatim from the model card
    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.input_dim = input_dim
        self.max_exp_arg = max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        layers, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            layers += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*layers, nn.Linear(d, 1))

    def forward(self, features, control_expression):
        eps, ctrl = 1e-6, control_expression.view(-1, 1)
        x = self.mlp(torch.cat([features, ctrl], dim=1))
        ctrl_safe = ctrl - torch.where(x >= 0, eps, -eps)
        exp_term = (x / ctrl_safe).clamp(max=self.max_exp_arg)
        neg_delta = ctrl_safe * (torch.exp(exp_term) - 1.0)
        return torch.where(x > 0, x, neg_delta) + eps


def parse_genes(text, gene_to_idx):  # verbatim
    tokens = text.split()
    up = [t[1:].upper() for t in tokens if t.startswith("+")]
    down = [t[1:].upper() for t in tokens if t.startswith("-")]
    up = [g for g in up if g in gene_to_idx]
    down = [g for g in down if g in gene_to_idx]
    return up, down


def reconstruct(text, genes, ctrl_expr, baseline, decoder):  # verbatim
    gene_to_idx = {g: i for i, g in enumerate(genes)}
    up, down = parse_genes(text, gene_to_idx)
    residual_vec = np.zeros_like(baseline)
    if up or down:
        task_oh = [0.0] * 7 + [1.0]
        feats, ctrl_vals, idxs = [], [], []
        for is_up, g_list in ((1.0, up), (0.0, down)):
            for rank, g in enumerate(g_list):
                idx = gene_to_idx[g]
                feats.append([is_up, float(rank), float(len(up)), float(len(down))] + task_oh)
                ctrl_vals.append(baseline[idx])
                idxs.append(idx)
        with torch.no_grad():
            deltas = decoder(torch.tensor(feats), torch.tensor(ctrl_vals))
        residual_vec[idxs] = deltas.cpu().numpy().flatten()
    predicted_expr = baseline + residual_vec
    return predicted_expr, predicted_expr - ctrl_expr


def main() -> None:
    d = Path(sys.argv[1])
    out = Path(sys.argv[2])
    controls = json.loads((d / "controls_sample.json").read_text(encoding="utf-8"))
    cases = []
    for dataset, cell_idx, n in (("tahoe", 0, 400), ("tahoe", 7, 60), ("k562", 3, 900)):
        cfg = json.loads((d / f"decoders/{dataset}/config.json").read_text())
        dec = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
        dec.load_state_dict(safetensors.torch.load_file(d / f"decoders/{dataset}/model.safetensors"))
        dec.eval()
        md = {k.upper(): float(v) for k, v in json.loads((d / f"decoders/{dataset}/mean_delta_global.json").read_text()).items()}
        genes = [g.upper() for g in controls[dataset]["genes"]]
        cell = controls[dataset]["cells"][cell_idx]
        ctrl = np.array(cell["expression"], dtype=np.float32)
        base = np.maximum(0.0, ctrl + np.array([md[g] for g in genes], dtype=np.float32))

        # Synthetic output: alternate +/- over expressed genes, plus a duplicate,
        # a lowercase symbol, an unknown symbol and a non-gene token.
        pool = cell["prompt_sentence"].split()[: 2 * n]
        toks = [("+" if i % 2 == 0 else "-") + g for i, g in enumerate(pool)]
        toks += ["-" + pool[0], "+" + pool[1].lower(), "+NOT_A_GENE", "Target:"]
        text = " ".join(toks)

        pred, lfc = reconstruct(text, genes, ctrl, base, dec)
        changed = np.nonzero(pred != base)[0].tolist()
        cases.append({
            "dataset": dataset,
            "cell_idx": cell_idx,
            "text": text,
            "changed_idx": changed,
            "pred": [float(pred[i]) for i in changed],
            "lfc": [float(lfc[i]) for i in changed],
            "lfc_sum": float(np.float64(lfc).sum()),
        })
        print(dataset, cell_idx, "changed genes:", len(changed))
    out.write_text(json.dumps(cases))


if __name__ == "__main__":
    main()
