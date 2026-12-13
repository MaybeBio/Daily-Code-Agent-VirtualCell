#!/usr/bin/env python
"""What the stage 2 decoder really does, measured without a GPU and without the large model.

Finding that motivates this: the 12 inputs of the ExpressionDecoder are
    [up, rank, n_up, n_down] + task one-hot (constant)
plus the baseline value of the gene as input 13. **It does not receive the identity of the gene.** So the
decoder cannot know the biology of any specific gene: everything specific to the
perturbation comes in through stage 1 (which genes come out and in what order) and through your cell (the baseline).
The decoder is a CALIBRATOR of magnitudes, not a predictor.

That can be measured: it is enough to pass it grids of synthetic inputs. 2,699 parameters, CPU.

Usage:  python -I scripts/probe_decoder.py [model_folder]
"""
import json, os, sys, glob
import numpy as np
import torch
import torch.nn as nn
import safetensors.torch as st

# Model folder. It is read from sys.argv ONLY when run as a program: if it were read
# on import, a script that imports it with its own arguments would take the first one
# as the model folder (it happened with verify_real_sign.py).
MODELO = "model"
OH = [0.0] * 7 + [1.0]          # task "residual over mean_global", the one of the README


class ExpressionDecoder(nn.Module):
    """Literal copy of the one in the model README (Apache 2.0), to be able to probe it."""

    def __init__(self, input_dim, hidden_dims, max_exp_arg=88.0):
        super().__init__()
        self.input_dim, self.max_exp_arg = input_dim, max_exp_arg
        self.bn0 = nn.BatchNorm1d(input_dim + 1)
        capas, d = [self.bn0], input_dim + 1
        for h in hidden_dims:
            capas += [nn.Linear(d, h), nn.ReLU()]
            d = h
        self.mlp = nn.Sequential(*capas, nn.Linear(d, 1))

    def forward(self, f, ctrl):
        eps = 1e-6
        ctrl = ctrl.view(-1, 1)
        x = self.mlp(torch.cat([f, ctrl], dim=1))
        cs = ctrl - torch.where(x >= 0, eps, -eps)
        return torch.where(x > 0, x, cs * (torch.exp((x / cs).clamp(max=self.max_exp_arg)) - 1.0)) + eps


def carga(nombre):
    cfg = json.load(open(os.path.join(MODELO, "decoders", nombre, "config.json"), encoding="utf-8"))
    m = ExpressionDecoder(cfg["input_dim"], cfg["hidden_dims"])
    m.load_state_dict(st.load_file(os.path.join(MODELO, "decoders", nombre, "model.safetensors")))
    return m.eval()


def predice(m, sube, rangos, n_up, n_dn, ctrl):
    f = torch.tensor([[float(sube), float(r), float(n_up), float(n_dn)] + OH for r in rangos])
    c = torch.tensor([float(ctrl)] * len(rangos))
    if len(rangos) == 1:                     # BatchNorm in eval does not need it, but just in case
        f, c = f.repeat(2, 1), c.repeat(2)
    with torch.no_grad():
        return m(f, c).numpy().flatten()[:len(rangos)]


def cruce(m, n_up, n_dn, ctrl, sube=1):
    """First rank at which the predicted sign contradicts the one stage 1 said. None if never."""
    rangos = list(range(0, max(n_up, 2)))
    v = predice(m, sube, rangos, n_up, n_dn, ctrl)
    mal = np.where((v > 0) != (sube == 1))[0]
    return int(rangos[mal[0]]) if len(mal) else None


def main():
    global MODELO
    if len(sys.argv) > 1:
        MODELO = sys.argv[1]
    nombres = sorted(os.path.basename(os.path.dirname(p))
                     for p in glob.glob(os.path.join(MODELO, "decoders", "*", "config.json")))
    print("1) The decoder does not see the gene. Inputs: [up, rank, n_up, n_dn] + one-hot + baseline.\n")
    print("2) Rank at which the predicted delta CONTRADICTS the sign of stage 1")
    print("   (a gene that the model marked as +GENE and the decoder lowers). baseline = 1.0.\n")
    print(f"{'decoder':14s}" + "".join(f"{'lists '+str(n):>14s}" for n in (100, 200, 500, 1000)))
    print("-" * 70)
    filas = {}
    for n in nombres:
        m = carga(n)
        fila = {}
        cel = ""
        for L in (100, 200, 500, 1000):
            c = cruce(m, L, L, 1.0)
            fila[L] = c
            cel += f"{(str(c) if c is not None else 'never'):>14s}"
        filas[n] = fila
        print(f"{n:14s}{cel}")
    print("\n3) Magnitude profile with rank (tahoe, lists 500+500, baseline 1.0):")
    m = carga("tahoe")
    rr = [0, 10, 50, 100, 200, 300, 400, 499]
    for sube in (1, 0):
        v = predice(m, sube, rr, 500, 500, 1.0)
        print(("   +GEN " if sube else "   -GEN ") + " ".join(f"r{r}={x:+.3f}" for r, x in zip(rr, v)))
    print("\n4) Effect of the baseline of YOUR cell (rank 0, +GENE, lists 500+500):")
    for c in (0.05, 0.2, 1.0, 2.0, 5.0):
        v = predice(m, 1, [0], 500, 500, c)[0]
        print(f"   basal={c:<6} delta={v:+.4f}   relative to baseline: x{v/c:+.3f}")
    json.dump(filas, open("results/probe_decoder.json", "w", encoding="utf-8"), indent=1)
    print("\n-> results/probe_decoder.json")


if __name__ == "__main__":
    main()
