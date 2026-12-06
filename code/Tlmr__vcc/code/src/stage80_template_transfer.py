"""Template + residual transfer, with the target line's template read off its controls.

Molina & Zhang (bioRxiv 2026.07.24.740459) split CRISPRi responses across lines
into a line-specific template (23-65 % of response energy, mostly inside the
line's top control PCs), a conserved per-perturbation part and an interaction;
COMPASS (bioRxiv 2026.08.03.742643) writes each response as beta_p * u_c + r_p
with the per-perturbation loading beta transferring across lines at r ~ 0.66
and the residual at ~ 0.22. Our ensemble averages responses first, which mixes
the lines' templates, and centring removes them altogether.

On the stage79 cache (K562 / Jurkat / HepG2 essential screens, 2,000 shared
genes, log-normalised; single-cell controls), for donor D and target X:

  u_D      donor template: top right singular vector of D's response matrix
  beta_p   <z_Dp, u_D>,  r_p = z_Dp - beta_p u_D
  u_X^     the donor template carried into X: C_X^1/2 (C_D + lam)^-1/2 u_D,
           or projected onto X's top-k control PCs, or u_D itself
  pred_p   beta_p * a * u_X^ + r_p   (a keeps the template's share of energy)

and, for reference, identity (z_Dp) and the whole-response covariance map
(stage79 'sqrtX'). Scored as stage79 (r, perturbation-specific r, pds) plus the
cosine between u_X^ and the target's own template u_X (diagnostic only).

    python -m src.stage80_template_transfer
"""
import pickle
import numpy as np
from src.stage79_covariance_transfer import cov, mpow, score

data = pickle.load(open("data/proc/stage79_cache_2000_25.pkl", "rb"))
lines = list(data)
C = {n: cov(data[n][1]) for n in lines}


def template(Z):
    _, s, Vt = np.linalg.svd(Z, full_matrices=False)
    u = Vt[0]
    if (Z @ u).mean() < 0:
        u = -u
    return u, s[0] ** 2 / (s ** 2).sum()


def topk_proj(Cx, k):
    w, V = np.linalg.eigh(Cx)
    Vk = V[:, np.argsort(w)[::-1][:k]]
    return Vk @ Vk.T


for D in lines:
    for X in lines:
        if D == X:
            continue
        shared = sorted(set(data[D][0]) & set(data[X][0]))
        ZD = np.array([data[D][0][t] for t in shared]); ZX = np.array([data[X][0][t] for t in shared])
        own = np.full(len(shared), -1)
        uD, fD = template(np.array(list(data[D][0].values())))
        uX, fX = template(np.array(list(data[X][0].values())))
        beta = ZD @ uD
        R = ZD - np.outer(beta, uD)
        mean_ev = np.trace(C[D]) / len(uD)
        cands = {"uD": uD,
                 "sqrtX": mpow(C[X], 0.5, 0) @ mpow(C[D], -0.5, 1.0 * mean_ev) @ uD,
                 "pc10": topk_proj(C[X], 10) @ uD, "pc50": topk_proj(C[X], 50) @ uD}
        out = {"identity": ZD,
               "sqrtX_all": ZD @ (mpow(C[X], 0.5, 0) @ mpow(C[D], -0.5, 1.0 * mean_ev)).T}
        diag = []
        for k, u in cands.items():
            u = u / np.linalg.norm(u)
            diag.append(f"{k} cos(u^,u_X) {np.dot(u, uX):+.3f}")
            out[f"tmpl_{k}"] = np.outer(beta, u) + R
        print(f"{D:>6s} -> {X:<6s} {len(shared)} targets; template energy D {fD:.2f} X {fX:.2f}; "
              f"cos(u_D,u_X) {np.dot(uD, uX):+.3f}; " + "; ".join(diag))
        for k, v in out.items():
            a, b, c = score(v, ZX, own)
            st = (v * ZX).sum() / np.sqrt((v * v).sum() * (ZX * ZX).sum())
            print(f"      {k:14s} r {a:.3f}  specific r {b:.3f}  pds {c:.3f}  stacked cos {st:.3f}")
