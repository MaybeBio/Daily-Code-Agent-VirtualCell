"""Geometric Plackett-Luce (GPL) loss — Taggart & Green 2026, "Generative ranking enables scalable pretraining
on noisy biological multisets". The training objective we graft onto our tensor architecture.

Decomposition (Supplement A.1-A.2):
  log P = Σ_{expr} logσ(φ_g)  +  Σ_{zeros} logσ(−φ_g)  +  log P_rank(expressed)
where θ_g = σ(−φ_g) is the Geometric stopping prob, φ_g the per-gene logit (higher φ = more expressed).

Ranking term (geometric race, processed least→most expressed; last group is determined so gets no factor):
  log P_rank = Σ_{t=1..m-1} [ Σ_{g∈G_t} logθ_g + s_{t+1} − log(1 − exp(s_t)) ]
  where G_t = t-th tied group (ascending count), I_t = in-play = suffix from group t,
        s_t = Σ_{g∈I_t} log(1−θ_g) = suffix sum of logσ(φ).  logθ=logσ(−φ), log(1−θ)=logσ(φ).

Validation gate: the paper's worked example (counts [0,0,0,3,3,7], φ=[-2.1,-1.3,-0.8,1.2,1.8,2.8])
has binary term total = −1.20.
"""
import torch
import torch.nn.functional as F


def log1mexp(x):
    """Stable log(1 - exp(x)) for x < 0 (Mächler 2012). Clamp away from 0 to avoid the -inf singularity."""
    x = x.clamp(max=-1e-6)
    return torch.where(x > -0.6931, torch.log(-torch.expm1(x)), torch.log1p(-torch.exp(x)))


def gpl_binary(phi, expr_mask):
    """Σ_expr logσ(φ) + Σ_zeros logσ(−φ). phi:(...,V), expr_mask:(...,V) bool."""
    lg_pos = F.logsigmoid(phi)          # log(1−θ) = log P(detected)
    lg_neg = F.logsigmoid(-phi)         # log θ     = log P(zero)
    return torch.where(expr_mask, lg_pos, lg_neg).sum(-1)


def gpl_ranking_1d(phi_expr, counts_expr):
    """log P_rank for ONE cell's expressed genes. phi_expr,(S,) counts_expr,(S,) int (>0)."""
    S = phi_expr.shape[0]
    if S < 2:
        return phi_expr.new_zeros(())
    order = torch.argsort(counts_expr)                 # ascending count (least expressed first)
    phi = phi_expr[order]; cnt = counts_expr[order]
    log_theta = F.logsigmoid(-phi)                     # logθ per gene
    log_1mtheta = F.logsigmoid(phi)                    # log(1−θ)
    # suffix sums: s[i] = Σ_{j>=i} log_1mtheta[j]
    s = torch.flip(torch.cumsum(torch.flip(log_1mtheta, [0]), 0), [0])
    # group boundaries: a new group starts where count changes
    new_grp = torch.ones(S, dtype=torch.bool, device=phi.device)
    new_grp[1:] = cnt[1:] != cnt[:-1]
    starts = torch.nonzero(new_grp, as_tuple=False).flatten()   # start index of each group
    m = starts.shape[0]
    total = phi.new_zeros(())
    for t in range(m - 1):                              # last group determined -> no factor
        i0 = int(starts[t]); i1 = int(starts[t + 1])   # group t = [i0,i1); in-play I_t = [i0,S)
        grp_logtheta = log_theta[i0:i1].sum()
        s_next = s[i1] if i1 < S else phi.new_zeros(()) # Σ log(1−θ) over I_{t+1}
        denom = log1mexp(s[i0])                         # log(1 − ∏_{I_t}(1−θ))
        total = total + grp_logtheta + s_next - denom
    return total


def gpl_ranking_batch(phi_PS, counts_S):
    """Vectorised ranking log-prob over P positions sharing one cell's expressed set.

    The tie-group loop used to be Python (~50 iterations/cell x batch = ~800 tiny GPU ops per step),
    which is why GPL training sat at 13% GPU utilisation and torch.compile only bought 1.12x.
    Segment-sum the per-group theta terms and gather the suffix sums at group boundaries instead;
    mathematically identical, one pass.
    """
    P, S = phi_PS.shape
    if S < 2:
        return phi_PS.new_zeros(P)
    order = torch.argsort(counts_S)
    phi = phi_PS[:, order]; cnt = counts_S[order]
    log_theta = F.logsigmoid(-phi)                         # (P,S)
    log_1mtheta = F.logsigmoid(phi)
    s = torch.flip(torch.cumsum(torch.flip(log_1mtheta, [-1]), -1), [-1])   # suffix sums (P,S)
    new_grp = torch.ones(S, dtype=torch.bool, device=phi.device)
    new_grp[1:] = cnt[1:] != cnt[:-1]
    starts = torch.nonzero(new_grp, as_tuple=False).flatten()               # (m,)
    m = starts.numel()
    if m < 2:
        return phi_PS.new_zeros(P)
    gid = torch.cumsum(new_grp.long(), 0) - 1                               # group index per element
    grp = phi.new_zeros(P, m).index_add_(1, gid, log_theta)                 # sum log_theta per group
    s_cur = s[:, starts[:-1]]                                               # (P,m-1) in-play at group t
    s_next = s[:, starts[1:]]                                               # (P,m-1) in-play at t+1
    return (grp[:, :m - 1] + s_next - log1mexp(s_cur)).sum(-1)


def gpl_loss_positions(phi_bpv, counts_bv, depth_scale=None, zloss=1e-4):
    """GPL NLL averaged over B cells x P positions. phi_bpv,(B,P,V); counts_bv,(B,V) int.
    Same target ranking (the cell's) at every sampled position; only context (hence phi) differs.
    z-loss (Chowdhery 2022) keeps logits bounded — GPL relies on it for stability."""
    B, Pn, V = phi_bpv.shape
    if depth_scale is not None:
        umi = counts_bv.sum(-1).clamp(min=1).float()                       # (B,)
        phi_bpv = phi_bpv + (torch.log(umi / V) * depth_scale)[:, None, None]
    expr = counts_bv > 0                                                    # (B,V)
    binary = torch.where(expr[:, None, :], F.logsigmoid(phi_bpv), F.logsigmoid(-phi_bpv)).sum(-1)  # (B,P)
    ranking = phi_bpv.new_zeros(B, Pn)
    for b in range(B):
        e = expr[b]
        if e.sum() >= 2:
            ranking[b] = gpl_ranking_batch(phi_bpv[b][:, e], counts_bv[b][e].float())
    nll = -(binary + ranking)
    z = (torch.logsumexp(phi_bpv, dim=-1) ** 2).mean()                     # z-loss regularizer
    return nll.mean() + zloss * z, binary.mean(), ranking.mean()


def gpl_loss(phi, counts, depth_shift_scale=None):
    """Mean per-cell negative GPL log-likelihood. phi,(B,V) logits; counts,(B,V) int observed counts.
    Optional depth shift: phi += log(umi/V) * s0 (learned scalar). Returns (nll, binary, ranking) means."""
    B, V = phi.shape
    if depth_shift_scale is not None:
        umi = counts.sum(-1, keepdim=True).clamp(min=1).float()
        phi = phi + torch.log(umi / V) * depth_shift_scale
    expr = counts > 0
    binary = gpl_binary(phi, expr)                      # (B,)
    ranking = phi.new_zeros(B)
    for b in range(B):
        e = expr[b]
        ranking[b] = gpl_ranking_1d(phi[b][e], counts[b][e])
    nll = -(binary + ranking)
    return nll.mean(), binary.mean(), ranking.mean()


if __name__ == "__main__":
    # ---- validation gate: paper worked example, binary term must be -1.20 ----
    phi = torch.tensor([[-2.1, -1.3, -0.8, 1.2, 1.8, 2.8]])
    counts = torch.tensor([[0, 0, 0, 3, 3, 7]])
    expr = counts > 0
    b = gpl_binary(phi, expr)
    print(f"[gate] binary term = {b.item():.4f}  (paper: -1.20)  {'PASS' if abs(b.item()+1.20)<0.01 else 'FAIL'}")
    # ranking term over expressed {D(1.2,c3), E(1.8,c3), F(2.8,c7)}: one tied group {D,E} then {F}
    r = gpl_ranking_1d(phi[0][expr[0]], counts[0][expr[0]])
    print(f"[gate] ranking term = {r.item():.4f}  (expect finite, <0)")
    nll, bm, rm = gpl_loss(phi, counts)
    print(f"[gate] full NLL = {nll.item():.4f}  (binary {bm.item():.3f} + ranking {rm.item():.3f})")
    # sanity: a BETTER ordering (model ranks F>E>D correctly, big gaps) should give lower NLL than a bad one
    phi_bad = torch.tensor([[-2.1, -1.3, -0.8, 2.8, 1.8, 1.2]])   # D highest, F lowest among expr (wrong)
    nll_bad, _, _ = gpl_loss(phi_bad, counts)
    print(f"[gate] NLL good-order {nll.item():.4f} vs bad-order {nll_bad.item():.4f}  "
          f"{'PASS (good<bad)' if nll.item() < nll_bad.item() else 'CHECK'}")
