"""Experiments 1–5. Experimental units, gradients, training, ancestry shift, and count likelihoods."""
import math
import numpy as np
import torch
from torch import nn

from .common import bce, classifier, fit_binary, logits, sigmoid, tensor
from .data import development, fit_scaler, load_genotypes, load_study, load_yeast, pool, transform


def nearest(a, b, labels, neighbors=1):
    distance = ((b[:, None, :] - a[None, :, :]) ** 2).mean(2)
    if neighbors == 1:
        return labels[distance.argmin(1)]
    closest = np.argsort(distance, axis=1)[:, :neighbors]
    return (labels[closest].mean(1) >= .5).astype(int)


def units(c, neighbors=1):
    s = load_study()
    rows = np.r_[s.split["train"], s.split["dev"]]
    shuffled = c.rng.permutation(rows)
    cut = len(s.split["train"])
    result = {}
    for name, train, val in [("random_rows", shuffled[:cut], shuffled[cut:]),
                             ("held_out_mice", s.split["train"], s.split["dev"])]:
        x = transform(s.x, fit_scaler(s.x[train]))
        pred = nearest(x[train], x[val], s.y[train], neighbors)
        result[name] = {"overlapping_mice": len(set(s.mouse[train]) & set(s.mouse[val])),
                        "row_accuracy": float((pred == s.y[val]).mean()), "rows": len(val)}
    return result


def gradients(c, rate=.12):
    x, y, _, v, vy, groups = development()
    x = np.column_stack((x, np.ones(len(x))))
    v = np.column_stack((v, np.ones(len(v))))
    w = np.zeros(x.shape[1])
    direction = c.rng.normal(size=len(w))
    direction /= np.linalg.norm(direction)
    analytic = x.T @ (sigmoid(x @ w) - y) / len(y)
    h = 1e-5
    finite = (bce(x @ (w + h * direction), y) - bce(x @ (w - h * direction), y)) / (2 * h)
    initial = bce(x @ w, y)
    for _ in range(c.steps(100)):
        w -= rate * (x.T @ (sigmoid(x @ w) - y) / len(y))
    prob, truth, _ = pool(sigmoid(v @ w), vy, groups)
    return {"directional_error": float(abs(finite - analytic @ direction)), "initial_bce": initial,
            "final_bce": bce(x @ w, y), "dev_mouse_accuracy": float(((prob >= .5) == truth).mean())}


def optimization(c, width=48, activation="GELU", loss_fn=None):
    x, y, _, v, vy, groups = development()
    model = classifier(x.shape[1], width=width, activation=activation)
    curve = fit_binary(model, x, y, c.device, c.steps(16), c.seed, loss_fn=loss_fn)
    p, truth, _ = pool(sigmoid(logits(model, v, c.device)), vy, groups)
    # Independent wiring test. Can this network memorize a tiny balanced slice?
    tiny = np.r_[np.flatnonzero(y == 0)[:8], np.flatnonzero(y == 1)[:8]]
    probe = classifier(x.shape[1], width=width, activation=activation)
    fit_binary(probe, x[tiny], y[tiny], c.device, 40, c.seed, lr=.01, loss_fn=loss_fn)
    return {"epoch_bce": curve, "tiny_accuracy": float(((logits(probe, x[tiny], c.device) > 0) == y[tiny]).mean()),
            "dev_mouse_accuracy": float(((p >= .5) == truth).mean()), "parameters": sum(p.numel() for p in model.parameters())}


def ancestry_shift(c, agreement=.1, remove_pcs=5):
    """Experiment 4. Population structure and cross-ancestry shift on real 1000 Genomes chr22 SNPs."""
    dosages, ancestry, _, _ = load_genotypes()
    # Partition independent humans into train (70%) and evaluation (30%), stratified by ancestry.
    idx_eur = c.rng.permutation(np.flatnonzero(ancestry == 0))
    idx_afr = c.rng.permutation(np.flatnonzero(ancestry == 1))
    tr_idx = np.r_[idx_eur[:350], idx_afr[:460]]
    ev_idx = np.r_[idx_eur[350:], idx_afr[460:]]

    # Choose 6 causal chr22 SNPs with small ancestry allele-frequency difference so the true
    # biological signal is distinct from population structure, then append a confounded cohort effect.
    af_diff = np.abs(dosages[idx_afr[:460]].mean(0) - dosages[idx_eur[:350]].mean(0))
    causal = np.argsort(af_diff)[:6]
    beta = np.array([1.8, -1.8, 1.6, -1.6, 1.5, -1.5], dtype=np.float32)

    def make_cohort(indices, assoc):
        g = dosages[indices]
        pop = ancestry[indices]  # 0 = EUR, 1 = AFR
        g_causal = g[:, causal] - dosages[tr_idx][:, causal].mean(0)
        genetic_signal = g_causal @ beta
        # Environmental / site ascertainment shifts case probability by ancestry (as in GWAS Lab 08).
        env_shift = np.where(pop == 1, 1.0, -1.0) * (2.4 * (2.0 * assoc - 1.0))
        prob = sigmoid(genetic_signal + env_shift)
        y = (c.rng.random(len(indices)) < prob).astype(np.int64)
        return g, y, pop

    x_tr, y_tr, pop_tr = make_cohort(tr_idx, 0.9)
    mean = x_tr.mean(0)
    scale = x_tr.std(0).clip(1e-5)
    xz_tr = (x_tr - mean) / scale
    _, sv, axes = np.linalg.svd(xz_tr, full_matrices=False)
    # On a 1 Mb chr22 window, local LD blocks sit in leading PCs alongside ancestry; measure top-5 ancestry R.
    top_corrs = [float(abs(np.corrcoef(xz_tr @ axes[i], pop_tr)[0, 1])) for i in range(5)]
    max_anc_corr = max(top_corrs)
    k = int(remove_pcs)

    def fit_and_score(g_ev, y_ev, strip_pcs):
        a = xz_tr.copy()
        b = (g_ev - mean) / scale
        if strip_pcs > 0:
            basis = axes[:strip_pcs]
            a = a - (a @ basis.T) @ basis
            b = b - (b @ basis.T) @ basis
        reg = 40.0 * np.eye(a.shape[1], dtype=np.float32)
        w = np.linalg.solve(a.T @ a + reg, a.T @ (2 * y_tr - 1))
        pred = (b @ w >= 0).astype(np.int64)
        return float((pred == y_ev).mean())

    result = {
        "train_humans": int(len(tr_idx)),
        "eval_humans": int(len(ev_idx)),
        "snps": int(dosages.shape[1]),
        "pcs_removed": k,
        "pc1_variance_fraction": float(sv[0] ** 2 / (sv ** 2).sum()),
        "max_top5_pc_ancestry_correlation": max_anc_corr,
    }
    for name, assoc in [("matched", 0.9), ("shifted", agreement)]:
        g_ev, y_ev, _ = make_cohort(ev_idx, assoc)
        result[name] = {
            "raw_accuracy": fit_and_score(g_ev, y_ev, 0),
            "residualized_accuracy": fit_and_score(g_ev, y_ev, k),
        }
    return result


def _nb_nll_np(y, mu, theta):
    from math import lgamma
    vlg = np.vectorize(lgamma)
    return float(np.mean(
        vlg(y + 1.0) + vlg(theta) - vlg(y + theta)
        - theta * np.log(theta / (theta + mu))
        - y * np.log(mu / (theta + mu))
    ))


def _pois_nll_np(y, mu):
    from math import lgamma
    vlg = np.vectorize(lgamma)
    return float(np.mean(mu - y * np.log(np.clip(mu, 1e-8, None)) + vlg(y + 1.0)))


def counts(c, depth_effect=1.):
    """Experiment 5. Real yeast RNA-seq overdispersion (Poisson vs NB) and exposure-offset shift."""
    # Part A: Empirical variance-to-mean audit on real S. cerevisiae WT replicates (learn-genomics Lab 06).
    yeast, cond, _, _ = load_yeast()
    wt = yeast[:, cond == 0]
    lib = wt.sum(axis=0)
    size_factors = lib / np.exp(np.mean(np.log(lib)))
    norm_wt = wt / size_factors[None, :]
    means = norm_wt.mean(axis=1)
    variances = norm_wt.var(axis=1, ddof=1)
    expressed = means >= 25.0
    var_to_mean = variances[expressed] / means[expressed]
    # Fit a shared NB dispersion theta across expressed WT genes using library-size offsets.
    y_sub = wt[expressed]
    mu_hat = np.outer(means[expressed], size_factors)
    theta_grid = np.geomspace(2.0, 200.0, 25)
    nb_losses = [_nb_nll_np(y_sub, mu_hat, float(th)) for th in theta_grid]
    best_idx = int(np.argmin(nb_losses))
    best_theta = float(theta_grid[best_idx])
    yeast_pois_nll = _pois_nll_np(y_sub, mu_hat)
    yeast_nb_nll = float(nb_losses[best_idx])

    # Part B: Controlled exposure-shift experiment comparing offset-aware GLM vs naive state mean.
    def sample(n, flip):
        state = c.rng.integers(0, 2, n)
        depth = np.exp(c.rng.normal(1 + depth_effect * (1 - state if flip else state), .25, n))
        mu = depth * np.exp(.4 + .55 * state)
        # Draw Negative Binomial counts (overdispersed, theta=12) via Gamma-Poisson mixture.
        rate = c.rng.gamma(shape=12.0, scale=mu / 12.0)
        y = c.rng.poisson(rate)
        return state, depth, y

    a, d, y = sample(640, False)
    va, vd, vy = sample(300, True)
    exact = np.array([y[a == k].sum() / d[a == k].sum() for k in [0, 1]])
    naive = np.array([y[a == k].mean() for k in [0, 1]])
    design = tensor(np.column_stack((np.ones(len(a)), a)).astype("float32"), c.device)
    offset = tensor(np.log(d).astype("float32"), c.device)
    truth = tensor(y.astype("float32"), c.device)
    w = nn.Parameter(torch.zeros(2, device=c.device))
    log_theta = nn.Parameter(torch.tensor(2.0, device=c.device))
    opt = torch.optim.Adam([w, log_theta], lr=.05)
    for _ in range(c.steps(180)):
        log_mu = offset + design @ w
        mu = log_mu.exp().clamp(1e-5, 1e6)
        theta = log_theta.exp().clamp(0.5, 500.0)
        # Negative Binomial NLL (up to constant log(y!))
        loss = (
            torch.lgamma(theta) - torch.lgamma(truth + theta)
            - theta * (torch.log(theta) - torch.log(theta + mu))
            - truth * (torch.log(mu) - torch.log(theta + mu))
        ).mean()
        opt.zero_grad()
        loss.backward()
        opt.step()
    w_np = w.detach().cpu().numpy()
    fitted_theta = float(log_theta.exp().detach().cpu())

    def pois_nll(mu):
        return float(np.mean(mu - vy * np.log(np.clip(mu, 1e-8, None))))

    return {
        "yeast_expressed_genes": int(expressed.sum()),
        "yeast_median_var_to_mean": float(np.median(var_to_mean)),
        "yeast_poisson_nll": yeast_pois_nll,
        "yeast_nb_nll": yeast_nb_nll,
        "yeast_nb_theta": best_theta,
        "estimated_state_log_rate_ratio": float(w_np[1]),
        "analytic_log_rate_ratio": float(math.log(exact[1] / exact[0])),
        "fitted_nb_theta": fitted_theta,
        "shifted_nll_with_offset": pois_nll(vd * np.exp(w_np[0] + w_np[1] * va)),
        "shifted_nll_without_offset": pois_nll(naive[va]),
    }
