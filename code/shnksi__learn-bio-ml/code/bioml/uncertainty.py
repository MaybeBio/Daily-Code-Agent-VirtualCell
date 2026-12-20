"""Experiment 15. Calibration, abstention, PR/AUROC, and closed-loop UCB active learning."""
import numpy as np
from .common import bce, sigmoid


def temperature(z, y):
    grid = np.geomspace(.5, 4., 121)
    return float(min(grid, key=lambda t: bce(z / t, y)))


def summary(z, y, t):
    p = sigmoid(z / t)
    prediction = p >= .5
    return {
        "n": len(y),
        "accuracy": float((prediction == y).mean()),
        "brier": float(np.mean((p - y) ** 2)),
        "log_loss": bce(z / t, y),
        "sensitivity": float(prediction[y == 1].mean()),
        "specificity": float((~prediction[y == 0]).mean()),
    }


def bootstrap_brier(p, y, seed):
    loss = (p - y) ** 2
    idx = np.random.default_rng(seed).integers(0, len(y), (3000, len(y)))
    return np.quantile(loss[idx].mean(1), [.025, .975]).tolist()


def _active_learning_loop(rng, beta=2.0):
    """Closed-loop wet-lab assay design: pick batches of candidate variants via UCB vs Greedy vs Random.

    A 240-variant biophysical fitness landscape in R^3 has a modest local peak near the initial
    screened variants and a higher global peak across a fitness valley. A Gaussian-process surrogate
    supplies posterior mean and epistemic uncertainty for each candidate.
    """
    n_pool, d = 240, 3
    x_pool = rng.uniform(-2.5, 2.5, size=(n_pool, d))
    local_peak = np.array([1.2, 1.0, 0.8])
    global_peak = np.array([-1.4, -1.2, -1.0])
    fitness = (
        1.1 * np.exp(-0.65 * ((x_pool - local_peak) ** 2).sum(1))
        + 2.6 * np.exp(-0.45 * ((x_pool - global_peak) ** 2).sum(1))
        + rng.normal(0, 0.04, size=n_pool)
    )
    # Initial 8 screened variants sit around the local peak so greedy exploitation gets trapped.
    dist_local = ((x_pool - local_peak) ** 2).sum(1)
    init_idx = np.argsort(dist_local)[:8]

    sq_dist = ((x_pool[:, None, :] - x_pool[None, :, :]) ** 2).sum(-1)
    K = np.exp(-0.35 * sq_dist)

    def run_policy(mode):
        observed = list(init_idx)
        pol_rng = np.random.default_rng(77)
        for _ in range(6):
            remaining = [i for i in range(n_pool) if i not in observed]
            if mode == "random":
                chosen = pol_rng.choice(remaining, size=5, replace=False).tolist()
            else:
                obs_arr = np.array(observed)
                k_oo = K[np.ix_(obs_arr, obs_arr)] + 0.05 * np.eye(len(obs_arr))
                k_ro = K[np.ix_(remaining, obs_arr)]
                inv_k = np.linalg.inv(k_oo)
                mu = k_ro @ (inv_k @ fitness[obs_arr])
                var = np.clip(1.0 - np.sum((k_ro @ inv_k) * k_ro, axis=1), 1e-6, None)
                std = np.sqrt(var)
                score = mu if mode == "greedy" else (mu + beta * std)
                top = np.argsort(-score)[:5]
                chosen = [remaining[i] for i in top]
            observed.extend(chosen)
        return float(fitness[observed].max()), float(np.mean(fitness[observed]))

    rand_best, _ = run_policy("random")
    greedy_best, _ = run_policy("greedy")
    ucb_best, _ = run_policy("ucb")
    return {
        "landscape_optimum": float(fitness.max()),
        "active_beta": float(beta),
        "active_random_best": rand_best,
        "active_greedy_best": greedy_best,
        "active_ucb_best": ucb_best,
    }


def calibration(c, cutoff=.25, beta=2.0):
    """Experiment 15. Temperature scaling, prevalence shift, abstention, and UCB active learning."""
    def sample(n, shift):
        h = c.rng.normal(size=n)
        truth = c.rng.binomial(1, sigmoid(h - shift))
        return 3 * h, truth

    z, y = sample(800, 0)
    t = temperature(z, y)
    result = {"temperature": t}
    for name, shift in [("matched", 0), ("shifted", 1.6)]:
        v, vy = sample(500, shift)
        p = sigmoid(v / t)
        take = (p < cutoff) | (p > 1 - cutoff)
        result[name] = {
            "raw": summary(v, vy, 1),
            "scaled": summary(v, vy, t),
            "coverage": float(take.mean()),
            "selective_accuracy": float(((p[take] > .5) == vy[take]).mean()) if take.any() else None,
            "brier_interval": bootstrap_brier(p, vy, 102),
        }
    result.update(_active_learning_loop(c.rng, beta=beta))
    return result
