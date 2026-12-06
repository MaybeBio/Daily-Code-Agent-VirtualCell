"""
Does the control covariance identify the response operator?

Ground truth: linear SDE  dx = J x dt + D^{1/2} dW  at steady state.
  - stationary covariance C solves  J C + C J' + D = 0   (Lyapunov)
  - constant input u gives            dx = -J^{-1} u
So the TRUE response operator is R = -J^{-1}, and knockdown of gene g
produces k * column g of J^{-1}.

Question: given only (a) a noisy structural skeleton and (b) control cells,
can we recover R better than diffusion / Neumann baselines?

The Lyapunov estimator never sees J_true. Support comes from the corrupted
skeleton, C from a finite sample of simulated control cells.
"""
import numpy as np
from scipy.linalg import solve_continuous_lyapunov


# ------------------------------------------------------------ ground truth
def make_system(n=120, density=0.05, seed=0):
    rng = np.random.default_rng(seed)
    A = np.zeros((n, n))
    mask = rng.random((n, n)) < density
    np.fill_diagonal(mask, False)
    signs = rng.choice([-1.0, 1.0], size=(n, n), p=[0.45, 0.55])
    A[mask] = signs[mask] * rng.gamma(2.0, 0.35, mask.sum())

    # self-degradation, tuned so the system is stable
    J = A.copy()
    np.fill_diagonal(J, -(1.0 + rng.gamma(2.0, 0.5, n)))
    for _ in range(200):
        lam = np.linalg.eigvals(J).real.max()
        if lam < -0.05:
            break
        J[np.diag_indices(n)] -= (lam + 0.15)

    D = np.diag(rng.lognormal(0.0, 0.5, n))          # gene-specific noise
    C = solve_continuous_lyapunov(J, -D)
    C = (C + C.T) / 2
    return J, D, C


def sample_control(C, n_cells, rng):
    L = np.linalg.cholesky(C + 1e-8 * np.eye(len(C)))
    Z = rng.normal(size=(n_cells, len(C)))
    X = Z @ L.T
    return np.cov(X, rowvar=False)


def corrupt_skeleton(J, drop=0.20, false_rate=0.20, seed=1):
    """What a curated database actually gives you: most edges, some missing,
    some spurious. Signs are kept where the edge is real."""
    rng = np.random.default_rng(seed)
    n = len(J)
    S = (np.abs(J) > 0)
    np.fill_diagonal(S, False)
    true_e = np.argwhere(S)
    keep = rng.random(len(true_e)) > drop
    S2 = np.zeros_like(S)
    S2[true_e[keep, 0], true_e[keep, 1]] = True
    n_false = int(false_rate * S.sum())
    for _ in range(n_false):
        i, j = rng.integers(0, n, 2)
        if i != j:
            S2[i, j] = True
    np.fill_diagonal(S2, True)                        # diagonal always free
    return S2


# ------------------------------------------------------- estimators of R
def R_from_J(J):
    return -np.linalg.inv(J)


def lyapunov_fit(C_hat, support, D_assumed, ridge=1e-3):
    """Least squares for J s.t. J C + C J' = -D, supp(J) subset of support.

    Linear in the free entries of J. The support constraint is what makes the
    problem identifiable: without it the solution set has n(n-1)/2 free
    antisymmetric directions.
    """
    n = C_hat.shape[0]
    idx = np.argwhere(support)
    iu, ju = np.triu_indices(n)
    wt = np.where(iu == ju, 1.0, np.sqrt(2.0))        # exact Frobenius metric

    M = np.empty((len(iu), len(idx)))
    col = np.empty((n, n))
    for k, (i, j) in enumerate(idx):
        col[:] = 0.0
        col[i, :] += C_hat[j, :]
        col[:, i] += C_hat[:, j]
        M[:, k] = col[iu, ju] * wt

    b = (-D_assumed)[iu, ju] * wt
    MtM = M.T @ M
    MtM[np.diag_indices_from(MtM)] += ridge * np.trace(MtM) / len(idx)
    theta = np.linalg.solve(MtM, M.T @ b)

    J = np.zeros((n, n))
    J[idx[:, 0], idx[:, 1]] = theta

    lam = np.linalg.eigvals(J).real.max()             # enforce stability
    if lam > -1e-3:
        J[np.diag_indices(n)] -= (lam + 0.1)
    return J


def neumann_from_skeleton(support, signs, alpha):
    """Structure only, no data: (I - alpha A)^{-1}. Sums all path lengths."""
    n = len(support)
    A = np.zeros((n, n))
    off = support.copy()
    np.fill_diagonal(off, False)
    A[off] = signs[off]
    A = A / (np.abs(np.linalg.eigvals(A)).max() + 1e-9)
    return np.linalg.inv(np.eye(n) - alpha * A)


def heat_kernel(support, t):
    """The usual diffusion embedding: undirected, unsigned."""
    n = len(support)
    A = support.astype(float)
    np.fill_diagonal(A, 0)
    A = ((A + A.T) > 0).astype(float)
    d = A.sum(1) + 1e-9
    L = np.eye(n) - A / np.sqrt(np.outer(d, d))
    ev, V = np.linalg.eigh(L)
    return (V * np.exp(-t * ev)) @ V.T


# ------------------------------------------------------------- evaluation
def col_corr(R_hat, R_true, cols):
    out = []
    for g in cols:
        a, b = R_hat[:, g].copy(), R_true[:, g].copy()
        a[g] = b[g] = 0.0                             # ignore the self-effect
        if a.std() < 1e-12:
            out.append(0.0)
            continue
        out.append(np.corrcoef(a, b)[0, 1])
    return float(np.nanmean(out))


def pdisc(R_hat, R_true, cols):
    """Normalised rank of the true profile. 0 = perfect, 0.5 = chance."""
    P = R_hat[:, cols].T.copy()
    Y = R_true[:, cols].T.copy()
    for k, g in enumerate(cols):
        P[k, g] = Y[k, g] = 0.0
    Pz = (P - P.mean(1, keepdims=True)) / (P.std(1, keepdims=True) + 1e-12)
    Yz = (Y - Y.mean(1, keepdims=True)) / (Y.std(1, keepdims=True) + 1e-12)
    S = Pz @ Yz.T / P.shape[1]
    m = len(cols)
    r = (S > S[np.arange(m), np.arange(m)][:, None]).sum(1)
    return float(np.mean(r / (m - 1)))


def tune(build, grid, R_true, train):
    best, arg = -2, None
    for v in grid:
        s = col_corr(build(v), R_true, train)
        if s > best:
            best, arg = s, v
    return build(arg), arg


def run(n=120, n_cells=4000, seed=0, drop=0.20, false_rate=0.20,
        misspecify_D=False, verbose=True):
    rng = np.random.default_rng(seed + 99)
    J, D, C = make_system(n=n, seed=seed)
    R_true = R_from_J(J)
    C_hat = sample_control(C, n_cells, rng)
    S = corrupt_skeleton(J, drop, false_rate, seed=seed + 5)
    signs = np.sign(J) + (np.sign(J) == 0) * 1.0      # skeleton knows signs

    genes = rng.permutation(n)
    train, test = genes[:n // 2], genes[n // 2:]

    D_use = np.eye(n) * np.mean(np.diag(D)) if misspecify_D else D
    J_hat = lyapunov_fit(C_hat, S, D_use)

    res = {}
    res["oracle  -J_true^-1"] = R_true
    res["Lyapunov -J_hat^-1"] = R_from_J(J_hat)
    res["precision C^-1"] = np.linalg.inv(C_hat)
    res["covariance C"] = C_hat
    res["Neumann (signed)"] = tune(
        lambda a: neumann_from_skeleton(S, signs, a),
        [0.1, 0.25, 0.4, 0.55, 0.7, 0.85, 0.95], R_true, train)[0]
    res["heat kernel"] = tune(
        lambda t: heat_kernel(S, t),
        [0.25, 0.5, 1, 2, 4, 8], R_true, train)[0]

    if verbose:
        print(f"\nn={n} genes, {n_cells} control cells, "
              f"skeleton: -{int(drop*100)}% edges / +{int(false_rate*100)}% false"
              f"{', D misspecified' if misspecify_D else ''}")
        print(f"  {'estimator':<22} {'col-corr':>9} {'pdisc':>8}")
        for k, R in res.items():
            print(f"  {k:<22} {col_corr(R, R_true, test):>9.3f} "
                  f"{pdisc(R, R_true, test):>8.3f}")
    return {k: (col_corr(R, R_true, test), pdisc(R, R_true, test))
            for k, R in res.items()}


if __name__ == "__main__":
    run(seed=0)
    run(seed=1, n_cells=500)
    run(seed=2, drop=0.45, false_rate=0.45)
    run(seed=3, misspecify_D=True)
