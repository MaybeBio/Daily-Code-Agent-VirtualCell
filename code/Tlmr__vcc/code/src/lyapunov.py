"""
Lyapunov fit of J from a control covariance matrix, constrained to a given
support (Stage 2: context adaptation). Ported from lyapunov_test.py's
lyapunov_fit -- the synthetic ground-truth/simulation helpers in that file
(make_system, sample_control, corrupt_skeleton, the estimator comparison in
run()) stay there as the validation harness; this module is only the
production estimator itself.

Ground truth this assumes: linear SDE dx = J x dt + D^{1/2} dW at steady
state, stationary covariance C solving J C + C J' + D = 0. Without a support
constraint the solution set has n(n-1)/2 free antisymmetric directions
(verified in jacobian_demo.py) -- support is what makes this identifiable,
not a regularisation nicety.
"""
import numpy as np


def lyapunov_fit(C_hat: np.ndarray, support: np.ndarray, D_assumed: np.ndarray,
                  ridge: float = 1e-3) -> np.ndarray:
    """Least squares for J s.t. J C + C J' = -D, supp(J) subset of support.

    Linear in the free entries of J (upper-triangular equations, Frobenius
    metric via the sqrt(2) off-diagonal weight). Enforces stability by
    shifting the diagonal if the fitted J isn't already stable.
    """
    n = C_hat.shape[0]
    idx = np.argwhere(support)
    iu, ju = np.triu_indices(n)
    wt = np.where(iu == ju, 1.0, np.sqrt(2.0))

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

    lam = np.linalg.eigvals(J).real.max()
    if lam > -1e-3:
        J[np.diag_indices(n)] -= (lam + 0.1)
    return J
