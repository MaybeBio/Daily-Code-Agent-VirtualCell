import numpy as np
from scipy.linalg import solve_continuous_lyapunov
np.set_printoptions(precision=3, suppress=True)

# ---------------------------------------------------------------- 1. Jacobian
# Genes A, B, C.  J[i,j] = d(dx_i/dt)/dx_j  -- row i = what drives gene i.
#   A: self-degradation only
#   B: activated by A (+2), repressed by C (-3), self -1
#   C: activated by A (+1.5), self -1
J = np.array([[-1.0, 0.0,  0.0],
              [ 2.0, -1.0, -3.0],
              [ 1.5,  0.0, -1.0]])
print("J =\n", J)
print("eigenvalues:", np.linalg.eigvals(J), "-> stable\n")

R = -np.linalg.inv(J)                      # response operator
print("R = -J^-1 =\n", R, "\n")

k = 1.0                                     # knockdown strength on A
u = np.array([-k, 0, 0])                    # reduced production of A
print("knockdown of A:  dx =", R @ u)
print("  direct path  A->B          = +2.0")
print("  indirect     A->C->B       = 1.5 * -3 = -4.5")
print("  net                        = -2.5  -> B goes UP when A is knocked down\n")

# ------------------------------------------------- 2. feedback amplification
print("--- positive feedback loop, gain = 1/(1-ab) ---")
for ab in [0.0, 0.5, 0.9, 0.99]:
    a = np.sqrt(ab) if ab > 0 else 0.0
    J2 = np.array([[-1.0, a], [a, -1.0]])
    R2 = -np.linalg.inv(J2)
    print(f"  a*b={ab:4.2f}   R2[0,0]={R2[0,0]:8.3f}   "
          f"(1 hop only would give {1.0:.3f})")
print()

# ------------------------------------------------------------- 3. Lyapunov
D = np.diag([1.0, 1.0, 1.0])
C = solve_continuous_lyapunov(J, -D)
print("D =\n", D)
print("C (stationary covariance) =\n", C)
print("residual ||JC + CJ' + D|| =", np.linalg.norm(J @ C + C @ J.T + D), "\n")

corr = C / np.sqrt(np.outer(np.diag(C), np.diag(C)))
print("correlation matrix =\n", corr, "\n")

# ------------------------------------------------- 4. identifiability problem
print("--- same C, different J ---")
Cinv = np.linalg.inv(C)
S = np.array([[ 0.0,  0.8, -0.5],      # any antisymmetric matrix
              [-0.8,  0.0,  0.3],
              [ 0.5, -0.3,  0.0]])
J_alt = (-D / 2 + S) @ Cinv
print("J_alt =\n", J_alt)
print("residual ||J_alt C + C J_alt' + D|| =",
      np.linalg.norm(J_alt @ C + C @ J_alt.T + D))
print("R_alt = -J_alt^-1 =\n", -np.linalg.inv(J_alt))
print("-> identical covariance, completely different predictions\n")

# check the original is of the same form
print("recovering J from C via (-D/2 + S)C^-1 with the RIGHT S:")
S_true = J @ C + D / 2
print("  S_true antisymmetric?", np.allclose(S_true, -S_true.T))
print("  reconstructed J =\n", (-D / 2 + S_true) @ Cinv, "\n")

# ------------------------------------------------ 5. sparsity fixes it
print("--- constrain support to the true zeros ---")
support = (np.abs(J) > 1e-12)
print("support (True = edge allowed):\n", support)

idx = np.argwhere(support)
iu, ju = np.triu_indices(3)
wt = np.where(iu == ju, 1.0, np.sqrt(2.0))
M = np.empty((len(iu), len(idx)))
for kk, (i, j) in enumerate(idx):
    col = np.zeros((3, 3))
    col[i, :] += C[j, :]
    col[:, i] += C[:, j]
    M[:, kk] = col[iu, ju] * wt
b = (-D)[iu, ju] * wt
theta, *_ = np.linalg.lstsq(M, b, rcond=None)
J_fit = np.zeros((3, 3))
J_fit[idx[:, 0], idx[:, 1]] = theta
print("J recovered from C + support =\n", J_fit)
print("max |J_fit - J| =", np.abs(J_fit - J).max())
print("\nequations:", len(iu), " unknowns:", len(idx),
      " (unconstrained would be 9 unknowns for 6 equations)")
