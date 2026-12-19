"""Selected definitions from the parent study, resolution.py."""

import numpy as np
from scipy import sparse
from scipy.sparse.linalg import splu
from scipy.linalg import cho_solve, cho_factor, qr
from resolution_core import relative


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def sym(a):
    return (a + a.T) * 0.5


def metric_inverse(L, mm):
    """Return an SPD inverse action with a limited number of dense RHSs in memory."""
    if mm == 0:
        return lambda X: X
    M = sparse.eye(L.shape[0], format="csc") + L.tocsc() * (mm * 0.001) ** 2
    fac = splu(M, permc_spec="MMD_AT_PLUS_A", diag_pivot_thresh=0.0)

    def action(x):
        v = np.empty_like(x)
        for i in range(0, x.shape[1], 24):
            sl = slice(i, i + 24)
            v[:, sl] = fac.solve(x[:, sl])
        require(relative(M @ v, x) < 1e-9, "sparse metric inverse")
        return v

    return action


def project(A, C, L, mm):
    """Return the constrained Riesz directions and a feasibility diagnostic."""
    C = C / np.linalg.norm(C, axis=0)
    # Different boundary solvers have nearly parallel response directions.
    # Orthogonalize before the metric solve to avoid squaring that condition number.
    C, R = qr(C, mode="economic", overwrite_a=True)
    require(np.abs(np.diag(R)).min() > 1.0e-11, "dependent constraints")
    solve = metric_inverse(L, mm)
    V = solve(C)
    B = sym(C.T @ V)
    chol = cho_factor(B)
    coef = cho_solve(chol, V.T @ A)
    # Residual correction is useful when the two forward solvers are similar.
    Y = solve(A) - V @ coef
    e = C.T @ Y
    corr = cho_solve(chol, e)
    Y -= V @ corr
    residual = Y + (mm * 0.001) ** 2 * (L @ Y) + C @ (coef + corr)
    checks = dict(
        riesz_error=relative(residual, A),
        constraint_error=float(np.linalg.norm(C.T @ Y) / np.linalg.norm(Y)),
        min_cholesky_diagonal=float(np.min(np.diag(chol[0]))),
    )
    require(max(checks["riesz_error"], checks["constraint_error"]) < 1.0e-8, "unstable constraints")
    return Y, checks


def root_pair(H):
    ev, Z = np.linalg.eigh(sym(H))
    require(ev.min() > 1.0e-14 * ev.max(), "poor polar conditioning")
    return float(np.sqrt(ev).sum()), (Z / np.sqrt(ev)) @ Z.T
