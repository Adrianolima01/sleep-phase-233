"""Selected definitions from the parent study, uniform.py."""

from scipy.optimize import minimize
import numpy as np
from ambiguity import inner, norm, remove


def factor(W):
    u, s, v = np.linalg.svd(W, full_matrices=False)
    k = s > 1.0e-11 * s[0]
    return u[:, k], s[k, None] * v[k]


def polar(A):
    a, s, b = np.linalg.svd(A, full_matrices=False)
    return a @ b, float(s.sum())


def solve(A, tol=2.0e-6):
    """Maximize min_i <A_i,K> over contractions, returning a bracket."""
    n, m, k = A.shape
    if m < k:
        raise ValueError("insufficient output dimension for an isometric polar factor")
    flat = A.reshape(n, -1)

    def f(w):
        K, value = polar((w @ flat).reshape(m, k))
        return value, flat @ K.ravel()

    res = minimize(
        f,
        np.full(n, 1 / n),
        method="SLSQP",
        jac=True,
        constraints=dict(type="eq", fun=lambda x: x.sum() - 1, jac=lambda x: np.ones_like(x)),
        bounds=[(0.0, 1.0)] * n,
        options=dict(ftol=1.0e-13, maxiter=700),
    )
    p = np.maximum(res.x, 0.0)
    p /= p.sum()
    M = (p @ flat).reshape(m, k)
    K, upper = polar(M)
    lower = float((flat @ K.ravel()).min())
    gap = upper - lower
    if gap > tol or gap < -1.0e-8 or lower <= 0:
        raise ArithmeticError(("duality", lower, upper, res.message))
    return (
        p,
        K,
        dict(
            min_drop=lower,
            dual_drop=upper,
            gap=gap,
            radius_lower=1 / upper,
            radius_upper=1 / lower,
            iterations=int(res.nit),
            active=int(sum(p > 1.0e-7)),
            converged=bool(res.success),
        ),
    )


def gradient(G, X, U, E):
    Z = U @ E
    y = remove(X @ E, Z)
    H = (G.transpose(0, 2, 1) @ (y @ E.transpose(0, 2, 1))).sum(0) / inner(y, y)
    return H


def evidence(model, label, W, N, field, D):
    delta = norm(field @ D) / norm(field @ W)
    P = (W + D).T @ (W + D)
    Q = (W - D).T @ (W - D)
    R = W.T @ W
    s = dict(
        gram_discrepancy=norm(P - Q) / norm(R),
        orth_error=norm(W.T @ D) / norm(R),
        isometry_error=norm(D.T @ D - R) / norm(R),
        leakage=delta,
    )
    if max(s.values()) > 1.0e-7:
        raise ArithmeticError((model, label, s))
    return s
