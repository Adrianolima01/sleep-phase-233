"""Selected definitions from the parent study, ambiguity.py."""

from __future__ import annotations
import numpy as np
from scipy.linalg import null_space
from model import grid
from signals import gain


def inner(x, y):
    return float(np.sum(x * y))


def norm(x):
    return np.sqrt(inner(x, x))


def remove(x, z):
    if z is None:
        return x
    if not inner(z, z) > 1e-28:
        raise ValueError("unidentified alternative")
    return x - z * gain(z, x)


def spatial(G, degree=1, coords=None):
    if degree < 0:
        return G
    if coords is None:
        coords = grid()[1]
    x, y = coords[..., 0] * 100, coords[..., 1] * 100
    cols = [np.ones_like(x)]
    if degree >= 1:
        cols.extend([x, y])
    if degree >= 2:
        cols.extend([x * x, x * y, y * y])
    Q = np.linalg.qr(np.stack(cols, axis=-1), mode="reduced")[0]
    return G - Q @ (Q.transpose(0, 2, 1) @ G)


def residual_time(levels, reg=None):
    """Difference levels, remove each temporal span per slice. No pooled time axes."""
    E = np.diff(levels, axis=-1)
    E -= E.mean(-1, keepdims=True)
    if reg is None:
        return E, [1] * len(E)
    Z = np.diff(reg, axis=-1)
    Z -= Z.mean(axis=-1, keepdims=True)
    ranks = []
    for i, z in enumerate(Z):
        z = z / np.maximum(np.linalg.norm(z, axis=1, keepdims=True), 1e-14)
        _, s, v = np.linalg.svd(z, full_matrices=False)
        q = v[s > 1e-10 * s[0]]
        E[i] -= (E[i] @ q.T) @ q
        ranks.append(1 + len(q))
    return E, ranks


def covariance(levels):
    c = levels.transpose(1, 0, 2).reshape(levels.shape[1], -1)
    return c @ c.T / c.shape[1]


def inverse_cov(C, tol=1.0e-11):
    d, V = np.linalg.eigh(C)
    keep = d > d.max() * tol
    if not np.any(keep):
        raise ValueError("zero design covariance")
    return (V[:, keep] / d[keep]) @ V[:, keep].T


def current(W, C):
    return float(np.sqrt(max(0.0, inner(W @ C, W))))


def kernel(L, restriction=None):
    """Orthonormal basis of current changes preserving all scalp differences."""
    lead = L - L.mean(0)
    if restriction is None:
        return null_space(lead, rcond=1e-10)
    U, s, _ = np.linalg.svd(restriction, full_matrices=False)
    U = U[:, s > 1e-10 * s[0]]
    return U @ null_space(lead @ U, rcond=1e-10)
