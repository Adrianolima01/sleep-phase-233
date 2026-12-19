"""Selected definitions from the parent study, sheets.py."""

from __future__ import annotations
import numpy as np
from functools import lru_cache
from scipy.linalg import null_space
import continuous as con
from sphere import surface_rule
from model import heads
from ambiguity import kernel

REP = 12


@lru_cache(maxsize=12)
def radial_expansion(L):
    """p(n) n for scalar degrees 1..L. Omit the constant, magnetically trivial."""
    u, w = surface_rule(L + 3)
    Y = con.harmonics(u, L + 1)
    Q = np.einsum(
        "ik,ij,ic->kcj", Y * (w[:, None] / (4 * np.pi)), Y[:, 1 : (L + 1) ** 2], u, optimize=True
    )
    Q = Q.reshape(-1, (L + 1) ** 2 - 1)
    if abs(Q.T @ Q - np.eye(Q.shape[1])).max() > 1e-9:
        raise ArithmeticError("radial norms")
    return Q


def radial_pair(dirs, kind, L, top, low, rho=0.072, depth=0.052):
    """Two sheets of outward-oriented dipoles. Ratios preserve all multipoles.
    In the reference only the outer sheet is active. Both can change.
    """
    Q = radial_expansion(L)
    d = Q.shape[1]
    outer = con.voltage(dirs, L + 1, rho, kind) @ Q * 0.001
    inner_lead = con.voltage(dirs, L + 1, depth, kind) @ Q * 0.001
    A = np.c_[outer, inner_lead]
    k = (depth / rho) ** (con.degree_ids(L)[1:] - 1)
    N = np.vstack([-np.diag(k), np.eye(d)]) / np.sqrt(1 + k * k)
    lam = np.vstack([np.eye(d), np.zeros((d, d))])
    B = np.concatenate((top[:, :, : Q.shape[0]] @ Q, low[:, :, : Q.shape[0]] @ Q), axis=-1)
    if np.max(abs(A @ N)) > 1e-10:
        raise ArithmeticError("radial invisibility")
    return (None, A, lam), B, N


def setup(dirs, L, kind, top, low, radial=False, width=0.0):
    if radial:
        cap = L - 1
        src, B, N = radial_pair(dirs, kind, cap, top, low)
        constraints = {"radial_pair": N}
    else:
        src = con.layout(dirs, L, kind, width=width)
        B = top[:, :, : src[1].shape[1]]
        constraints = {
            "sensors": kernel(src[1]),
            "surface": con.silent(L),
            "loops": con.silent(L, True),
        }
        if L == REP:
            # Silent poloidal part, orthogonal to the tangential loops.
            P = con.silent(L)
            P = P @ null_space(con.silent(L, True).T @ P, rcond=1e-10)
            constraints["poloidal"] = P
    deep = con.layout(dirs, L, kind, 0.052, 0.30)
    g = {"shell": src, "deep_smooth": deep}
    b = {"shell": B, "deep_smooth": low[:, :, : deep[1].shape[1]]}
    return g, b, heads(g), constraints
