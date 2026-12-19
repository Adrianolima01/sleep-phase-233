"""Selected definitions from the parent study, identity_field.py."""

from __future__ import annotations
from functools import lru_cache
import numpy as np
from scipy.linalg import block_diag
import continuous as con
import layers
from sphere import STEP, rel, surface_rule
from model import sensors, grid, inverse
from ambiguity import norm


@lru_cache(maxsize=12)
def paired(L):
    """Columns are normalized vector harmonics for l=1,...,L+1."""
    n, w = surface_rule(L + 5)
    Y, g = con.harmonics(n, L + 2, True)
    A = []
    B = []
    for j, D in enumerate(con.derivative(L), 1):
        i = slice(j * j, (j + 1) ** 2)
        v = (g[:, i] - (j + 1) * Y[:, i, None] * n[:, None, :]) / np.sqrt((j + 1) * (2 * j + 1))
        y = Y[:, (j + 1) ** 2 : (j + 2) ** 2] * w[:, None] / (4 * np.pi)
        b = np.einsum("ij,imk->jkm", y, v, optimize=True).reshape(3 * (2 * j + 3), -1)
        A.append(D.T / np.sqrt(j * (2 * j + 1)))
        B.append(b)
    plus = np.pad(block_diag(*A), ((0, 3 * ((L + 3) ** 2 - (L + 1) ** 2)), (0, 0)))
    minus = np.pad(block_diag(*B), ((12, 0), (0, 0)))
    Q = np.c_[plus, minus]
    if abs(Q.T @ Q - np.eye(Q.shape[1])).max() > 1e-8:
        raise ArithmeticError("harmonic pairing")
    return plus, minus


def ratio(L, kind, rho=0.072):
    r, c = con.materials(kind)
    ell = np.arange(1, L + 2)
    w = layers.weights(r, c, layers.coefficients(r, c, L + 1))
    return -np.sqrt(ell * (ell + 1)) * w * (rho / r[0]) ** (2 * ell + 1)


def operators(L, kind, rho=0.072):
    A, B = paired(L)
    p = ratio(L, kind, rho)
    return A, B * p[con.degree_ids(L + 1)[1:] - 1]


def templates(results, cache, L=12, kind="four"):
    dirs = sensors(results)[1]
    A, B = operators(L, kind)
    _, V, b = con.layout(dirs, L, kind)
    W = inverse(V, b)
    W = np.pad(W, ((0, A.shape[0] - len(W)), (0, 0)))
    if rel(A @ (A.T @ W), W) > 1.0e-9:
        raise ArithmeticError("reference must be regular")
    D = B @ (A.T @ W)
    Vfull = con.voltage(dirs, L + 2, kind=kind) * 0.001
    if norm(Vfull @ D) / norm(Vfull @ W) > 1e-9:
        raise ArithmeticError("visibility")
    G = con.integrated(cache, L=L + 2)[kind]
    X = G @ W
    Y = G @ D
    _, Z, bz = con.layout(dirs, L, kind, 0.052, 0.30)
    U = con.integrated(cache, L=L, rho=0.052)[kind] @ inverse(Z, bz)
    pos = grid()[1]
    inside = np.linalg.norm(abs(pos) + STEP * 0.5, axis=-1) < 0.066
    if norm((X + Y)[inside]) / norm(X[inside]) > 1e-9:
        raise ArithmeticError("core")
    return X, Y, U, W, D, inside
