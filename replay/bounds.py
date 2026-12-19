"""Selected definitions from the parent study, bounds.py."""

from __future__ import annotations
import numpy as np
from scipy.optimize import brentq
from ambiguity import norm, inner, current, remove

BUDGETS = (0.25, 0.5, 1.0, 1.5, 2.0, 4.0)


class Family:
    """Normalized A maps a Frobenius unit ball to EEG-equivalent field edits."""

    def __init__(self, G, E, R, W, C, N, Z=None):
        x, V = np.linalg.eigh(C)
        use = x > x.max() * 1e-11
        self.v = V[:, use] / np.sqrt(x[use])
        self.s = current(W, C)
        self.size = norm(R)
        if self.size < 1e-12 or self.s < 1e-12:
            raise ValueError("no design")
        self.N = N
        self.G = G @ N
        self.ET = self.v.T @ E * (self.s / self.size)
        self.Gt = self.G.transpose(0, 2, 1)
        self.Et = self.ET.transpose(0, 2, 1)
        self.BB = self.ET @ self.Et
        self.r = R / self.size
        self.dim = (N.shape[1], self.v.shape[1])
        self.z = None if Z is None else Z / norm(Z)
        self.h = None if Z is None else self.raw_adjoint(self.z)
        self.b = self.adjoint(self.r)

    def lift(self, u):
        return self.s * (self.N @ u @ self.v.T)

    def apply(self, u):
        return remove(self.G @ u @ self.ET, self.z)

    def raw_adjoint(self, y):
        return (self.Gt @ (y @ self.Et)).sum(0)

    def adjoint(self, y):
        return self.raw_adjoint(remove(y, self.z))

    def normal(self, x):
        d = (self.Gt @ ((self.G @ x) @ self.BB)).sum(0)
        if self.h is not None:
            d -= self.h * inner(self.h, x)
        return d


def subproblem(H, b, radius):
    # Solve min 2 b'u + u'Hu in ||u|| <= radius in the Krylov basis.
    d, V = np.linalg.eigh((H + H.T) * 0.5)
    d = np.maximum(d, 0)
    w = V.T @ b

    def coeff(x):
        return -w / np.maximum(1.0e-25, d + x)

    def fn(x):
        return norm(coeff(x)) - radius

    if fn(0) <= 0:
        return V @ coeff(0), 0.0
    mu = brentq(fn, 0.0, max(1.0, 2 * norm(b) / radius), xtol=1e-15, rtol=1e-13)
    ans = V @ coeff(mu)
    return ans * min(1.0, radius / norm(ans)), float(mu)


def certify(fam, u, radius):
    """Feasible u implies upper bound. Unit y implies lower bound."""
    f = fam.r + fam.apply(u)
    length = norm(f)
    if not length > 1e-14:
        raise ValueError("zero distance")
    y = f / length
    response = inner(y, fam.r)
    slope = norm(fam.adjoint(y))
    lo = max(0.0, response - radius * slope)
    if norm(u) > radius + 1e-9 or lo > length + 1e-8:
        raise ArithmeticError("infeasible bound")
    return f, dict(
        radius=radius,
        achieved_current=float(norm(u)),
        lower=float(lo),
        upper=float(length),
        gap=float(length - lo),
        white_sd_factor=float(1 / response),
        worst_gain=float(1 - radius * slope / response),
        ordinary_worst_gain=float(1 - radius * norm(fam.b)),
        ordinary_at_robust_adversary=float(inner(fam.r, f)),
        robust_at_ordinary_adversary=float(
            1 - radius * inner(fam.adjoint(y), fam.b) / (norm(fam.b) * response)
        ),
    )


def solve(fam, budgets=BUDGETS, tol=3e-6, maximum=1150):
    """Fully reorthogonalized Krylov solve, checked on the original operator."""
    n = int(np.prod(fam.dim))
    maximum = min(maximum, n)
    v = fam.b.ravel().copy()
    if norm(v) < 1e-14:
        raise ValueError("no reach")
    basis = np.zeros((maximum, n))
    hess = np.zeros((maximum, maximum))
    rhs = np.zeros(maximum)
    found = {}
    for i in range(maximum):
        v = v / norm(v)
        basis[i] = v
        Av = fam.normal(v.reshape(fam.dim)).ravel()
        Q = basis[: i + 1]
        coeff = Q @ Av
        hess[: i + 1, i] = coeff
        hess[i, : i + 1] = coeff
        rhs[i] = float(v @ fam.b.ravel())
        v = Av - Q.T @ coeff
        v -= Q.T @ (Q @ v)
        done = norm(v) < 1e-12 or (i + 1) == maximum
        if done or i + 1 in (8, 16, 28, 44, 64, 92, 128, 160, 220, 285, 360, 450, 550, 650, 770, 940):
            for budget in budgets:
                if budget in found:
                    continue
                c, mu = subproblem(hess[: i + 1, : i + 1], rhs[: i + 1], budget)
                u = (c @ Q).reshape(fam.dim)
                f, r = certify(fam, u, budget)
                if r["gap"] < tol:
                    r.update(steps=i + 1, multiplier=mu)
                    found[budget] = (fam.lift(u), r)
            if len(found) == len(budgets):
                return found
            if done:
                break
    raise ArithmeticError(("insufficient dual accuracy", i + 1, r["gap"], list(found)))
