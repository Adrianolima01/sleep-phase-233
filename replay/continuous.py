"""Selected definitions from the parent study, continuous.py."""

from functools import lru_cache
from pathlib import Path
from hashlib import sha256
from itertools import product
import numpy as np
from scipy.special import sph_harm_y_all
from scipy.linalg import block_diag, null_space
from numpy.polynomial.legendre import leggauss
import layers
from sphere import R, SIGMA, UP, MU, STEP, surface_rule, units
from model import grid


def degree_ids(L):
    return np.repeat(np.arange(L + 1), 2 * np.arange(L + 1) + 1)


def harmonics(n, L, gradient=False):
    """Columns l^2..(l+1)^2-1 use orders -l..l (imag, zonal, real)."""
    n = units(n)
    phi = np.arctan2(n[:, 1], n[:, 0])
    sin_theta = np.hypot(n[:, 0], n[:, 1])
    theta = np.arctan2(sin_theta, n[:, 2])
    deg = degree_ids(L)
    m = np.arange(len(deg)) - deg * (deg + 1)
    factor = np.sqrt(4 * np.pi) * np.where(m == 0, 1.0, np.sqrt(2.0))

    def real(z):
        values = z[deg, np.abs(m)].T
        return np.where(m < 0, values.imag, values.real) * factor

    if not gradient:
        return real(sph_harm_y_all(L, L, theta, phi))
    if sin_theta.min() < 1.0e-12:
        raise ValueError("rotate the quadrature off poles")
    value, der = sph_harm_y_all(L, L, theta, phi, diff_n=1)
    nphi = np.column_stack([-np.sin(phi), np.cos(phi), np.zeros(len(phi))])
    ntheta = np.cross(nphi, n)
    g = real(der[..., 0])[..., None] * ntheta[:, None, :]
    g += real(der[..., 1])[..., None] * (nphi / sin_theta[:, None])[:, None, :]
    return real(value), g


@lru_cache(maxsize=24)
def derivative(L):
    """Exact angular quadrature for grad(r^l Y_lm) on the unit sphere.

    Each component of the derivative of a solid harmonic of degree l is
    a solid harmonic of degree l-1. Its squared vector norm is l(2l+1).
    """
    n, w = surface_rule(L + 3)
    y, g = harmonics(n, L + 1, True)
    blocks = []
    for l in range(1, L + 2):
        j = slice(l * l, (l + 1) ** 2)
        a = l * y[:, j, None] * n[:, None, :] + g[:, j]
        b = y[:, (l - 1) ** 2 : l * l] * (w[:, None] / (4 * np.pi))
        D = np.einsum("imc,ij->mjc", a, b, optimize=True).reshape(2 * l + 1, -1)
        if abs(D @ D.T - l * (2 * l + 1) * np.eye(2 * l + 1)).max() > 1e-8:
            raise ArithmeticError("solid harmonic normalization")
        blocks.append(D)
    return tuple(blocks)


def charge(L):
    """The unscaled spherical multipole map, without a monopole."""
    return block_diag(*derivative(L))


@lru_cache(maxsize=32)
def silent(L, loops=False):
    """All-surface invisible basis or its strictly divergence-free subset."""
    if loops:
        # n cross grad_S Y_l is tangential, surface-solenoidal, and has
        # components only in scalar degree l. Convolution by the finite ball
        # preserves zero divergence and support inside the brain.
        n, w = surface_rule(L + 3)
        y, g = harmonics(n, L, True)
        blocks = []
        for l in range(1, L + 1):
            j = slice(l * l, (l + 1) ** 2)
            v = np.cross(n[:, None, :], g[:, j]) / np.sqrt(l * (l + 1))
            b = y[:, j] * (w[:, None] / (4 * np.pi))
            B = np.einsum("ij,imc->jcm", b, v, optimize=True).reshape(3 * (2 * l + 1), -1)
            blocks.append(B)
        N = np.pad(block_diag(*blocks), ((3, 0), (0, 0)))
    else:
        N = block_diag(*(null_space(d, rcond=1.0e-11) for d in derivative(L)))
    if abs(charge(L) @ N).max() > 1e-9 or abs(N.T @ N - np.eye(N.shape[1])).max() > 1e-9:
        raise ArithmeticError("invalid silent basis")
    return N


def materials(kind):
    if kind == "one":
        return np.array([R]), np.array([SIGMA])
    if kind == "four":
        return layers.RADII, layers.CONDUCT
    raise ValueError(kind)


def voltage(n, L, rho=0.072, kind="one"):
    r, c = materials(kind)
    if not 0.0 < rho < r[0]:
        raise ValueError("source radius")
    l = degree_ids(L + 1)[1:]
    T = layers.coefficients(r, c, L + 1)[-1]
    f = T[l - 1] / (2 * l + 1) * (rho / r[-1]) ** (l - 1) / (4 * np.pi * c[0] * r[-1] ** 2)
    return (harmonics(n, L + 1)[:, 1:] * f) @ charge(L)


def radial(r, L, rho=0.072, a=0.006):
    """Funk-Hecke eigenvalues and their derivatives, for a uniform source ball.

    Use distance as integration variable. Both polynomials on either side
    of the ball boundary are integrated exactly up to rounding. Outside
    the straddling band use the point-source expression to avoid cancellation.
    """
    r = np.asarray(r)
    if r.ndim != 1 or r.min() <= 0 or rho <= 0 or a < 0:
        raise ValueError("radii")
    l = np.arange(L + 1)
    low = np.minimum(r, rho)[:, None]
    high = np.maximum(r, rho)[:, None]
    f = (low / high) ** l / ((2 * l + 1) * high)
    df = f / np.asarray(r)[:, None] * np.where(r[:, None] > rho, -(l + 1), l)
    within = np.abs(r - rho) < a
    if not within.any():
        if a == 0 and np.any(r == rho):
            raise ValueError("singular sheet")
        return f, df
    x = r[within, None]
    dmin = np.abs(x - rho)
    dmax = x + rho
    xi, w = leggauss(L + 2)

    def J(d):
        return np.where(d < a, (d / a) * (3 - (d / a) ** 2) / 2, 1.0)

    value = np.zeros((len(x), L + 1))
    boundary = J(dmax) * (-1.0) ** l - np.sign(x - rho) * J(dmin)
    slope = boundary.copy()
    mid = np.minimum(a, dmax)
    for left, right in ((dmin, mid), (mid, dmax)):
        d = (left + right + (right - left) * xi) / 2
        weight = J(d) * w * (right - left) / 2
        t = (x * x + rho * rho - d * d) / (2 * x * rho)
        dt = 1 / rho - t / x
        p = np.ones_like(t)
        dp = np.zeros_like(t)
        prev = dprev = dp
        for j in range(L + 1):
            value[:, j] += np.sum(weight * p, axis=1)
            slope[:, j] += np.sum(weight * dt * dp, axis=1)
            temp = ((2 * j + 1) * (p + t * dp) - j * dprev) / (j + 1)
            prev, p = p, ((2 * j + 1) * t * p - j * prev) / (j + 1)
            dprev, dp = dp, temp
    f[within] = value / (2 * x * rho)
    df[within] = slope / (2 * x * rho) - f[within] / x
    return f, df


def lead(pos, L, rho=0.072, a=0.006, axis=UP, kinds=("one", "four")):
    """All Cartesian components. A separate matrix for each conductor."""
    pos = np.asarray(pos)
    r = np.linalg.norm(pos, axis=1)
    n = units(pos)
    y, g = harmonics(n, L + 1, True)
    k = units(axis)
    deg = degree_ids(L)
    q = len(deg)
    f, df = radial(r, L, rho, a)
    grad = (y[:, :q] * df[:, deg])[..., None] * n[:, None, :] + (f[:, deg] / r[:, None])[..., None] * g[
        :, :q
    ]
    primary = np.cross(k, grad).reshape(len(r), -1)
    tang = np.cross(n[:, None, :], g) @ k
    out = {}
    for kind in kinds:
        radii, c = materials(kind)
        if r.max() >= radii[0] or rho + a >= radii[0]:
            raise ValueError("outside inner shell")
        l = np.arange(1, L + 2)
        w = layers.weights(radii, c, layers.coefficients(radii, c, L + 1))
        factor = (w / (2 * l + 1) * (rho / radii[0]) ** (l - 1) / radii[0] ** 2) * (
            r[:, None] / radii[0]
        ) ** l
        A = primary.copy()
        for j, D in enumerate(derivative(L), 1):
            A[:, 3 * (j - 1) ** 2 : 3 * j**2] += (tang[:, j * j : (j + 1) ** 2] @ D) * factor[
                :, j - 1, None
            ]
        out[kind] = MU * A
    return out


def integrated(cache, L=12, rho=0.072, a=0.006, order=2):
    folder = Path(cache) / "lead"
    folder.mkdir(exist_ok=True, parents=True)
    points = grid()[1].reshape(-1, 3)
    g, w = leggauss(order)
    inputs = (
        str((L, rho, a, order)).encode()
        + STEP.tobytes()
        + points.tobytes()
        + Path(__file__).read_bytes()
        + Path(layers.__file__).read_bytes()
    )
    path = folder / ("continuous_" + sha256(inputs).hexdigest() + ".npz")
    if not path.is_file():
        A = {kind: np.zeros((len(points), 3 * (L + 1) ** 2)) for kind in ("one", "four")}
        for part, comb in enumerate(product(range(order), repeat=3), 1):
            print("Continuous quadrature", rho, L, part, "of", order**3, flush=True)
            ix = list(comb)
            for i in range(0, len(points), 256):
                B = lead(points[i : i + 256] + g[ix] * STEP / 2, L, rho, a)
                for kind, G in B.items():
                    A[kind][i : i + len(G)] += G * np.prod(w[ix]) / 8
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, **{k: v.reshape(50, -1, v.shape[-1]) for k, v in A.items()})
        tmp.replace(path)
    with np.load(path, allow_pickle=False) as d:
        return {k: d[k] for k in d.files}


def layout(directions, L, kind="one", rho=0.072, width=0.0):
    lead = voltage(directions, L, rho, kind) * 0.001
    d = degree_ids(L)
    b = np.diag(np.repeat(np.exp(-0.5 * d * (d + 1) * width**2), 3))
    return None, lead, b
