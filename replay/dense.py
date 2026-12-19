"""Selected definitions from the parent study, dense.py."""

from itertools import product
from concurrent.futures import ThreadPoolExecutor
import numpy as np
from numpy.polynomial.legendre import leggauss
from sphere import STEP, units, rel
import continuous as con
from identity_field import operators, templates
from model import sensors, inverse
from ambiguity import inner, norm, spatial, remove
from signals import gain
from sources import save
from sheets import radial_expansion

L = 12

KIND = "four"

ORDER = 2


def voxels(z):
    i, j = np.indices((96, 72)).reshape(2, -1)
    xyz = np.c_[35.5 - j, 47.5 - i, np.full(len(i), z - 24.5)] * STEP
    keep = np.linalg.norm(xyz, axis=1) <= 0.078
    return i[keep], j[keep], xyz[keep]


def setup(cache, results):
    v = sensors(results)[1]
    _, V, b = con.layout(v, L, KIND)
    W = inverse(V, b)
    _, A, e = con.layout(v, L, KIND, 0.052, 0.3)
    deep = inverse(A, e)
    P, Q = operators(L, KIND)
    WW = np.pad(W, ((0, len(P) - len(W)), (0, 0)))
    core = Q @ (P.T @ WW)
    # Geometry-only matched cancellation on the original sparse lattice.
    # The hypothetical instantaneous scalp maps are isotropic in reference-
    # free channel space. Uses no observed EEG or outcome covariance.
    X, Y, Z, ref, D, inside = templates(results, cache, L, KIND)
    U = spatial(Z)
    R = remove(spatial(X), U)
    G = spatial(con.integrated(cache, L=L)[KIND])
    N = con.silent(L)
    H = (G.transpose(0, 2, 1) @ R).sum(0)
    H = N @ (N.T @ H)
    geom = -H * inner(R, R) / inner(H, H)
    if abs(1 + gain(R, G @ geom)) > 1e-9:
        raise ArithmeticError("geometry cancellation")
    Qr = radial_expansion(L - 1)
    radial = Qr @ inverse(V @ Qr, np.eye(Qr.shape[1]))
    checks = dict(
        isotropic_cancel_ratio=norm(geom) / norm(W),
        isotropic_gain=1 + gain(R, G @ geom),
        all_surface_leakage=norm(con.charge(L) @ geom) / norm(con.charge(L) @ W),
        sensor_leakage=norm(V @ geom) / norm(V @ W),
    )
    if max(checks["all_surface_leakage"], checks["sensor_leakage"]) > 1e-9:
        raise ArithmeticError("scalp")
    return dict(ref=W, deep=deep, core=core, geom=geom, radial=radial), checks


def maps(pos, W):
    """Compute all fields for a chunk of positions, including the two unsensed axes."""
    r = np.linalg.norm(pos, axis=1)
    n = units(pos)
    if max(r) >= con.materials(KIND)[0][0]:
        raise ValueError("sample outside brain")
    Y, g = con.harmonics(n, L + 3, True)
    out = {}
    radii, c = con.materials(KIND)
    for rho, degree, keys in ((0.072, L + 2, ("ref", "core", "geom", "radial")), (0.052, L, ("deep",))):
        deg = con.degree_ids(degree)
        q = len(deg)
        f, df = con.radial(r, degree, rho, 0.006)
        grad = (Y[:, :q] * df[:, deg])[..., None] * n[:, None, :] + (f[:, deg] / r[:, None])[
            ..., None
        ] * g[:, :q]
        p = np.arange(1, degree + 2)
        w = con.layers.weights(radii, c, con.layers.coefficients(radii, c, degree + 1))
        factor = (w / (2 * p + 1) * (rho / radii[0]) ** (p - 1) / radii[0] ** 2) * (
            r[:, None] / radii[0]
        ) ** p
        rots = np.cross(n[:, None, :], g)
        for k, ks in [(2, keys), (0, ("ref",)), (1, ("ref",))] if rho == 0.072 else [(2, keys)]:
            A = np.cross(np.eye(3)[k], grad).reshape(len(r), -1)
            for j, D in enumerate(con.derivative(degree), 1):
                A[:, 3 * (j - 1) ** 2 : 3 * j**2] += (rots[:, j * j : (j + 1) ** 2, k] @ D) * factor[
                    :, j - 1, None
                ]
            for key in ks:
                name = key if k == 2 else ("x" if k == 0 else "y")
                out[name] = (con.MU * A[:, : len(W[key])]) @ W[key]
    return out


def check_maps(W):
    from sphere import fibonacci

    loc = fibonacci(31) * np.linspace(0.01, 0.079, 31)[:, None]
    test = maps(loc, W)
    errors = {}
    for name, a in test.items():
        ref = "ref" if name in ("x", "y") else name
        axis = np.eye(3)[{"x": 0, "y": 1}.get(name, 2)]
        rho = 0.052 if name == "deep" else 0.072
        B = con.lead(loc, L + 2, rho, axis=axis, kinds=(KIND,))[KIND]
        errors[name] = rel(a, B[:, : len(W[ref])] @ W[ref])
    if max(errors.values()) > 1.0e-9:
        raise ArithmeticError(errors)
    return errors


def one(z, W, folder, redo=False):
    path = folder / f"slice_{z:02d}.npz"
    i, j, pos = voxels(z)
    inside = np.linalg.norm(abs(pos) + STEP * 0.5, axis=-1) < 0.066
    if not path.exists() or redo:
        g, w = leggauss(ORDER)
        out = {}
        for comb in product(range(ORDER), repeat=3):
            ids = list(comb)
            wt = np.prod(w[ids]) / 8
            for start in range(0, len(pos), 192):
                vals = maps(pos[start : start + 192] + g[ids] * STEP / 2, W)
                for k, A in vals.items():
                    if k not in out:
                        out[k] = np.zeros((len(pos), A.shape[1]))
                    out[k][start : start + len(A)] += A * wt
        if norm((out["ref"] + out["core"])[inside]) / norm(out["ref"][inside]) > 1e-8:
            raise ArithmeticError("dense core")
        temp = path.with_suffix(".tmp.npz")
        np.savez(temp, **{k: v.astype(np.float32) for k, v in out.items()})
        temp.replace(path)
    return len(pos), int(inside.sum())


def run(cache, results, jobs=1, redo=False):
    W, checks = setup(cache, results)
    checks.update(implementation_rel=check_maps(W))
    folder = cache / "dense"
    folder.mkdir(exist_ok=True, parents=True)
    np.savez(folder / "operators.npz", **W)
    with ThreadPoolExecutor(max_workers=jobs) as pool:
        allpts = []
        for z, v in enumerate(pool.map(lambda z: one(z, W, folder, redo), range(50))):
            allpts.append(v)
            print(z + 1, 50, v, flush=True)
    n, b = np.sum(allpts, axis=0)
    checks.update(n_voxels=int(n), n_interior=int(b), L=L, order=ORDER)
    save(results / "dense_checks.json", checks)
    print(checks, flush=True)
