"""Selected definitions from the parent study, resolution_core.py."""

import numpy as np
from scipy import sparse
from scipy.sparse.csgraph import connected_components
from anatomy import geometry, cortex, graph, basis, columns, primary
from boundary import stack
from ambiguity import residual_time, remove, spatial, inner
from study import data
from model import inverse
from sources import read
from uniform import factor
from folded import arrays, centered


def relative(x, y):
    return float(np.linalg.norm(x - y) / np.linalg.norm(y))


def roughness(mesh, good, mass):
    """Energy of scalar piecewise-linear amplitude per area in mass coordinates, m^-2."""
    tri = np.all(good[mesh.faces], axis=1)
    ids = np.cumsum(good) - 1
    f = ids[mesh.faces[tri]]
    g = mesh.grad[tri]
    # Integral of |grad_S density|^2 divided by total retained lumped area.
    area_sum = mesh.vertex_area[good].sum()
    coeff = (g @ g.transpose(0, 2, 1)) * (mesh.area[tri, None, None] / area_sum)
    i = np.repeat(f, 3, axis=1).ravel()
    j = np.tile(f, (1, 3)).ravel()
    a = coeff.ravel() / np.sqrt(mass[i] * mass[j])
    L = sparse.coo_matrix((a, (i, j)), shape=(len(mass), len(mass))).tocsr()
    if np.linalg.norm(L @ np.sqrt(mass)) > 1.0e-7:
        raise ArithmeticError("constant density")
    return (L + L.T) * 0.5, int(tri.sum())


def leads(cache, results, stats):
    mesh, V, dip, _, paths, S, xyz, H = geometry(cache, results, False)
    p = stack(mesh)[0]
    a = arrays(cache / "anatomy" / "20484_768.npz")
    u, normal = cortex(paths["cortex_20484.surf.gii"])
    with np.load(cache / "anatomy" / "basis_20484.npz") as q:
        good = q["good"]
        dist = q["distance"]
    mass = u.vertex_area[good]
    mass = mass / mass.sum()
    src = u.pos[good]
    normals = normal[good]
    b, t, _ = basis(dist, mass)
    Q = (b @ t) / np.sqrt(mass)[:, None]
    del dist, b, t
    stats["embedding_isometry"] = relative(Q.T @ Q, np.eye(768))
    n = len(mass)
    if n != 19980:
        raise ValueError("vertices")
    L, n_tri = roughness(u, good, mass)
    k, comp = connected_components(graph(u))
    if k != 2:
        raise ValueError("hemispheres")
    side = (comp[good] == 0).astype(float)
    stats.update(retained_vertices=n, retained_triangles=n_tri, component_0=int(side.sum()))
    points = xyz.reshape(-1, 3)
    G = np.empty((n, len(points)))
    P = np.empty((500, n))
    D = np.empty_like(P)
    for start in range(0, n, 384):
        j = slice(start, min(n, start + 384))
        free = columns(p, src[j], normals[j]) * np.sqrt(mass[j])
        val = S.solve(free)
        P[:, j] = val[:500] * 0.001
        D[:, j] = (dip @ free) * 0.001
        y = H @ val
        for i in range(0, len(points), 480):
            sl = slice(i, i + 480)
            y[sl] += primary(points[sl], src[j], normals[j]) * np.sqrt(mass[j])
        G[j] = y.T
        if start % 3840 == 0:
            print("Generated leads", start, n, flush=True)
    stats.update(
        eeg_basis_error=relative(centered(P @ Q), centered(a["whole"])),
        dipoli_basis_error=relative(centered(D @ Q), centered(a["wholeD"])),
        field_basis_error=relative(G.T @ Q, a["B"].reshape(4800, -1)),
    )
    if (
        max(
            stats[k]
            for k in (
                "embedding_isometry",
                "eeg_basis_error",
                "dipoli_basis_error",
                "field_basis_error",
            )
        )
        > 1e-8
    ):
        raise ArithmeticError("embedding check")
    print("Embedding checks", stats, flush=True)
    return a, Q, G, L, side, P, D, V, xyz


def inputs(cache, results, stats):
    a, Q, G, L, side, P, D, V, xyz = leads(cache, results, stats)
    deep = arrays(cache / "anatomy" / "deep.npz")
    W0 = inverse(a["L"], np.eye(768))
    u, B = factor(W0)
    U = Q @ u
    x = spatial(a["B"], coords=xyz) @ W0
    z = spatial(deep["B"], coords=xyz) @ inverse(deep["L"], deep["b"])
    runs = read(results / "selection.json") + read(results / "extension.json")
    h = []
    eq = []
    for r in runs:
        levels, _, nuis = data(cache, r)
        E, _ = residual_time(levels, nuis)
        R = remove(x @ E, z @ E)
        T = (R @ E.transpose(0, 2, 1)) @ B.T / inner(R, R)
        h.append(T.reshape(-1, len(B)))
        eq.append((R @ E.transpose(0, 2, 1)) / inner(R, R))
    # The fixed reference residual already removes spatial planes and the
    # deep field. Pair against unprojected lead fields by self-adjointness.
    A = (G @ np.hstack(h)).reshape(len(G), len(h), len(B)).transpose(1, 0, 2).copy()
    with np.load(results / "uniform_witness.npz") as d:
        s = d["cortex_gradients"] @ B.T
        err = relative(np.array([Q.T @ a for a in A]), s)
        stats.update(gradient_embedding=err, reference_error=relative(W0, d["cortex_reference"]))
    if max(err, stats["reference_error"]) > 1e-8:
        raise ArithmeticError("gradient check")
    if np.max(abs(np.einsum("aij,ij->a", A, U) - 1.0)) > 1.0e-8:
        raise ArithmeticError("gain normalization")
    return dict(
        A=A,
        U=U,
        B=B,
        L=L,
        side=side,
        G=G,
        nodes=P,
        nodes2=D,
        interp=V,
        coords=xyz,
        eq=np.array(eq),
        runs=runs,
        deep=z,
        reference=x,
    )
