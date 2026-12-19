"""Selected definitions from the parent study, anatomy.py."""

from itertools import product
import numpy as np
import nibabel as nib
from scipy.io import loadmat
from scipy.sparse import csr_matrix, diags
from scipy.sparse.csgraph import dijkstra, connected_components
from scipy.linalg import solve_triangular
from numpy.polynomial.legendre import leggauss
from boundary import Mesh, assemble, Solver, transfer, dot, infinite, stack, length
from sphere import MU, UP, STEP, units, rel, fibonacci
from model import sensors
from template_data import files
from sources import save

CENTER = np.array([0.0, -0.018, 0.014])

PATCH = 0.004

MODES = 768


def template(cache, results):
    paths = files(cache, False)
    h = loadmat(paths["standard_bem.mat"], simplify_cells=True)["vol"]
    if h["unit"] != "mm" or h["type"] != "dipoli" or h["mat"].shape != (3000, 3000):
        raise ValueError("template")
    meshes = [
        Mesh(a["pos"].astype(float) * 0.001, a["tri"].astype(int) - 1, c)
        for a, c in zip(h["bnd"], h["cond"])
    ]
    f = paths["standard_1005.elc"].read_text().splitlines()
    labels = f[f.index("Labels") + 1 :]
    u = np.array([list(map(float, x.split())) for x in f[5 : f.index("Labels")]]) * 0.001
    names = sensors(results)[0]
    idx = [labels.index(k) for k in names]
    if len(set(idx)) != 56 or len(labels) != len(u):
        raise ValueError("sensors")
    V, dist = meshes[0].project(u[idx], len(meshes[0].faces))
    if dist.max() > 0.005:
        raise ValueError("electrode projection")
    return meshes, V, h["mat"][:500].toarray(), dist, paths


def cortex(p):
    image = nib.load(p)
    if not np.allclose(image.darrays[0].coordsys.xform, np.eye(4)):
        raise ValueError("unexpected coordinates")
    vertices = image.get_arrays_from_intent("NIFTI_INTENT_POINTSET")[0].data.astype(float)
    faces = image.get_arrays_from_intent("NIFTI_INTENT_TRIANGLE")[0].data.astype(int)
    mesh = Mesh(vertices * 0.001, faces)
    vertex_normals = np.zeros_like(mesh.pos)
    for i in range(3):
        np.add.at(vertex_normals, mesh.faces[:, i], mesh.normal * mesh.area[:, None])
    return mesh, units(vertex_normals)


def graph(mesh):
    i, j = mesh.edges.T
    length0 = length(mesh.pos[i] - mesh.pos[j])
    n = len(mesh.pos)
    return csr_matrix((np.r_[length0, length0], (np.r_[i, j], np.r_[j, i])), shape=(n, n))


def dictionary(mesh, ok, n=MODES, width=0.010):
    """Greedy geodesic centers and a local partition of unity on the cortex."""
    A = graph(mesh)
    ncomp, _ = connected_components(A)
    if ncomp != 2:
        raise ValueError("hemispheres")
    gap = np.full(len(mesh.pos), np.inf)
    ix = np.flatnonzero(ok)
    centers = []
    dist = np.zeros((len(ix), n))
    for j in range(n):
        center = ix[np.argmax(gap[ix])]
        d = dijkstra(A, indices=center, directed=True)
        gap = np.minimum(gap, d)
        centers.append(center)
        dist[:, j] = d[ix]
    if not np.isfinite(gap[ix]).all() or len(set(centers)) != n:
        raise ValueError("coverage")
    return dist, np.array(centers)


def basis(dist, mass, width=0.010, k=12):
    """Partition kernels, then orthonormalize the *density*, not its integral."""
    if np.min(mass) <= 0 or not np.isclose(mass.sum(), 1):
        raise ValueError("area")
    n = len(mass)
    chosen = np.argpartition(dist, k - 1, axis=1)[:, :k]
    d = np.take_along_axis(dist, chosen, axis=1)
    values = np.exp(-0.5 * (d / width) ** 2)
    values /= values.sum(axis=1, keepdims=True)
    S = csr_matrix((values.ravel(), (np.repeat(np.arange(n), k), chosen.ravel())), shape=dist.shape)
    gram = (S.T @ diags(mass) @ S).toarray()
    R = np.linalg.cholesky(gram).T
    T = solve_triangular(R, np.eye(len(R)), lower=False)
    if np.max(abs(T.T @ gram @ T - np.eye(len(R)))) > 1.0e-8:
        raise ArithmeticError("singular dictionary")
    return (diags(mass) @ S).tocsr(), T, R


def lattice(brain):
    """A reproducible array-centered PLS test grid translated to the template."""
    rows = []
    rng = np.random.default_rng(73323)
    # Select at least 96 center candidates per slice with margin from the interface.
    # Rejection sampling over integer voxel indices makes no assumption about tissue type.
    ij = np.indices((96, 72)).reshape(2, -1).T
    for z in range(50):
        points = np.c_[35.5 - ij[:, 1], 47.5 - ij[:, 0], np.full(len(ij), z - 24.5)] * STEP + CENTER
        points = points[np.all((points > brain.pos.min(0)) & (points < brain.pos.max(0)), axis=1)]
        points = points[rng.permutation(len(points))]
        sel = []
        total = 0
        for lo in range(0, len(points), 256):
            p = points[lo : lo + 256]
            keep = brain.inside(p) & (brain.distance(p) > 0.003)
            sel.append(p[keep])
            total += keep.sum()
            if total >= 96:
                break
        arr = np.vstack(sel)
        if len(arr) < 96:
            raise ValueError(("inadequate slice", z, len(arr)))
        rows.append(arr[:96])
    return np.stack(rows)


def offsets(order):
    x, w = leggauss(order)
    for comb in product(range(order), repeat=3):
        i = list(comb)
        yield x[i] * STEP / 2, np.prod(w[i]) / 8


def average_return(meshes, obs, order=2):
    """Integrate the analytic surface kernel over the voxel by Gauss cubature."""
    out = 0.0
    for i, (off, wt) in enumerate(offsets(order)):
        print("Template boundary transfer", i + 1, "of", order**3, flush=True)
        out = out + wt * transfer(meshes, obs + off)
    return out


def primary(obs, src, normal, ball=PATCH, order=2, axis=UP):
    """Finite uniform source balls. Average the near field explicitly."""
    # Fixed orientation means only two scalar matrix products are needed.
    k = units(axis)
    q = np.cross(k, normal)
    out = np.zeros((len(obs), len(src)))
    # For distant sources the 2x2x2 quadrature is inexpensive in vectorized form.
    for off, w in offsets(order):
        p = obs + off
        r2 = np.sum(p * p, axis=1)[:, None] + np.sum(src * src, axis=1)[None, :] - 2 * (p @ src.T)
        lead = p @ q.T - dot(src, q)[None, :]
        out += w * MU * lead / np.maximum(r2, ball * ball) ** 1.5
    return out


def columns(pos, src, normal):
    # Infinite medium voltage at all interfaces, per A m.
    free = np.empty((len(pos), len(src)))
    for i in range(0, len(pos), 48):
        d = pos[i : i + 48, None, :] - src[None, :, :]
        free[i : i + len(d)] = dot(d, normal[None, :, :]) / (4 * np.pi * length(d) ** 3)
    return free


def reduced_maps(positions, src, normal, bases, obs, ball=PATCH, order=2):
    # Raw cortical moment -> area-weighted smooth patch columns.
    q = columns(positions, src, normal)
    freemaps = [(q @ s) @ T for s, T, _ in bases]
    del q
    direct = [np.zeros((len(obs), S.shape[1])) for S, _, _ in bases]
    for start in range(0, len(obs), 40):
        raw = primary(obs[start : start + 40], src, normal, ball, order)
        for p, (S, T, _) in zip(direct, bases):
            p[start : start + len(raw)] = raw @ S
    return freemaps, [a @ T for a, (_, T, _) in zip(direct, bases)]


def geometry(cache, results, redo=False):
    folder = cache / "anatomy"
    folder.mkdir(exist_ok=True, parents=True)
    m, V, dip, dist, paths = template(cache, results)
    path = folder / "geometry.npz"
    if not path.exists() or redo:
        system = assemble(m)
        print("Boundary matrix ready", flush=True)
        coords = lattice(m[-1])
        print("Lattice ready", coords.shape, flush=True)
        H = average_return(m, coords.reshape(-1, 3))
        tmp = path.with_suffix(".tmp.npz")
        np.savez(tmp, system=system, coords=coords, H=H)
        tmp.replace(path)
    with np.load(path) as f:
        S = Solver(m, f["system"])
        coords = f["coords"]
        H = f["H"]
    return m, V, dip, dist, paths, S, coords, H


def make_leads(cache, results, redo=False):
    folder = cache / "anatomy"
    m, V, dip, dist, paths, S, coords, H = geometry(cache, results, redo)
    positions = stack(m)[0]
    obs = coords.reshape(-1, 3)
    checks = dict(
        electrode_max_projection_mm=float(1000 * dist.max()),
        electrode_median_projection_mm=float(1000 * np.median(dist)),
        volume_ml=[float(u.volume * 1e6) for u in m],
        lattice_mm_min=(obs.min(0) * 1000).tolist(),
        lattice_mm_max=(obs.max(0) * 1000).tolist(),
        lattice_inside=int(sum(m[-1].inside(obs))),
        lattice_gap_mm=float(m[-1].distance(obs).min() * 1000),
        cortex={},
    )
    lead_checks = []
    # A separate inward, smoothly correlated three-axis field with 128 source centers.
    u = fibonacci(128)
    deep = CENTER + u * np.array([0.043, 0.053, 0.045])
    ok = m[-1].inside(deep) & (m[-1].distance(deep) > 0.006)
    deep = deep[ok]
    u = u[ok]
    raw = infinite(positions, deep).reshape(len(positions), -1)
    voltage = S.solve(raw)
    k = np.exp((u @ u.T - 1) / (0.3**2))
    k /= k.sum(axis=1, keepdims=True)
    pri = primary(obs, np.repeat(deep, 3, axis=0), np.tile(np.eye(3), (len(deep), 1)), 0.006)
    deepB = (pri + H @ voltage).reshape(50, 96, -1)
    np.savez(
        folder / "deep.npz",
        L=V @ voltage[:500] * 0.001,
        LD=(V @ dip) @ raw * 0.001,
        B=deepB,
        b=np.kron(k, np.eye(3)),
        coords=coords,
    )
    checks["deep_count"] = len(deep)
    for size, counts in [(20484, (192, 384, 768))]:
        mesh, normals = cortex(paths[f"cortex_{size}.surf.gii"])
        qfile = folder / ("basis_" + str(size) + ".npz")
        if redo or not qfile.exists():
            d = m[-1].distance(mesh.pos)
            inside = m[-1].inside(mesh.pos)
            good = inside & (d > PATCH + 0.00025)
            distance, seeds = dictionary(mesh, good, max(counts))
            np.savez(qfile, gap=d, inside=inside, good=good, distance=distance, centers=seeds)
        with np.load(qfile) as pieces:
            d, inside, good, distance, seeds = [
                pieces[k] for k in ("gap", "inside", "good", "distance", "centers")
            ]
        mass = mesh.vertex_area[good]
        mass /= mass.sum()
        checks["cortex"][str(size)] = dict(
            in_bounds=int(inside.sum()),
            kept=int(good.sum()),
            min_gap_mm=float(1000 * d[good].min()),
            retained_area=float(mesh.vertex_area[good].sum() / mesh.area.sum()),
        )
        print("Cortex", size, checks["cortex"][str(size)], flush=True)
        src = mesh.pos[good]
        normal = normals[good]
        bases = [basis(distance[:, :n], mass) for n in counts]
        # Reuse the vertex-wise free potential and primary field across patch counts.
        freemaps, primarymaps = reduced_maps(positions, src, normal, bases, obs)
        for n, free, pri, (_, _, b) in zip(counts, freemaps, primarymaps, bases):
            val = S.solve(free)
            direct = V @ S.solve(free, False)[:500]
            ref = dip @ free
            eeg = V @ val[:500]
            other = V @ ref
            a, b0, c = [x - x.mean(0) for x in (eeg, other, direct)]
            secondary = H @ val
            B = pri + secondary
            chk = dict(
                vertices=size,
                modes=n,
                covered_mm=float(1000 * distance[:, :n].min(axis=1).max()),
                cond_prior=float(np.linalg.cond(b)),
                scalp_rel=rel(a, b0),
                scalp_direct_rel=rel(c, b0),
                scalp_cosine=float(dot(a.ravel(), b0.ravel()) / np.linalg.norm(a) / np.linalg.norm(b0)),
                scalp_amplitude=float(dot(a.ravel(), b0.ravel()) / np.sum(b0 * b0)),
                return_rms_ratio=float(np.linalg.norm(secondary) / np.linalg.norm(B)),
            )
            print(chk, flush=True)
            lead_checks.append(chk)
            np.savez(
                folder / f"{size}_{n}.npz",
                L=eeg * 0.001,
                LD=other * 0.001,
                whole=val[:500] * 0.001,
                wholeD=ref * 0.001,
                B=B.reshape(50, 96, n),
                prior=b,
                primary=pri.reshape(50, 96, n),
            )
        # Voxel/patch convergence at fixed positions, covering all depths.
        jj = np.arange(3, len(obs), 113)
        n = counts[-1]
        hi = primary(obs[jj], src, normal, order=4) @ bases[-1][0] @ bases[-1][1]
        checks["cortex"][str(size)]["voxel2_vs_4_primary"] = rel(primarymaps[-1][jj], hi)
    checks["leads"] = lead_checks
    save(results / "anatomy_checks.json", checks)
    return checks
