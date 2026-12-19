"""Selected definitions from the parent study, boundary.py."""

import numpy as np
from scipy import sparse
from scipy.spatial import cKDTree
from scipy.linalg import lu_factor, lu_solve
from sphere import MU, UP, units


def dot(x, y):
    return np.einsum("...i,...i->...", x, y)


def length(x):
    return np.sqrt(dot(x, x))


class Mesh:
    def __init__(self, pos, tri, cond=0.33):
        self.pos = np.array(pos, float)
        self.cond = float(cond)
        self.faces = np.array(tri, int)
        if np.min(self.faces) != 0 or np.max(self.faces) != len(self.pos) - 1:
            raise ValueError("index")
        q = self.pos[self.faces]
        self.volume = float(dot(np.cross(q[:, 0], q[:, 1]), q[:, 2]).sum() / 6)
        if self.volume < 0:
            self.faces = self.faces[:, [0, 2, 1]]
            self.volume *= -1
        q = self.pos[self.faces]
        self.q = q
        b = q[:, 1] - q[:, 0]
        c = q[:, 2] - q[:, 0]
        self.normal = units(np.cross(b, c))
        self.area = length(np.cross(b, c)) / 2
        self.vertex_area = np.bincount(
            self.faces.ravel(), np.repeat(self.area / 3, 3), minlength=len(self.pos)
        )
        self.center = np.average(self.pos, axis=0, weights=self.vertex_area)
        if np.min(self.area) <= 0 or self.cond <= 0:
            raise ValueError("mesh")
        # For oriented edge [0,1], [1,2], [2,0], m is the exterior in-plane normal.
        self.edge = np.roll(q, -1, axis=1) - q
        self.edge_length = length(self.edge)
        self.m = np.cross(self.edge / self.edge_length[..., None], self.normal[:, None, :])
        self.grad = np.cross(self.normal[:, None, :], np.roll(self.edge, -1, axis=1)) / (
            2 * self.area[:, None, None]
        )
        self.affine = np.eye(3)[0] - np.einsum("fi,fki->fk", q[:, 0], self.grad)
        self.centroid = q.mean(axis=1)
        a = np.stack([self.faces, np.roll(self.faces, -1, axis=1)], axis=2).reshape(-1, 2)
        self.edges = np.unique(np.sort(a, axis=1), axis=0)
        if len(self.edges) * 2 != 3 * len(self.faces) or len(np.unique(a, axis=0)) != len(a):
            raise ValueError("not a closed, oriented manifold")

    def triangle_to_vertex(self):
        i = np.arange(len(self.faces) * 3)
        return sparse.csr_matrix(
            (np.ones(len(i)), (i, self.faces.ravel())), shape=(len(i), len(self.pos))
        )

    def geom(self, obs, own=None, need_lines=True):
        """Exact signed solid angle plus optional line integrals.

        obs must be off the surface or indexed self-collocation vertices.
        Deliberately remove faces incident to an own vertex in the latter case.
        """
        x = np.asarray(obs, float)
        diff = self.q[None, :, :, :] - x[:, None, None, :]
        d = length(diff)
        h = (self.q[:, 0] * self.normal).sum(1)[None, :] - x @ self.normal.T
        det = h * (2 * self.area[None, :])
        den = d.prod(axis=2)
        for i in range(3):
            den += d[:, :, i] * dot(diff[:, :, (i + 1) % 3], diff[:, :, (i + 2) % 3])
        omega = 2 * np.arctan2(det, den)
        touching = None
        if own is not None:
            touching = (self.faces[None, :, :] == np.asarray(own)[:, None, None]).any(axis=2)
            omega[touching] = 0
        if not need_lines:
            return omega
        dn = np.roll(d, -1, axis=2) + d
        arg = self.edge_length[None, :, :] / np.maximum(1.0e-25, dn)
        line = 2 * np.arctanh(np.minimum(arg, 1.0 - 1.0e-15))
        if touching is not None:
            line[touching] = 0
        return omega, h, line

    def double_layer(self, obs, own=None):
        """Integral of linear basis times n dot (u-x) / |u-x|^3."""
        omega, h, line = self.geom(obs, own)
        lambdas = self.affine[None, :, :] + np.einsum("ij,fkj->ifk", obs, self.grad, optimize=True)
        action = np.einsum("ijk,jkl->ijl", line, self.m)
        q = lambdas * omega[:, :, None] - h[:, :, None] * np.einsum("ijl,jkl->ijk", action, self.grad)
        return q

    def coulomb(self, obs):
        """Integral over each triangle of 1/|u-x|."""
        omega, h, line = self.geom(obs)
        dist = dot(self.q, self.m)[None, :, :] - np.einsum("ij,fkj->ifk", obs, self.m, optimize=True)
        out = (line * dist).sum(axis=2) - h * omega
        if np.min(out) < -1.0e-12:
            raise ArithmeticError("negative triangle integral")
        return out

    def inside(self, x, chunk=48):
        value = []
        for i in range(0, len(x), chunk):
            w = self.geom(x[i : i + chunk], need_lines=False).sum(axis=1) / (4 * np.pi)
            value.extend(w)
        return np.array(value) > 0.5

    def project(self, x, n_near=48):
        """Closest point and barycentric map. Use all faces for electrodes."""
        x = np.asarray(x, float)
        n = min(n_near, len(self.faces))
        ix = cKDTree(self.centroid).query(x, k=n)[1]
        if ix.ndim == 1:
            ix = ix[:, None]
        q = self.q[ix]
        point = x[:, None, :]
        dist = dot(point - q[:, :, 0], self.normal[ix])
        coeff = self.affine[ix] + np.einsum("il,ijkl->ijk", x, self.grad[ix])
        ok = np.min(coeff, axis=2) >= 0
        dist2 = np.where(ok, dist * dist, np.inf)
        for j in range(3):
            side = self.edge[ix, j]
            d = point - q[:, :, j]
            frac = np.clip(dot(d, side) / dot(side, side), 0, 1)
            e = d - frac[:, :, None] * side
            sel = dot(e, e) < dist2
            dist2[sel] = dot(e, e)[sel]
            coef = frac[:, :, None] * np.eye(3)[(j + 1) % 3] + (1 - frac[:, :, None]) * np.eye(3)[j]
            coeff[sel] = coef[sel]
        use = (np.arange(len(x)), np.argmin(dist2, axis=1))
        vertex = self.faces[ix[use]]
        weights = coeff[use]
        V = sparse.csr_matrix(
            (weights.ravel(), (np.repeat(np.arange(len(x)), 3), vertex.ravel())),
            shape=(len(x), len(self.pos)),
        )
        return V, np.sqrt(dist2[use])

    def distance(self, x, chunk=256, n_near=36):
        return np.concatenate(
            [self.project(x[i : i + chunk], n_near)[1] for i in range(0, len(x), chunk)]
        )


def stack(surfaces):
    # surfaces are ordered scalp to brain
    c = np.array([s.cond for s in surfaces])
    out = np.r_[0.0, c[:-1]]
    jump = c - out
    sizes = [len(s.pos) for s in surfaces]
    offsets = np.r_[0, np.cumsum(sizes)]
    return np.vstack([s.pos for s in surfaces]), jump, (c + out) / 2, offsets


def assemble(surfaces, chunk=40):
    pos, jump, avg, offsets = stack(surfaces)
    n = len(pos)
    A = np.zeros((n, n))
    for i, mesh in enumerate(surfaces):
        T = mesh.triangle_to_vertex()
        for j, target in enumerate(surfaces):
            for a in range(0, len(target.pos), chunk):
                obs = target.pos[a : a + chunk]
                self_ids = np.arange(a, a + len(obs)) if i == j else None
                vals = mesh.double_layer(obs, self_ids).reshape(len(obs), -1) @ T
                if i == j:
                    vals[np.arange(len(obs)), self_ids] += 2 * np.pi - vals.sum(1)
                elif np.max(abs(vals.sum(1) - (4 * np.pi if j > i else 0.0))) > 1e-6:
                    raise ArithmeticError("intersecting shells or ill-conditioned solid angles")
                A[offsets[j] + a : offsets[j] + a + len(obs), offsets[i] : offsets[i + 1]] = (
                    -jump[i] * vals / (4 * np.pi)
                )
    diag = np.repeat(avg, np.diff(offsets))
    A.flat[:: n + 1] += diag
    if np.max(abs(A.sum(axis=1))) > 1e-8:
        raise ArithmeticError("constant potential")
    # common reference is the outer vertex mean
    A[:, : offsets[1]] += surfaces[0].cond / offsets[1]
    return A


def infinite(pos, src):
    u = np.asarray(pos)[:, None, :] - np.asarray(src)[None, :, :]
    return u / (4 * np.pi * length(u)[:, :, None] ** 3)


class Solver:
    """Isolated inner conductor correction for low skull conductivity."""

    def __init__(self, surfaces, system=None):
        if system is None:
            system = assemble(surfaces)
        self.lu = lu_factor(system)
        self.s = surfaces
        self.n = len(surfaces[-1].pos)
        self.inner = surfaces[-1].cond
        self.outer = surfaces[-2].cond if len(surfaces) > 1 else 0.0
        self.ratio = self.outer / self.inner
        self.brain = None
        if 0 < self.ratio < 0.25:
            isolated = (system[-self.n :, -self.n :] - np.eye(self.n) * self.outer) / (1 - self.ratio)
            isolated += self.inner / self.n
            self.brain = lu_factor(isolated)

    def solve(self, free, isolate=True):
        if self.brain is None or not isolate:
            return lu_solve(self.lu, free)
        v0 = lu_solve(self.brain, free[-self.n :])
        rhs = free.copy()
        rhs[-self.n :] -= self.inner * v0
        result = lu_solve(self.lu, rhs) * self.ratio
        result[-self.n :] += v0
        return result


def transfer(surfaces, obs, axis=UP, chunk=48):
    """Map boundary potentials to interior B_axis. Exact for linear triangles."""
    pos, jump, avg, offsets = stack(surfaces)
    out = np.empty((len(obs), len(pos)))
    for j, m in enumerate(surfaces):
        coeff = np.cross(m.normal[:, None, :], m.grad) @ units(axis)
        rows = np.repeat(np.arange(len(m.faces)), 3)
        G = sparse.csr_matrix(
            (coeff.ravel(), (rows, m.faces.ravel())), shape=(len(m.faces), len(m.pos))
        )
        for i in range(0, len(obs), chunk):
            a = m.coulomb(obs[i : i + chunk])
            out[i : i + len(a), offsets[j] : offsets[j + 1]] = MU * jump[j] * (a @ G)
    return out
