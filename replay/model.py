"""Selected definitions from the parent study, model.py."""

from __future__ import annotations
import numpy as np
from sphere import directions, STEP
from sources import read
from select_eeg import DROP

NV = 96

LAMBDA = 0.1


def sensors(results):
    layouts = read(results / "montages.json")
    common = [
        {n: c for n, c in zip(item["names"], item["coords"]) if n not in DROP}
        for item in layouts.values()
    ]
    if any(common[0] != d for d in common) or len(common[0]) != 56:
        raise ValueError("montage mismatch")
    return list(common[0]), directions(list(common[0].values()))


def grid():
    """96 voxels on each of 50 native P,L,S slices, in a nominal 78 mm ball.
    This is an array-centered benchmark, not anatomical localization.
    """
    ids = []
    xyz = []
    # Angular staggering avoids privileging the lattice axes.
    j = np.arange(NV)
    for z in range(50):
        height = (z - 24.5) * STEP[2]
        radius = np.sqrt(0.078**2 - height**2)
        r = radius * np.sqrt((j + 0.5) / NV)
        phi = j * np.pi * (3 - np.sqrt(5)) + 0.193 * z
        x = r * np.cos(phi)
        y = r * np.sin(phi)
        i = np.rint(47.5 - y / STEP[1]).astype(int)
        k = np.rint(35.5 - x / STEP[0]).astype(int)
        a = np.column_stack([i, k, np.full(NV, z)])
        if len(np.unique(a, axis=0)) != NV:
            raise ValueError("overlapping lattice samples")
        ids.append(a)
        xyz.append(np.column_stack([(35.5 - k) * STEP[0], (47.5 - i) * STEP[1], np.full(NV, height)]))
    return np.array(ids), np.array(xyz)


def inverse(L, b, alpha=LAMBDA):
    """Matrix W from available channels to moments. Re-reference using these only."""
    lead = L - L.mean(axis=0)
    A = lead @ b
    gram = A @ A.T
    lam = alpha * np.trace(gram) / len(gram)
    if lam <= 0:
        raise ValueError("regularization")
    W = np.linalg.solve(gram + lam * np.eye(len(L)), A @ b.T).T
    return W - W.mean(axis=1, keepdims=True)


def heads(geom, alpha=LAMBDA):
    return {name: inverse(L, b, alpha) for name, (_, L, b) in geom.items()}
