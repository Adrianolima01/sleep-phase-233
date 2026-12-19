"""Selected definitions from the parent study, folded.py."""

import numpy as np
from scipy.linalg import null_space
from model import inverse
from ambiguity import norm, spatial


def arrays(p):
    with np.load(p, allow_pickle=False) as z:
        return {k: z[k] for k in z.files}


def centered(A):
    return A - A.mean(0)


def geometry(cache, case):
    folder = cache / "anatomy"
    v, n, prior = case
    a = arrays(folder / f"{v}_{n}.npz")
    d = arrays(folder / "deep.npz")
    lkey = "LD" if prior == "dipoli" else "L"
    L = a[lkey]
    b = a["prior"] if prior == "smooth" else np.eye(n)
    ref = inverse(L, b)
    coords = d["coords"]
    G = spatial(a["B"], coords=coords)
    Z = spatial(d["B"], coords=coords) @ inverse(d[lkey], d["b"])
    # Center each model separately before stacking. This imposes invariance
    # of all differences and allows each solver its own arbitrary reference.
    limits = {"electrodes": centered(L), "both": np.vstack([centered(a["L"]), centered(a["LD"])])}
    if n > 500 and prior == "flat":
        limits["scalp_nodes"] = centered(a["whole"])
        limits["nodes_plus_dipoli"] = np.vstack([centered(a["whole"]), centered(a["LD"])])
    spaces = {k: null_space(A, rcond=1.0e-10) for k, A in limits.items()}
    for k, N in spaces.items():
        if not N.shape[1] or norm(limits[k] @ N) > norm(limits[k]) * 1e-7:
            raise ArithmeticError(("kernel", k))
    return a, d, ref, G, Z, spaces, b, L
