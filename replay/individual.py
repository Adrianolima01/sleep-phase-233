"""Selected definitions from the parent study, individual.py."""

import numpy as np
from scipy.linalg import eigvalsh
from resolution_core import relative
from resolution import sym, root_pair, require

LENGTHS = (0, 5, 10, 20)


def bracket(A, H, J, d):
    # A and H are the area and gradient Gram matrices of the constrained
    # Riesz representers, J is the gradient Gram of the unedited inverse.
    t = (d * 0.001) ** 2
    I = np.eye(len(J))
    q, u = np.linalg.eigh(sym(J))
    require(q[0] > 0, "reference gradient")
    R = (u * np.sqrt(1 + t * q)) @ u.T
    value, inv = root_pair(R @ (A + t * H) @ R)
    K = sym(R @ inv @ R)
    budget = relative(K @ (A + t * H) @ K, I + t * J)
    a = np.sqrt(eigvalsh(sym(K @ A @ K)).max())
    h = np.sqrt(eigvalsh(sym(K @ H @ K), sym(J)).max())
    scale = max(1.0, float(a), float(h))
    require(budget < 1.0e-7, "metric isometry")
    require(abs(np.trace((A + t * H) @ K) - value) < 1.0e-7, "response check")
    return dict(
        gain_lower=1 - value,
        area=float(a),
        gradient=float(h),
        gain_feasible=1 - value / scale,
        metric_error=budget,
    ), K
