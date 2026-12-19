"""Selected definitions from the parent study, layers.py."""

import numpy as np

RADII = np.array([0.0815, 0.0825, 0.087, 0.090])

CONDUCT = np.array([0.33, 1.65, 0.33 / 40, 0.33])


def coefficients(radii=RADII, conduct=CONDUCT, m=180):
    """Return transfer factors for the potential at each spherical interface."""
    r = np.asarray(radii)
    c = np.asarray(conduct)
    if len(r) != len(c) or np.min(c) <= 0 or r[0] <= 0 or not np.all(np.diff(r) > 0):
        raise ValueError("layers")
    l = np.arange(1, m + 1)
    a = np.ones(m)
    b = (l + 1) / l
    T = [a + b]
    for j in range(len(r) - 2, -1, -1):
        b = b * (r[j] / r[j + 1]) ** (2 * l + 1)
        voltage = a + b
        flux = (l * b - (l + 1) * a) * (c[j + 1] / c[j])
        a = (l * voltage - flux) / (2 * l + 1)
        b = voltage - a
        T.append(voltage)
    return np.array(T[::-1]) / a


def weights(r, c, T):
    # All interface series are recast at the innermost radius r[0].
    l = np.arange(1, T.shape[1] + 1)
    jumps = c - np.r_[c[1:], 0.0]
    power = (r[0] / r[:, None]) ** (2 * l + 1)
    return (jumps / c[0]) @ (T * power) / (2 * l + 1)
