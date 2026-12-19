"""Selected definitions from the parent study, sphere.py."""

from __future__ import annotations
import numpy as np
from numpy.polynomial.legendre import leggauss

R = 0.090

SIGMA = 0.33

MU = 1e-7  # mu_0 / (4 pi), T m / A, conventional approximation

GAMMA_NT = 0.26752218744  # radian / s / nT

TE = 0.036

STEP = np.array([0.0025, 0.0025, 0.0024])

UP = np.array([0.0, 0.0, 1.0])


def units(a):
    a = np.asarray(a, float)
    n = np.linalg.norm(a, axis=-1, keepdims=True)
    if np.any(n < 1e-12) or not np.isfinite(n).all():
        raise ValueError("direction")
    return a / n


def directions(coords):
    """BrainVision signed polar angle, azimuth. Axes right, anterior, superior."""
    a = np.array([[float(v) for v in c.split(",")] for c in coords])
    if a.shape[1] != 3 or not np.all(a[:, 0] > 0):
        raise ValueError("missing coordinates")
    t, p = np.deg2rad(a[:, 1:]).T
    return np.column_stack([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])


def fibonacci(n):
    i = np.arange(n) + 0.5
    z = 1 - 2 * i / n
    phi = i * np.pi * (3 - np.sqrt(5))
    r = np.sqrt(1 - z * z)
    return np.column_stack([r * np.cos(phi), r * np.sin(phi), z])


def surface_rule(n):
    z, w = leggauss(n)
    phi = np.arange(2 * n) * np.pi / n
    z = np.repeat(z, 2 * n)
    p = np.tile(phi, n)
    tau = np.sqrt(1 - z * z)
    return np.column_stack([tau * np.cos(p), tau * np.sin(p), z]), np.repeat(w, 2 * n) * np.pi / n


def rel(a, b):
    return float(np.linalg.norm(a - b) / np.linalg.norm(b))
