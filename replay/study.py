"""Selected definitions from the parent study, study.py."""

from __future__ import annotations
import numpy as np


def data(cache, r):
    base = cache / "processed"
    with np.load(base / (r["run_id"] + ".npz"), allow_pickle=False) as a:
        lev = a["levels"]
    with np.load(base / (r["run_id"] + ".nuisance.npz"), allow_pickle=False) as z:
        pose, zfull = z["pose"], z["z"]
    return lev, pose, zfull


def identity(r):
    return dict(run_id=r["run_id"], group=r["group"], person=r["person"])
