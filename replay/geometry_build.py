"""Construct spherical and folded predictors without consulting measured sleep phase."""

import numpy as np
import anatomy
import continuous
import dense
import folded
import sheets
import uniform
import base
from ambiguity import spatial, residual_time
from model import sensors
from study import data


def reference_and_edits(build, ref):
    """Rebuild only the four original arrays used downstream, with the original fit group."""
    people = base.records()
    primary = [i for i, r in enumerate(people) if r["group"] == "primary"]
    base.check(primary == list(range(12)), "Development group changed")
    v = sensors(ref)[1]
    _, b, w, spaces = sheets.setup(
        v,
        12,
        "four",
        continuous.integrated(build)["four"],
        continuous.integrated(build, rho=0.052)["four"],
    )
    output = {}

    def gradients(W, G, Z):
        X = G @ W
        values = []
        for r in people:
            levels, _, z = data(build, r)
            E, _ = residual_time(levels, z)
            values.append(uniform.gradient(G, X, Z, E))
        H = np.array(values)
        np.testing.assert_allclose(H.reshape(len(H), -1) @ W.ravel(), 1, atol=1.0e-8, rtol=0)
        return H

    W = w["shell"]
    G = spatial(b["shell"])
    Z = spatial(b["deep_smooth"]) @ w["deep_smooth"]
    N = spaces["surface"]
    _, B = uniform.factor(W)
    H = gradients(W, G, Z)
    A = (N.T @ H) @ B.T
    _, K, cert = uniform.solve(A[primary])
    D = -N @ K @ B
    checks = uniform.evidence("sheet", "surface", W, N, continuous.charge(12), D)
    output.update(sheet_reference=W, sheet_surface_primary=D)

    _, _, W, G, Z, _, _, _ = folded.geometry(build, (20484, 768, "flat"))
    output.update(cortex_reference=W, cortex_gradients=gradients(W, G, Z))
    np.savez_compressed(ref / "uniform_witness.npz", **output)
    base.save(ref / "edit_check.json", dict(cert=cert, checks=checks))
    print("Rebuilt the competing current distributions", flush=True)


def prepare(build, ref, prep, jobs):
    import predict

    print("Constructing template lead fields", flush=True)
    anatomy.make_leads(build, ref)
    print("Computing the common dense lattice", flush=True)
    dense.run(build, ref, jobs)
    reference_and_edits(build, ref)
    predict.field_geometry(prep)
    predict.verify_geometry(build, prep)
    print("Field predictions and spatial checks complete", flush=True)
