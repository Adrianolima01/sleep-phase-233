"""Optional template sensitivity replay using processed EEG. No sleep image input.
Usage: python -B source_check.py PATH_TO_PHASE233 CACHE NEW_DIRECTORY
"""

from pathlib import Path
import sys, os

for key in ["OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"]:
    os.environ[key] = "1"


def compute(ref, cache, dst, check_primary=False):
    """Recompute 416 bounds. The optional historical comparison requires the parent study."""
    if not __debug__:
        raise RuntimeError("Enable Python assertions")
    if dst.exists():
        raise FileExistsError(dst)
    import numpy as np
    from scipy.linalg import helmert, eigvalsh
    from resolution_core import inputs
    from resolution import project, sym
    from bounds import Family, solve
    from folded import geometry
    from study import data
    from ambiguity import residual_time, covariance, remove, inner
    from summaries import Tables
    from sources import csv_out, save

    stats = {}
    t = Tables(ref)
    s = inputs(cache, ref, stats)
    _, _, W, G, Z, N, _, _ = geometry(cache, (20484, 768, "flat"))
    U = s["U"]
    B = s["B"]
    L = s["L"]
    C = (helmert(56) @ (s["interp"] @ s["nodes"])).T
    J = sym(U.T @ (L @ U))
    I = np.eye(55)
    assert len(s["runs"]) == 26 and len(set(r["person"] for r in s["runs"])) == 14
    assert np.linalg.eigvalsh(J).min() > 0
    idmap = {}
    desc = []
    blocks = []
    for i, r in enumerate(s["runs"]):
        code = "W%02d" % (i + 1)
        pid = idmap.setdefault(r["person"], "P%02d" % (len(idmap) + 1))
        print("Design", code, r["group"], flush=True)
        levels, _, z = data(cache, r)
        assert levels.shape == (50, 56, 200)
        E, _ = residual_time(levels, z)
        D = Z @ E
        R = remove((G @ W) @ E, D)
        edit, cert = solve(Family(G, E, R, W, covariance(levels), N["both"], D), budgets=(1.0,))[1.0]
        assert cert["gap"] < 3.0e-6
        Q = R + remove((G @ edit) @ E, D)
        for label, w in [("ordinary", R), ("bounded", Q)]:
            scale = inner(w, R)
            assert scale > 0
            h = (w / scale @ E.transpose(0, 2, 1)) @ B.T
            x = s["G"] @ h.reshape(4800, 55)
            assert abs(np.vdot(x, U) - 1) < 1.0e-8
            if label == "ordinary":
                np.testing.assert_allclose(x, s["A"][i], rtol=1.0e-6, atol=2.0e-12)
            blocks.append(x)
            desc.append(
                dict(
                    window=code,
                    participant=pid,
                    group=r["group"],
                    filter=label,
                    white_noise_cost=np.sqrt(inner(w, w) * inner(R, R)) / scale,
                )
            )
    del s["G"], s["A"]
    X = np.hstack(blocks)
    del blocks
    print("Prepared", len(desc), "filters", flush=True)

    def factors(a, h, mm, ratio):
        # Projected design Y satisfies X'Y = A+tH. For any feasible F,
        # F'(I+tL)F <= I+t ratio^2 J. The nuclear norm is the support
        # of this larger single ellipsoid. Its maximizer is Y @ K.
        a = sym(a)
        h = sym(h)
        tau = (mm * 0.001) ** 2
        mat = sym(a + tau * h)
        target = I + tau * ratio**2 * J
        r = np.linalg.cholesky(target)
        chol = np.linalg.cholesky(mat)
        u, sv, vh = np.linalg.svd(chol.T @ r, full_matrices=False)
        K = np.linalg.solve(chol.T, u @ vh) @ r.T
        drop = sv.sum()
        np.testing.assert_allclose(K.T @ mat @ K, target, rtol=1.0e-7, atol=1.0e-7)
        np.testing.assert_allclose(np.trace(mat @ K), drop, rtol=1.0e-8)
        area = np.sqrt(eigvalsh(sym(K.T @ a @ K))[-1])
        rough = np.sqrt(eigvalsh(sym(K.T @ h @ K), J)[-1])
        shrink = max(1.0, area, rough / ratio) * (1 + 2.0e-9)
        return dict(
            lower_bound=1.0 - drop,
            feasible_gain=1.0 - drop / shrink,
            area=area / shrink,
            gradient=rough / shrink,
        ), K / shrink

    pairs = []
    grams = {"reference": J}
    tri = np.tril_indices(55)
    for mm in (0, 5, 10, 20):
        print("Resolving length", mm, flush=True)
        Y, log = project(X, C, L, mm)
        stats["length_" + str(mm)] = log
        assert log["riesz_error"] < 1.0e-8 and log["constraint_error"] < 1.0e-8
        arr = []
        for i, meta in enumerate(desc):
            q = slice(i * 55, (i + 1) * 55)
            y = Y[:, q]
            x = X[:, q]
            a = sym(y.T @ y)
            h = sym(y.T @ (L @ y))
            a0 = x.T @ y
            assert np.linalg.norm(a + (mm * 0.001) ** 2 * h - a0) < 1.0e-8 * np.linalg.norm(a0)
            arr.append(np.stack([a[tri], h[tri]]))
            for ratio in (1, 2):
                item, k = factors(a, h, mm, ratio)
                assert abs(1 - np.vdot(x, y @ k) - item["feasible_gain"]) < 1.0e-7
                assert np.linalg.norm(C.T @ (y @ k)) < 1.0e-8 * np.linalg.norm(C.T @ U)
                if check_primary and meta["group"] == "primary" and ratio == 1:
                    source = t.one(
                        "participant_metrics",
                        restriction="single",
                        score="both" if meta["filter"] == "bounded" else "ordinary",
                        run_id=s["runs"][i // 2]["run_id"],
                        penalty_mm=mm,
                    )
                    np.testing.assert_allclose(
                        [item["lower_bound"], item["feasible_gain"]],
                        [float(source[k0]) for k0 in ("gain_lower", "gain_feasible")],
                        atol=1.0e-7,
                        rtol=1.0e-7,
                    )
                pairs.append(dict(**meta, limit=ratio, length_mm=mm, **item))
        grams["d" + str(mm)] = np.stack(arr)
        del Y
    out = []
    for meta in desc:
        for ratio in (1, 2):
            group = [
                r
                for r in pairs
                if r["window"] == meta["window"]
                and r["filter"] == meta["filter"]
                and r["limit"] == ratio
            ]
            assert len(group) == 4
            lo = max(r["lower_bound"] for r in group)
            hi = min(r["feasible_gain"] for r in group)
            assert lo < hi + 1.0e-7
            out.append(
                dict(
                    **meta,
                    limit=ratio,
                    lower=lo,
                    upper=hi,
                    status="protected"
                    if lo > 1.0e-6
                    else "reversible"
                    if hi < -1.0e-6
                    else "unresolved",
                )
            )
    for name in ("ordinary", "bounded"):
        for k in (1, 2):
            q = [r for r in out if r["filter"] == name and r["limit"] == k]
            print(
                name,
                k,
                "lower minimum",
                min(r["lower"] for r in q),
                "upper maximum",
                max(r["upper"] for r in q),
                {
                    s0: sum(r["status"] == s0 for r in q)
                    for s0 in ("protected", "reversible", "unresolved")
                },
                flush=True,
            )
    dst.mkdir(parents=True)
    csv_out(dst / "source_metrics.csv", pairs)
    csv_out(dst / "source_limits.csv", out)
    save(dst / "source_quality.json", stats)
    np.savez_compressed(dst / "source_matrices.npz", **grams)
    if check_primary:
        print(
            "Checked 96 existing primary-window comparisons against the prior tables. No MRI images opened."
        )


if __name__ == "__main__":
    if len(sys.argv) != 4 or not __debug__:
        raise SystemExit(__doc__)
    pkg, cache, dst = [Path(x).resolve() for x in sys.argv[1:]]
    assert not dst.exists() and not any(
        dst.is_relative_to(p) or p.is_relative_to(dst) for p in (pkg, cache)
    )
    sys.path.insert(0, str(pkg))
    from sources import digest

    assert (
        digest(pkg / "direct" / "freeze.json")
        == "8a1365392f9630c8fa52e10e0e2709d7a78aa5b068928ad4ae7efa4e7e5c91de"
    )
    compute(pkg / "results", cache, dst, check_primary=True)
