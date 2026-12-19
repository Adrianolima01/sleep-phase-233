"""Offline reanalysis of the retrospective timing, direction and insertion checks.

Uses only the compact products of the second fit and NumPy. The original
three windows come from two people. Their weights are 1/4, 1/4 and 1/2.
"""

from pathlib import Path
import csv
import hashlib
import json
import numpy as np

ROOT = Path(__file__).resolve().parent
FOLDER = ROOT / "review"
CODES = ("S1a", "S1b", "S2")
ADJUST = ("plane", "quadratic", "quadratic_pc1", "quadratic_pc2", "quadratic_pc3")
MODELS = ("matched", "equivalent_plus", "equivalent_minus", "radial", "curved")


def read(name, root=FOLDER):
    with (root / (name + ".csv")).open("r", encoding="utf8", newline="") as f:
        return list(csv.DictReader(f))


def only(rows, **kw):
    [item] = [r for r in rows if all(r[k] == v for k, v in kw.items())]
    return item


def check(a, b, tol=1.0e-7):
    np.testing.assert_allclose(a, np.asarray(b, float), atol=tol, rtol=1.0e-8, equal_nan=False)


def mean(x):
    return (x[0] + x[1] + 2 * x[2]) / 4


def regress(g):
    # Remove the deep comparator by a Schur complement; all other terms stay in order.
    return g - np.outer(g[:, 4], g[4]) / g[4, 4]


def cv_independent(folds, rotate):
    # Remove the deep field using training coefficients and then evaluate the new slope.
    a = np.zeros(6)
    a[1:4] = rotate[2]
    delta = np.zeros(2)
    total = 0.0
    for train, test in folds:
        err = np.eye(6)[5] - train[4, 5] / train[4, 4] * np.eye(6)[4]
        x = a - (a @ train[:, 4]) / train[4, 4] * np.eye(6)[4]
        coef = np.array([(x @ train @ err) / (x @ train @ x), 0.6])
        delta += 2 * coef * (x @ test @ err) - coef**2 * (x @ test @ x)
        total += err @ test @ err
    return 1e6 * delta / total


def check_reference_receipt():
    """Check the internal consistency of the saved record without opening the recordings."""
    replay = ROOT / "replay"
    log = json.loads((replay / "verified_run.json").read_bytes())
    manifest = (replay / "selection.json").read_text(encoding="utf8").encode()
    assert log["selection_sha256"] == hashlib.sha256(manifest).hexdigest()
    plan = json.loads(manifest)
    items = [q for w in plan["windows"] for q in w["files"].values()] + plan["templates"]
    assert log["entry"] == "all"
    assert len(items) == log["public_inputs"] == 230
    assert sum(i["bytes"] for i in items) == log["input_bytes"] == 11892347792
    n = len(json.loads((replay / "intermediate_hashes.json").read_bytes()))
    assert log["historical_intermediates"] == dict(total=n, byte_identical=n, different=[])
    output = log["comparisons"]
    assert output["decision_and_means"] and output["figure_byte_identical"]
    tables = 0
    for folder in ("inputs", "measured", "source", "review"):
        for p in (ROOT / folder).glob("*.csv"):
            if p.name == "trigger_check.csv":
                continue  # Separate 5 kHz segment replay.
            details = output[p.name] if folder == "review" else output[folder][p.name]
            assert len(read(p.stem, p.parent)) == details["rows"] and details["byte_identical"]
            tables += 1
    count = 0
    for name in ("inputs/statistics.npz", "source/source_matrices.npz", "review/review_products.npz"):
        details = output[name.removeprefix("review/")]
        with np.load(ROOT / name, allow_pickle=False) as f:
            assert len(f.files) == details["arrays"] == details["equal_arrays"]
            assert details["byte_identical"]
            count += len(f.files)
    assert (n, tables, count) == (59, 30, 74)
    print("Reference run record agrees with the selection, 30 tables and 74 array entries.")


def run():
    if not __debug__:
        raise SystemExit("Enable Python assertions")
    check_reference_receipt()
    steps = read("spatial_steps")
    signals = read("field_controls")
    timing = read("timing_sensitivity")
    axes = read("orientation")
    noise = read("noise_scale")
    before = read("spatial", ROOT / "measured")
    shift_bank = {k: [] for k in ADJUST[::4]}
    assert [len(q) for q in (steps, signals, timing, axes, noise)] == [15, 15, 36, 12, 3]
    with np.load(FOLDER / "review_products.npz", allow_pickle=False) as f:
        for code in CODES:
            g = f[code + "_gram"]
            assert g.shape == (5, 11, 11) and np.isfinite(g).all()
            # Project the *measured* covariance and all inserted fields with the same operation.
            r = f[code + "_rotation"]
            check(r.T @ r, np.eye(3))
            check(np.linalg.det(r), 1)
            assert int(f[code + "_count"]) == int(
                only(read("sleep_quality", ROOT / "inputs"), window=code)["voxels"]
            )
            last = None
            for i, tag in enumerate(ADJUST):
                row = only(steps, window=code, adjustment=tag)
                inject = only(signals, window=code, adjustment=tag)
                h = regress(g[i])
                if last is not None:
                    assert np.linalg.eigvalsh(last - h).min() >= -1.0e-10 * np.linalg.norm(last)
                last = h
                if i == 0:
                    denom = h[3, 3]
                a = r[2]
                z = h[3, 5] / h[3, 3]
                check(
                    [z, h[0, 5] / h[0, 0], h[3, 3] / denom, a @ h[1:4, 5] / (a @ h[1:4, 1:4] @ a)],
                    [row[k] for k in ("nominal", "front", "energy_vs_plane", "header")],
                )
                check(h[3, 6:] / h[3, 3], [inject[k] for k in MODELS])
                if i not in (0, 4):
                    continue
                col = ("standard", "strict")[i // 4]
                src = only(before, task="sleep", window=code, model="Z")
                check([z, h[3, 6] / h[3, 3]], [src[col], src[col + "_addition"]])
                for lab, rotation in (("nominal", np.eye(3)), ("header", r)):
                    actual = only(axes, window=code, adjustment=tag, axes=lab)
                    check(rotation[2], [actual["axis_" + k] for k in "xyz"])
                    q = rotation @ h[1:4, 1:4] @ rotation.T
                    b = rotation @ h[1:4, 5]
                    beta = np.linalg.solve(q, b)
                    check(beta, [actual["joint_" + k] for k in "xyz"])
                    check(b[2] / q[2, 2], actual["z_only"])
                    for j, k in enumerate("xyz"):
                        use = np.arange(3) != j
                        sub = np.linalg.solve(q[np.ix_(use, use)], b[use])
                        delta = (b @ beta - b[use] @ sub) * 1e6 / h[5, 5]
                        check(delta, actual["unique_" + k + "_ppm"])
                    check(
                        cv_independent(f[code + "_folds"][i // 4], rotation),
                        [actual["z_cv_ppm"], actual["z_plus06_ppm"]],
                        2e-6,
                    )
                for which in ("lags", "shifts"):
                    arr = f[code + "_" + which][i // 4]
                    # Explicit 2x2 regressions for every delay and circular shift.
                    values = np.array(
                        [
                            np.linalg.solve([[e, d], [d, g[i, 4, 4]]], [y, g[i, 4, 5]])[0]
                            for e, d, y in arr
                        ]
                    )
                    if which == "lags":
                        profile = [q for q in timing if q["adjustment"] == tag]
                        check(values, [q[code] for q in profile])
                        check(z, only(profile, ms="0")[code])
                    else:
                        shift_bank[tag].append(values)
    for item in timing:
        check(mean(np.array([float(item[k]) for k in CODES])), item["mean"])
    frontal = read("sleep_shifts", ROOT / "inputs")
    for row in noise:
        key = row["adjustment"]
        if row["model"] == "Z":
            v = shift_bank[key]
        else:
            v = [
                np.array(
                    [
                        float(only(frontal, window=c, name="roll" + str(i))["beta"])
                        for i in range(6, 170)
                    ]
                )
                for c in CODES
            ]
        # Build the same collection in a different order, using the first and last windows together.
        dist = np.add.outer(np.add.outer(v[0], 2 * v[2]).ravel(), v[1]).ravel() / 4
        assert dist.size == int(row["combinations"]) == 4410944
        summaries = [only(before, task="sleep", window=q, model=row["model"]) for q in CODES]
        level = "standard" if key == "plane" else "strict"
        change = mean([float(q[level + "_addition"]) for q in summaries])
        obs = mean([float(q[level]) for q in summaries])
        crit = np.quantile(abs(dist), 0.95)
        check(
            [
                obs,
                dist.std(),
                crit,
                np.mean(abs(dist) >= abs(obs)),
                change,
                change / dist.std(),
                *[np.mean(abs(dist + a) >= crit) for a in (0.0, change, -change)],
            ],
            [
                row[k]
                for k in (
                    "observed",
                    "shift_sd",
                    "abs95",
                    "absolute_fraction",
                    "inserted_change",
                    "change_over_sd",
                    "baseline_crossing",
                    "shifted_plus_crossing",
                    "shifted_minus_crossing",
                )
            ],
        )
    clocks = read("clock")
    geo = read("geometry")
    markers = read("trigger_check")
    assert len(markers) == 24
    for code, end in zip(CODES, (35, 45, 32), strict=True):
        for anchor in (
            "pre",
            "first",
            "second",
            "window_first",
            "window_last",
            "penultimate",
            "last",
            "extra",
        ):
            row = only(markers, window=code, anchor=anchor)
            assert int(row["cycles"]) == 50
            assert (
                int(row["matches_090"])
                == int(row["leading_matches_090"])
                == (end if anchor == "extra" else 50)
            )
            assert int(row["matches_090"]) <= int(row["matches_070"]) <= 50
    assert len(clocks) == 26 and len(geo) == 3
    assert [int(v["first"]) for v in clocks[-3:]] == [74, 321, 197]
    assert all(
        float(v["max_marker_error_ms"]) <= 4.01
        and int(v["count"]) == 200
        and sum(int(v[k]) for k in ("N2_both", "N3_both", "split_N2_N3")) == 200
        for v in clocks
    )
    assert all(
        v["orientation"] == "PLS"
        and v["code"] == v["complex_slice_code"] == "5"
        and abs(float(v["slice_ms"]) - 60) < 0.001
        for v in geo
    )
    for tag, expected in (("plane", 1), ("quadratic_pc3", 10)):
        valid = [w for w in timing if w["adjustment"] == tag and w["ms"] != "cycle"]
        assert len(valid) == 17
        lag = float(only(valid, ms="0")["mean"])
        rank = 1 + sum(abs(float(w["mean"])) > abs(lag) for w in valid)
        assert rank == expected
        assert all(max(valid, key=lambda w: abs(float(w[k])))["ms"] != "0" for k in CODES)
        print(f"{tag}: nominal zero-delay rank {rank} of 17, equal-person slope {lag:+.4f}")
    print(
        "Checked the spatial steps, rotations, blocked predictions, complex insertions and timing summaries."
    )


if __name__ == "__main__":
    run()
