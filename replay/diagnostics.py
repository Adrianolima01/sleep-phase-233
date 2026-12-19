"""Retrospective tests on the three already selected windows.

A second estimator uses unit complex numbers, QR projections, a 23x23 eigensystem
for the spatial patterns and a joint regression with the deep competitor. This file
does not call the original phase fitting, whitening, residual or lag-score routines.
"""

import csv
import numpy as np
import nibabel as nib
from scipy.linalg import lstsq
from scipy.optimize import linear_sum_assignment
from scipy.spatial.distance import cdist
import base
from catalogue import require, checked_path
from sources import digest
from signals import clip, integrate, fir, sampling
from study import data
from predict import getmaps, frontidx, SCALE

LAGS = (-3000, -1000, -500, -250, -120, -60, -30, -4, 0, 4, 30, 60, 120, 250, 500, 1000, 3000)
LEVELS = ("plane", "quadratic", "quadratic_pc1", "quadratic_pc2", "quadratic_pc3")
COLUMNS = (
    "F",
    "X",
    "Y",
    "Z",
    "D",
    "phase",
    "matched",
    "equivalent_plus",
    "equivalent_minus",
    "radial",
    "curved",
)
ENDPOINTS = (0, 4)
F, X, Y, Z, D, OBS = range(6)
N = 175
CAL = 24
WEIGHTS = np.array([0.25, 0.25, 0.5])


def write(path, rows):
    with path.open("x", encoding="utf8", newline="") as f:
        w = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        w.writeheader()
        w.writerows(rows)


def nearest_rotation(img):
    # Column j maps model axis j to public header RAS. Treat RAS superior as
    # a candidate field axis. This is a sensitivity test, not a scanner calibration.
    a = img.affine[:3, :3]
    p = np.array([[0.0, -1, 0], [-1, 0, 0], [0, 0, 1]])
    u, _, vt = np.linalg.svd((a / np.linalg.norm(a, axis=0)) @ p.T)
    R = u @ vt
    require(np.linalg.det(R) > 0.9999, "Handedness")
    return R


def basis(design):
    q, r = np.linalg.qr(design, mode="reduced")
    require(abs(np.diag(r)).min() > 1e-11, "Rank deficient nuisance model")
    return q


def project(rows, q):
    return rows - (rows @ q) @ q.T


def time_design(z):
    diff = np.diff(z[:, CAL:], axis=1).T
    diff -= diff.mean(axis=0)
    diff /= np.linalg.norm(diff, axis=0)
    return np.column_stack((np.ones(N), diff))


def physical_cycles(z):
    # Match endpoint phases across all slices, using the first harmonic of each signal.
    phases = z[:, [12, 13, 16, 17, 21, 22], CAL:].reshape(-1, N + 1)
    vectors = np.concatenate([phases[:, :N].T, phases[:, 1:].T], axis=1)
    costs = cdist(vectors, vectors, metric="sqeuclidean") / (vectors.shape[1] / 2)
    idx = np.arange(N)
    costs[np.abs(idx[:, None] - idx) < 6] = 1.0e5
    _, selected = linear_sum_assignment(costs)
    require(np.all(abs(selected - idx) >= 6), "Matched cycle separation")
    return selected


def eeg_lags(build, ref, r, levels):
    raw, start, _ = clip(build, r, ref)
    slow = fir(raw, (0.5, 2.0))
    values = []
    for ms in LAGS:
        ev = integrate(slow, sampling(start, lag=ms / 1000.0)[:, CAL:]).transpose(1, 0, 2)
        ev -= ev.mean(axis=1, keepdims=True)
        if ms == 0:
            np.testing.assert_allclose(ev, levels[:, :, CAL:], atol=2e-8, rtol=1e-9)
        values.append(np.diff(ev, axis=2))
    return np.array(values)


def calibration(raw, pos):
    """Construct one plane, three independent quadratic terms and three empirical modes."""
    unit = raw / abs(raw)
    change = (unit[:, 1:] * unit[:, :-1].conj()).imag
    cal = change[:, : CAL - 1]
    cal = cal - cal.mean(axis=1, keepdims=True)
    variance = np.mean(cal * cal, axis=1)
    precision = 1 / np.maximum(variance, max(1e-10, np.median(variance) / 4))
    w = np.sqrt(precision / np.median(precision))[:, None]
    x, y = pos[:, :2].T / 0.08
    q = basis(w * np.column_stack((np.ones(len(x)), x, y, x**2, x * y, y**2)))
    a = project((cal * w).T, q).T
    # Unlike a direct SVD, obtain the spatial modes through the time covariance.
    ev, vec = np.linalg.eigh(a.T @ a)
    require(ev[-3] > 0 and ev[-3] > ev[-4], "No stable third mode")
    full = basis(np.column_stack((q, a @ vec[:, [-1, -2, -3]])))
    return unit[:, CAL:], change[:, CAL:], w, full


def challenges(unit, y, markers, level, pos, radial):
    """Insert known fields into the complex test levels, then remeasure adjacent changes."""
    z = markers["Z"] @ level
    off = markers["S"] @ level
    curve = np.outer(pos[:, 0] * pos[:, 1], level[frontidx()].mean(axis=0))
    curve *= np.linalg.norm(np.diff(z)) / np.linalg.norm(np.diff(curve))
    for delta in (z, z + off, z - off, radial @ level, curve):
        simulated = unit * np.exp(0.60j * delta)
        yield (simulated[:, 1:] * simulated[:, :-1].conj()).imag - y


def temporal_holdout(out, fields, nuisance):
    """Fit the temporal terms at each site on training rows, then accumulate small Gram matrices."""
    for j, test in enumerate(np.array_split(np.arange(N), 4)):
        idx = np.arange(N)
        train = idx[(idx < test[0] - 5) | (idx > test[-1] + 5)]
        require(len(train) > nuisance.shape[1] + 4, "Short training set")
        coeff = lstsq(
            nuisance[train],
            fields[:, train, :]
            .reshape(len(fields), len(train), -1)
            .transpose(1, 0, 2)
            .reshape(len(train), -1),
            lapack_driver="gelsy",
        )[0]
        for part, use in enumerate((train, test)):
            fitted = (nuisance[use] @ coeff).reshape(len(use), len(fields), -1)
            resid = (fields[:, use, :] - fitted.transpose(1, 0, 2)).reshape(len(fields), -1)
            out[j, part] += resid @ resid.T


def evaluate_holdout(folds, direction):
    # F, X, Y, Z, D and phase. Refit both coefficients jointly in each training fold.
    improve = total = fixed = 0.0
    for train, test in folds:
        a = np.eye(6)
        H = np.stack((direction, a[D]))
        beta = np.linalg.solve(H @ train @ H.T, H @ train[:, OBS])
        noise = a[OBS] - train[D, OBS] / train[D, D] * a[D]
        pred = a[OBS] - beta @ H
        fixed_res = noise - 0.6 * (direction - (direction @ train[:, D]) / train[D, D] * a[D])
        base_sse = noise @ test @ noise
        total += base_sse
        improve += base_sse - pred @ test @ pred
        fixed += base_sse - fixed_res @ test @ fixed_res
    return 1e6 * improve / total, 1e6 * fixed / total


def lag_sums(bank, y, deep, maps, times, t):
    """Accumulate partial slope ingredients for the distributed design at each clock offset."""
    design = project(times, t)
    energy = (maps.T @ maps) @ design
    bank[:, 0] += np.sum(design * energy, axis=(1, 2))
    bank[:, 1] += np.einsum("lij,ij->l", design, maps.T @ deep)
    bank[:, 2] += np.einsum("lij,ij->l", design, maps.T @ y)


def rolling(bank, y, deep, maps, e, tq):
    # Evaluate all 164 permissible offsets in chunks. No FFT or circular
    # correlation shortcut from the frozen code is used.
    idx = np.arange(N)
    for a in range(0, len(bank), 16):
        b = min(a + 16, len(bank))
        indices = (idx - np.arange(6 + a, 6 + b)[:, None]) % N
        lag_sums(bank[a:b], y, deep, maps, e[:, indices].transpose(1, 0, 2), tq)


def slopes(bank, gram):
    ss = bank[:, 0] - bank[:, 1] ** 2 / gram[D, D]
    require(np.all(ss > 0), "Degenerate timing series")
    return (bank[:, 2] - bank[:, 1] * gram[D, OBS] / gram[D, D]) / ss


def regression(gram, vector):
    # Deep field refit at each step. The second returned coefficient is for the deep term.
    h = np.stack((vector, np.eye(len(gram))[D]))
    b = np.linalg.solve(h @ gram @ h.T, h @ gram[:, OBS:])
    denom = vector @ gram @ vector - (vector @ gram[:, D]) ** 2 / gram[D, D]
    return b[0], denom


def drop_stats(g, axes):
    A = np.eye(len(g))
    H = np.vstack((axes @ A[[X, Y, Z]], A[D]))
    q = H @ g @ H.T
    rhs = H @ g[:, OBS]
    beta = np.linalg.solve(q, rhs)
    baseline = g[OBS, OBS] - g[D, OBS] ** 2 / g[D, D]
    # Partial error increase for removing one field direction while refitting the others.
    ppm = 1e6 * beta[:3] ** 2 / np.linalg.inv(q).diagonal()[:3] / baseline
    return beta[:3], ppm


def raw_moments(img, start, build, prep, r, ref):
    """Construct all moments without using fitted statistics or the stored spatial basis."""
    levels, _, z = data(build, r)
    lag = eeg_lags(build, ref, r, levels)
    perm = physical_cycles(z)
    u = np.asarray(img.dataobj[..., start : start + 200], dtype=np.complex64)
    require(u.shape == (96, 72, 50, 200), "Image window mismatch")
    cutoff = 0.15 * np.quantile(abs(u[..., 0]), 0.95)
    m = len(COLUMNS)
    summary = np.zeros((5, m, m))
    cv = np.zeros((2, 4, 2, 6, 6))
    offsets = np.zeros((2, len(LAGS) + 1, 3))
    nulls = np.zeros((2, 164, 3))
    count = 0
    for k in range(50):
        i, j, pos, full = getmaps(k, build, prep)
        samples = u[i, j, k].astype(np.complex128)
        mag = abs(samples[:, :CAL])
        ok = (np.median(mag, axis=1) > cutoff) & np.isfinite(mag).all(1) & (mag.min(1) > 0)
        if sum(ok) < 80:
            continue
        raw, pos = samples[ok], pos[ok]
        count += len(raw)
        require(
            np.all(np.isfinite(raw)) and abs(raw).min() > 0,
            "These three windows should have no missing sites",
        )
        unit, y, weight, space = calibration(raw, pos)
        maps = {key: value[ok] for key, value in full.items()}
        lev = levels[k, :, CAL:]
        e = np.diff(lev, axis=-1)
        with np.load(build / "dense" / f"slice_{k:02d}.npz", allow_pickle=False) as q:
            radial = q["radial"][ok].astype(float) * SCALE
        designs = [
            maps["F"] * e[frontidx()].mean(0),
            *[maps[key] @ e for key in ("X", "Y", "Z", "D")],
            y,
        ]
        injected = list(challenges(unit, y, maps, lev, pos, radial))
        signals = np.array([weight * field for field in designs + injected])
        t = time_design(z[k])
        tq = basis(t)
        transformed = project(signals, tq)
        unfiltered = transformed.reshape(m, -1)
        full_gram = unfiltered @ unfiltered.T
        components = space.T @ transformed
        for step, nvec in enumerate((3, 6, 7, 8, 9)):
            # Orthogonality allows removal of the selected components in the small Gram matrix.
            part = components[:, :nvec].reshape(m, -1)
            summary[step] += full_gram - part @ part.T
            if step not in ENDPOINTS:
                continue
            a = ENDPOINTS.index(step)
            spatial = space[:, :nvec]
            presignal = signals[:6].transpose(0, 2, 1)
            temporal_holdout(cv[a], project(presignal, spatial), t)
            zmap = project((weight * maps["Z"]).T, spatial).T
            response, deep = transformed[OBS], transformed[D]
            sequence = np.concatenate((lag[:, k], e[:, perm][None]), axis=0)
            lag_sums(offsets[a], response, deep, zmap, sequence, tq)
            rolling(nulls[a], response, deep, zmap, e, tq)
        if k % 10 == 9:
            print(f"Alternative estimator {r['code']} slice {k + 1}/50", flush=True)
    return summary, cv, offsets, nulls, count


def check(x, y, tolerance=1e-7):
    np.testing.assert_allclose(x, y, atol=tolerance, rtol=1e-8, equal_nan=False)


def review_window(code, R, moments, inputs, rows):
    g_all, cv, timing, shifts, count = moments
    require(int(count) == int(inputs.one("sleep_quality", window=code)["voxels"]), "Mask count")
    eye = np.eye(len(COLUMNS))
    tilt = R[2] @ eye[[X, Y, Z]]
    axes = (("nominal", np.eye(3)), ("header", R))
    table = {}
    for num, g in enumerate(g_all):
        step = LEVELS[num]
        b, den = regression(g, eye[Z])
        front = regression(g, eye[F])[0][0]
        corrected = regression(g, tilt)[0][0]
        if num == 0:
            original_den = den
        rows["spatial_steps"].append(
            dict(
                window=code,
                adjustment=step,
                front=front,
                nominal=b[0],
                header=corrected,
                energy_vs_plane=den / original_den,
            )
        )
        rows["field_controls"].append(
            dict(
                window=code,
                adjustment=step,
                **{k: float(x) for k, x in zip(COLUMNS[6:], b[1:], strict=True)},
            )
        )
        if num not in ENDPOINTS:
            continue
        j = ENDPOINTS.index(num)
        tag = ("adjusted", "strict")[j]
        for model, coef in (("Z", b[0]), ("F", front)):
            target = inputs.one("sleep_effects", window=code, level=tag, model=model, partial="D")
            check(coef, float(target["beta"]))
            if model == "Z":
                check(b[1], float(target["plusZ06_recovered"]))
                check(den, float(target["design_ss"]), 1.0e-13)
            if not j:
                held = inputs.one("sleep_prediction", window=code, model=model)
                check(
                    evaluate_holdout(cv[j], eye[Z if model == "Z" else F, :6]),
                    [float(held[k]) for k in ("cv_ppm", "plus06_ppm")],
                    2.0e-6,
                )
        sl = slopes(timing[j], g)
        check(sl[LAGS.index(0)], b[0])
        series = slopes(shifts[j], g)
        if not j:
            ref = inputs("sleep_distributed_shifts", window=code, model="Z")
            check(
                series,
                [
                    float(v["beta"])
                    for v in ref
                    if v["offset"].isdigit() and 6 <= int(v["offset"]) <= 169
                ],
            )
            check(sl[-1], float(ref[-1]["beta"]))
        table[step] = (series, b[0], b[1], sl)
        for label, a in axes:
            axis_coef, unique = drop_stats(g, a)
            cv_ppm, fixed_ppm = evaluate_holdout(cv[j], a[2] @ eye[[X, Y, Z], :6])
            rows["orientation"].append(
                dict(
                    window=code,
                    adjustment=step,
                    axes=label,
                    axis_x=a[2, 0],
                    axis_y=a[2, 1],
                    axis_z=a[2, 2],
                    z_only=corrected if label == "header" else b[0],
                    joint_x=axis_coef[0],
                    joint_y=axis_coef[1],
                    joint_z=axis_coef[2],
                    unique_x_ppm=unique[0],
                    unique_y_ppm=unique[1],
                    unique_z_ppm=unique[2],
                    z_cv_ppm=cv_ppm,
                    z_plus06_ppm=fixed_ppm,
                )
            )
    return table


def noise_scale(model, adjustment, series, observed, recovered):
    """A counterfactual noise scale on these backgrounds. No population power calculation."""
    require(series.shape == (3, 164), "Unexpected shift family")
    pooled = (
        series[0, :, None, None] + series[1, None, :, None] + 2 * series[2, None, None, :]
    ).ravel() / 4
    cutoff = np.quantile(abs(pooled), 0.95)
    value = WEIGHTS @ observed
    step = WEIGHTS @ recovered
    return dict(
        model=model,
        adjustment=adjustment,
        combinations=len(pooled),
        observed=value,
        shift_sd=pooled.std(),
        abs95=cutoff,
        absolute_fraction=np.mean(abs(pooled) >= abs(value)),
        inserted_change=step,
        change_over_sd=step / pooled.std(),
        baseline_crossing=np.mean(abs(pooled) >= cutoff),
        shifted_plus_crossing=np.mean(abs(pooled + step) >= cutoff),
        shifted_minus_crossing=np.mean(abs(pooled - step) >= cutoff),
    )


def summarize(out, inputs, rows, windows):
    for k in (LEVELS[0], LEVELS[-1]):
        series, obs, rec, lags = (np.array(x) for x in zip(*(w[k] for w in windows), strict=True))
        for j, ms in enumerate((*LAGS, "cycle")):
            v = lags[:, j]
            rows["timing_sensitivity"].append(
                dict(adjustment=k, ms=ms, S1a=v[0], S1b=v[1], S2=v[2], mean=WEIGHTS @ v)
            )
        rows["noise_scale"].append(noise_scale("Z", k, series, obs, rec))
    shifts, obs, change = [], [], []
    for code in ("S1a", "S1b", "S2"):
        cur = inputs("sleep_shifts", window=code)
        shifts.append(
            [
                float(q["beta"])
                for q in cur
                if q["name"].startswith("roll") and 6 <= int(q["name"][4:]) <= 169
            ]
        )
        actual = inputs.one("sleep_effects", window=code, level="adjusted", model="F", partial="D")
        obs.append(float(actual["beta"]))
        change.append(float(actual["plus06_recovered"]))
    rows["noise_scale"].append(noise_scale("F", "plane", np.array(shifts), obs, change))
    for name, bank in rows.items():
        write(out / (name + ".csv"), bank)


def collect(out, values):
    inputs = base.Tables(out / "inputs")
    rows = {
        name: []
        for name in (
            "spatial_steps",
            "field_controls",
            "timing_sensitivity",
            "orientation",
            "noise_scale",
        )
    }
    tables, summary = [], {}
    for code, R, moments in values:
        tables.append(review_window(code, R, moments, inputs, rows))
        for tag, arr in zip(
            ("rotation", "gram", "folds", "lags", "shifts", "count"), (R, *moments), strict=True
        ):
            summary[code + "_" + tag] = arr
    require(len(tables) == 3, "Three windows required")
    np.savez_compressed(out / "review_products.npz", **summary)
    summarize(out, inputs, rows, tables)


def calculate(cache, out, pairs):
    build = out / "build"

    def sequence():
        for r, (v, paths) in zip(base.selected(), pairs[-3:], strict=True):
            spec = base.approved(r["run_id"])
            require(paths["phase"] == spec["key"], "Recording mismatch")
            p = checked_path(cache, "data/" + spec["key"])
            require(
                p.stat().st_size == spec["bytes"] and digest(p) == spec["sha256"], "Image integrity"
            )
            img = nib.load(p, keep_file_open=True)
            require(img.shape == (96, 72, 50, spec["volumes"]), "Image shape")
            yield (
                v["sleep"],
                nearest_rotation(img),
                raw_moments(img, spec["start"], build, build / "fields", r, base.REF),
            )

    collect(out, sequence())
