"""Selected definitions from the parent study, direct/review.py."""

from base import *
from engine import NAMES, TAGS, RESP, read_images
from stage import summaries
from predict import eeg, getmaps, CAL
import tempfile
from scipy.linalg import lstsq


def close(a, b, reason="numeric check", atol=1.0e-8):
    np.testing.assert_allclose(a, b, rtol=1.0e-7, atol=atol, err_msg=reason)


def gram_fit(G, b, model, adjust):
    def coord(k):
        x = np.zeros(len(NAMES))
        if k == "A" or k == "B":
            x[1] = 1
            x[-1] = 1 if k == "A" else -1
        else:
            x[NAMES.index(k)] = 1
        return x

    X = np.stack([coord(k) for k in model + ("" if adjust == "none" else adjust)], axis=1)
    H = X.T @ G @ X
    result = np.linalg.solve(H, X.T @ b)
    return result[0], 1.0 / np.linalg.inv(H)[0, 0]


def check_table(a, b):
    for item, row in zip(a, b, strict=True):
        check(set(row) == set(item), "columns")
        for k, v in row.items():
            try:
                x, y = float(v), float(item[k])
            except (ValueError, TypeError):
                check(str(v) == str(item[k]), k)
                continue
            close(x, y, k)
    return True


def offline(out, awake=False):
    t = Tables(out)
    runs = controls() if awake else selected()
    for k, n in (
        ("effects", 42),
        ("crossfit", 12),
        ("sparse", 2),
        ("quality", 1),
        ("windows", 1),
        ("prediction", 3),
    ):
        check(len(t(k)) == len(runs) * n, k)
    with np.load(out / "sufficient.npz", allow_pickle=False) as arc:
        for r in runs:
            rid = r["run_id"]
            tag = "w" + short(r) + "_"
            perm = arc[tag + "swap"]
            n = len(perm)
            check(n == (75 if awake else 175), "increment count")
            check(
                set(perm) == set(range(n)) and min(abs(perm - np.arange(n))) >= 6, "matched permutation"
            )
            q = t.one("quality", run_id=rid)
            check(int(arc[tag + "n_sites"].sum()) == int(q["voxels"]), "mask")
            for j, k in enumerate(TAGS):
                G = arc[tag + "G"][j]
                b = arc[tag + "cross"][j]
                check(np.linalg.eigvalsh(G).min() > 0, "rank")
                for row in t("effects", run_id=rid, level=k):
                    v, d = gram_fit(G, b, row["model"], row["partial"])
                    close(d, float(row["design_ss"]), "exposure", 1.0e-13)
                    close(v[:3], [float(row[x]) for x in ("beta", "raw_angle", "log_magnitude")])
                    close(v[3:] - v[0], [float(row[k + "_recovered"]) for k in RESP[3:]])
                    close(
                        v[0] ** 2 * d / arc[tag + "power"][j, 0],
                        float(row["phase_fraction"]),
                        "energy",
                        1.0e-15,
                    )
            # Joint deep regression for every shifted frontal predictor.
            G = arc[tag + "G"][1]
            b = arc[tag + "cross"][1]
            lag = arc[tag + "lag"]
            beta = (lag[:, 2] * G[2, 2] - lag[:, 1] * b[2, 0]) / (lag[:, 0] * G[2, 2] - lag[:, 1] ** 2)
            shifts = t("shifts", run_id=rid)
            close(beta, [float(row["beta"]) for row in shifts])
            close(beta[-n], float(t.one("windows", run_id=rid)["front"]))
            for j, (tr, ts) in enumerate(arc[tag + "folds"]):
                for col, label in enumerate(("F", "Z", "cycle_F")):
                    ix = [col, 3]
                    w = np.linalg.solve(tr[np.ix_(ix, ix)], tr[ix, 4])
                    row = t.one("crossfit", run_id=rid, model=label, fold=j)
                    close(w[0], float(row["train_beta"]))
                    c = np.zeros(5)
                    c[4] = 1
                    c[3] = -tr[3, 4] / tr[3, 3]
                    v = np.zeros(5)
                    v[4] = 1
                    v[ix] = -w
                    close(c @ ts @ c - v @ ts @ v, float(row["reduction"]))
            for key in ("ordinary", "bounded"):
                scores = arc[tag + key]
                row = t.one("sparse", run_id=rid, filter=key)
                close([scores[0], scores[6:-5].std()], [float(row[h]) for h in ("beta", "null_sd")])

    # Rebuild the summary using the numerical CSVs, preserving name columns.
    def typed(r):
        v = dict(r)
        for k, x in r.items():
            if x and k not in (
                "run_id",
                "person",
                "source",
                "model",
                "level",
                "filter",
                "partial",
                "name",
            ):
                v[k] = float(x)
        return v

    raw = {k: [typed(r) for r in t(k)] for k in ("effects", "quality", "shifts", "crossfit", "sparse")}
    with tempfile.TemporaryDirectory() as path:
        d = Path(path)
        summaries(raw, runs, d)
        for k in ("prediction", "windows", "people"):
            check_table(t(k), Tables(d)(k))
        found = read(d / "summary.json")
        ref = read(out / "summary.json")
        for k in ("equal_person_mean", "shifts"):
            check_table([found[k]], [ref[k]])
        check(
            (found["n_people"], found["windows"]) == (ref["n_people"], ref["windows"]), "summary counts"
        )
    print(
        "Verified",
        len(runs),
        "windows. Joint regression, shifts, held predictions, sparse scores and participant weighting passed.",
        flush=True,
    )


def second_fit(cache, prep, r, path, awake=False):
    """Recalculate the primary slope from scratch by column-wise least squares.

    This version does not call engine.analyze, its residual helper or its
    sufficient statistics. Time adjustment comes before the spatial fit.
    """
    if awake:
        first, total, n = 0, 100, 100
    else:
        a = approved(r["run_id"])
        first, total, n = a["start"], a["volumes"], N
    image = read_images(path, first, n, total)
    info = eeg(cache, r, n)
    thresh = 0.15 * np.quantile(np.abs(image[..., 0]), 0.95)
    cov = np.zeros((4, 4))
    count = 0
    for k in range(50):
        i, j, p, M = getmaps(k, cache, prep)
        u = image[i, j, k, :].astype(np.complex128)
        xo = abs(u[:, :CAL])
        sel = np.isfinite(xo).all(1) & (xo.min(1) > 0) & (np.median(xo, axis=1) > thresh)
        if sum(sel) < 80:
            continue
        count += int(sum(sel))
        v = u[sel]
        v = v / np.where(abs(v) > 0, abs(v), 1.0)
        phase = np.imag(v[:, 1:] * v[:, :-1].conj())
        phase = np.where(np.isfinite(phase), phase, 0.0)
        variance = phase[:, : CAL - 1].var(axis=1)
        prec = 1.0 / np.maximum(max(1.0e-10, np.median(variance) * 0.25), variance)
        w = np.sqrt(prec / np.median(prec))[:, None]
        x = np.c_[np.ones(sum(sel)), p[sel, :2]] * w
        f = M["F"][sel] * info["F"]["lag0"][k]
        z = M["Z"][sel] @ info["E"][k]
        d = M["D"][sel] @ info["E"][k]
        a = info["Z"][k].T
        a = a - a.mean(0)
        a = np.c_[np.ones(len(a)), a / np.maximum(np.linalg.norm(a, axis=0), 1.0e-12)]
        stack = []
        for y in (f, z, d, phase[:, CAL:]):
            ph = w * (y - (a @ lstsq(a, y.T, cond=1.0e-10, lapack_driver="gelsy")[0]).T)
            ph = ph - x @ lstsq(x, ph, lapack_driver="gelsy")[0]
            stack.append(ph.ravel())
        mat = np.array(stack)
        cov += mat @ mat.T
    result = {}
    for j, name in enumerate(("F", "Z")):
        ix = [j, 2]
        coeff = np.linalg.solve(cov[np.ix_(ix, ix)], cov[ix, 3])
        result[name] = float(coeff[0])
    return dict(**ids(r), sites=count, **result)


def raw_check(cache, prep, out, lookup, awake=False):
    t = Tables(out)
    v = []
    for r in controls() if awake else selected():
        d = second_fit(cache, prep, r, lookup(r), awake)
        for k in ("F", "Z"):
            b = float(
                t.one("effects", run_id=r["run_id"], model=k, level="adjusted", partial="D")["beta"]
            )
            close(d[k], b, k)
            d[k + "_abs_error"] = abs(d[k] - b)
        check(int(t.one("quality", run_id=r["run_id"])["voxels"]) == d["sites"], "mask mismatch")
        v.append(d)
        print("Rebuilt two phase slopes", r["code"], flush=True)
    csv_out(out / "raw_recheck.csv", v)
