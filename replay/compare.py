"""Compare a completed independent build with the release. Never used to compute the fitted values."""

from pathlib import Path
import csv
import math
import platform

import nibabel
import numpy as np
import scipy
from sources import digest, read
from catalogue import require

ROOT = Path(__file__).resolve().parents[1]


def identical(a, b):
    return digest(a) == digest(b)


def same_csv(new, old):
    """Compare labels exactly and numeric cells with fixed, small tolerances."""
    with (
        old.open("r", newline="", encoding="utf8") as f,
        new.open("r", newline="", encoding="utf8") as g,
    ):
        orig, now = csv.reader(f), csv.reader(g)
        keys = next(orig)
        require(next(now) == keys, f"Column mismatch {old.name}")
        n = 0
        for n, (x, y) in enumerate(zip(orig, now, strict=True), 1):
            require(len(x) == len(y) == len(keys), f"Row width in {old.name}")
            for k, a, b in zip(keys, x, y, strict=True):
                if a == b and a.lower() not in ("nan", "inf", "-inf", "+inf"):
                    continue
                try:
                    aa, bb = float(a), float(b)
                except ValueError:
                    raise ValueError(f"Label mismatch in {old.name} row {n} column {k}") from None
                require(
                    math.isfinite(aa)
                    and math.isfinite(bb)
                    and math.isclose(aa, bb, rel_tol=2e-7, abs_tol=2e-10),
                    f"Numeric mismatch in {old.name} row {n} column {k}",
                )
        require(n, "Empty table")
    return n


def arrays(new, old):
    with np.load(new, allow_pickle=False) as a, np.load(old, allow_pickle=False) as b:
        require(sorted(a.files) == sorted(b.files), "Array keys")
        count = 0
        for k in b.files:
            x, y = a[k], b[k]
            require(x.shape == y.shape and x.dtype == y.dtype and np.isfinite(x).all(), "Array schema")
            # Matrix scales differ by orders of magnitude. Bound errors at each element
            # with a small allowance for roundoff near zero within this particular array.
            lim = 5e-13 * np.max(abs(y))
            np.testing.assert_allclose(x, y, rtol=2.0e-7, atol=lim, equal_nan=False, err_msg=k)
            count += int(np.array_equal(x, y))
    return dict(arrays=len(a.files), equal_arrays=count, byte_identical=identical(new, old))


def structure(actual, original):
    if isinstance(original, dict):
        require(isinstance(actual, dict) and set(actual) == set(original), "JSON keys")
        for k, v in original.items():
            structure(actual[k], v)
    elif isinstance(original, float):
        require(
            math.isfinite(actual) and math.isclose(actual, original, rel_tol=2e-7, abs_tol=2.0e-10),
            "JSON value",
        )
    else:
        require(type(actual) == type(original) and actual == original, "JSON type or label")


def verify_output(out, extra=False):
    checks = {}
    for name, count in [("inputs", 9), ("measured", 12), ("source", 2)]:
        folder = out / name
        ref = ROOT / name
        files = sorted(p.name for p in ref.glob("*.csv"))
        require(
            len(files) == count and files == sorted(p.name for p in folder.glob("*.csv")),
            "CSV inventory",
        )
        summary = {}
        for file in files:
            new, old = folder / file, ref / file
            summary[file] = dict(rows=same_csv(new, old), byte_identical=identical(new, old))
        checks[name] = summary
        exact = sum(it["byte_identical"] for it in summary.values())
        print(f"{name}: {count} tables agree numerically, {exact} byte-identical", flush=True)
    for name in ("inputs/statistics.npz", "source/source_matrices.npz"):
        checks[name] = arrays(out / name, ROOT / name)
    rec = read(out / "inputs/source_record.json")
    historical = read(ROOT / "inputs/source_record.json")
    for key in ("original_decision", "original_equal_person_mean"):
        structure(rec[key], historical[key])
    structure(read(out / "source/source_quality.json"), read(ROOT / "source/source_quality.json"))
    require(identical(out / "results.svg", ROOT / "results.svg"), "Figure differs")
    checks["decision_and_means"] = True
    checks["figure_byte_identical"] = True
    if extra:
        checks["review_products.npz"] = arrays(
            out / "review_products.npz", ROOT / "review" / "review_products.npz"
        )
        for name in (
            "clock.csv",
            "geometry.csv",
            "spatial_steps.csv",
            "field_controls.csv",
            "timing_sensitivity.csv",
            "orientation.csv",
            "noise_scale.csv",
        ):
            checks[name] = dict(
                rows=same_csv(out / name, ROOT / "review" / name),
                byte_identical=identical(out / name, ROOT / "review" / name),
            )
    return checks


def environment():
    return {
        "system": platform.system(),
        "arch": platform.machine(),
        "python": platform.python_version(),
        "numpy": np.__version__,
        "scipy": scipy.__version__,
        "nibabel": nibabel.__version__,
    }
