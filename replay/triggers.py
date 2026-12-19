"""Independent 5 kHz EEG boundary check for the three extra R128 triggers.

This optional timing check uses no MRI pixels, does not affect the model or
change the original choice of volume zero. Run after staging the main inputs.
"""

from pathlib import Path
import argparse
import csv
import hashlib
import json
import re
import subprocess
import tempfile
import numpy as np
from catalogue import require, checked_path, outside, local_keys, resolve
from sources import digest, ORIGIN
from clock_check import header, events

PIN = "8b38c886f2d74268b7cfa8ca8733d5b139f741c21004d9479ec308eefc1a9fb0"
SAMPLES = 15000
STRIDE = 130
LABELS = ("pre", "first", "second", "window_first", "window_last", "penultimate", "last", "extra")


def segment(target, key, spec, total, dataset, fetch):
    start, size = spec["start"], spec["bytes"]
    end = start + size - 1
    require(key.endswith("_eeg.eeg") and "/eeg/" in key and 0 <= start <= end < total, "Raw EEG only")

    def verify(f):
        require(
            f.stat().st_size == size and digest(f) == spec["sha256"], "Raw EEG segment differs from pin"
        )

    if not target.exists():
        if dataset is None and not fetch:
            raise FileNotFoundError("Supply --dataset or --fetch to stage the optional EEG ranges.")
        with tempfile.TemporaryDirectory(dir=target.parent) as tmp:
            p = Path(tmp) / "samples"
            if dataset is not None:
                src = dataset / key
                require(
                    src.is_file()
                    and src.resolve().is_relative_to(dataset)
                    and src.stat().st_size == total,
                    "Materialize the public uncorrected EEG file locally",
                )
                with src.open("rb") as f:
                    f.seek(start)
                    p.write_bytes(f.read(size))
            else:
                hdr = Path(tmp) / "headers"
                subprocess.run(
                    [
                        "curl",
                        "-q",
                        "-fsS",
                        "--proto",
                        "=https",
                        "--retry",
                        "3",
                        "--max-time",
                        "180",
                        "--connect-timeout",
                        "30",
                        "--range",
                        f"{start}-{end}",
                        "--max-filesize",
                        str(size),
                        "-D",
                        str(hdr),
                        "-o",
                        str(p),
                        ORIGIN + key,
                    ],
                    check=True,
                    stdin=subprocess.DEVNULL,
                )
                require(
                    re.search(
                        rf"(?im)^content-range:\s*bytes {start}-{end}/{total}\s*$",
                        hdr.read_text(encoding="latin1"),
                    ),
                    "Server did not return this EEG interval",
                )
            verify(p)
            p.replace(target)
    verify(target)
    return np.fromfile(target, dtype="<i2").reshape(-1, SAMPLES, 65)


def waveform(x):
    """RMS changes over the first ten channels in each of 50 consecutive 60 ms intervals."""
    a = np.asarray(x[:, :, :10], dtype=np.float64).reshape(len(x), 50, 300, 10)
    gradient = np.sqrt(np.mean(np.diff(a, axis=2) ** 2, axis=3))
    return gradient - gradient.mean(axis=2, keepdims=True)


def describe(code, x):
    g = waveform(x)
    require(len(g) == 8, "Timing anchors")
    # The penultimate nominal volume is the reference, as in the earlier pilot.
    ref = g[5].mean(axis=0)
    norm = np.linalg.norm(g, axis=2) * np.linalg.norm(ref)
    corr = (g @ ref) / np.maximum(norm, 1.0e-12)
    out = []
    for i, label in enumerate(LABELS):
        profile = g[i].mean(axis=0)
        # One integer shift per anchor. Positive means a later scanner waveform.
        ks = np.arange(-25, 26)
        lag = ks[np.argmax([profile @ np.roll(ref, int(k)) for k in ks])]
        hits = int(np.sum(corr[i] > 0.90))
        leading = int(np.count_nonzero(np.cumprod(corr[i] > 0.90)))
        out.append(
            dict(
                window=code,
                anchor=label,
                cycles=50,
                matches_090=hits,
                leading_matches_090=leading,
                matches_070=int(np.sum(corr[i] > 0.70)),
                median_corr=float(np.median(corr[i])),
                waveform_lag_ms=float(lag * 0.2) if hits >= 40 else "",
            )
        )
    return out


def audit(cache, folder, dataset=None, fetch=False):
    text = Path(__file__).with_name("trigger_ranges.json").read_text(encoding="utf8")
    require(hashlib.sha256(text.encode()).hexdigest() == PIN, "Range manifest changed")
    meta = json.loads(text)
    pairs = list(resolve(local_keys(cache / "data")))
    result = []
    for v, paths in pairs[-3:]:
        code = v["sleep"]
        files = {}
        for kind in ("rawheader", "rawmarkers"):
            path = checked_path(cache, "data/" + paths[kind])
            require(digest(path) == v["files"][kind]["sha256"], "Header mismatch")
            files[kind] = path
        h = header(files["rawheader"])
        require(
            h["binary"] == "INT_16"
            and h["common"]["DataOrientation"] == "MULTIPLEXED"
            and h["common"]["SamplingInterval"] == "200"
            and len(h["names"]) == 65,
            "Raw EEG layout",
        )
        t = events(files["rawmarkers"])["r128"] - 1
        require(
            len(t) == v["volumes"] + 1 and np.all(np.diff(t) == SAMPLES), "Trigger count or spacing"
        )
        idx = v["start"]
        ranges = [
            ("onset", t[0] - SAMPLES, 3),
            ("window_first", t[idx], 1),
            ("window_last", t[idx + 199], 1),
            ("end", t[-3], 3),
        ]
        key = paths["rawheader"][:-4] + "eeg"
        blocks = []
        for label, first, count in ranges:
            item = meta[code]["parts"][label]
            require(
                item["start"] == first * STRIDE and item["bytes"] == count * SAMPLES * STRIDE,
                "Trigger range mismatch",
            )
            path = checked_path(folder, f"{code}_{label}.part")
            blocks.append(segment(path, key, item, meta[code]["full"]["bytes"], dataset, fetch))
        rows = describe(code, np.concatenate(blocks))
        result.extend(rows)
        print(code, " | ".join(f"{q['anchor']} {q['matches_090']}/50" for q in rows))
    return result


if __name__ == "__main__":
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--cache", type=outside, required=True)
    p.add_argument("--segments", type=outside, required=True)
    choice = p.add_mutually_exclusive_group()
    choice.add_argument("--dataset", type=outside)
    choice.add_argument("--fetch", action="store_true")
    a = p.parse_args()
    a.segments.mkdir(exist_ok=True, parents=True)
    found = audit(a.cache, a.segments, a.dataset, a.fetch)
    path = a.segments / "trigger_check.csv"
    from compare import same_csv

    expected = Path(__file__).resolve().parents[1] / "review" / "trigger_check.csv"
    with tempfile.TemporaryDirectory(dir=a.segments) as td:
        new = Path(td) / "trigger_check.csv"
        with new.open("x", encoding="utf8", newline="") as f:
            w = csv.DictWriter(f, fieldnames=list(found[0]), lineterminator="\n")
            w.writeheader()
            w.writerows(found)
        same_csv(new, expected)
        if path.exists():
            same_csv(new, path)
        else:
            new.replace(path)
    print("All 24 boundary checks agree with the review table.")
