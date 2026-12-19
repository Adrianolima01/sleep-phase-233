"""Selected definitions from the parent study, select_eeg.py."""

from pathlib import Path
import tempfile
import numpy as np
from sources import get, targets
from clock_check import scores, header, stable_times

NTR = 200

GUARD = 0.25

PADDING = 15

FS = 250

DROP = {"E1", "E2", "ECG", "EMG", "O1", "O2", "Oz", "TP9", "TP10", "F7", "F8", "PPO2h", "M1", "M2"}


def contiguous(mask, n=NTR):
    edge = np.flatnonzero(np.diff(np.r_[False, mask, False].astype(int)))
    candidates = [(int(a), int(b)) for a, b in edge.reshape(-1, 2) if b - a >= n]
    if not candidates:
        return None
    a, b = max(candidates, key=lambda ab: ab[1] - ab[0])
    return a + (b - a - n) // 2


def window(cache, index, r):
    night = r["night"]
    person = r["person"]
    rid = r["run_id"]
    paths = targets(rid)
    first = float(r["raw_start_s"])
    tt = first + 3 * np.arange(int(r["volumes"])) + 1.5
    _, stage, frac = scores(get(cache / "data", index, rid, "score"))
    good = stable_times(stage, frac, tt, 1.5 + GUARD)
    start = contiguous(good)
    if start is None:
        raise ValueError("no block")
    num = tt[start : start + NTR]
    row0 = (num // 30).astype(int)
    a, b = stage[row0], stage[row0 - 1]
    return dict(
        run_id=rid,
        person=person,
        night=night,
        group="primary" if night == "ses-2" else "repeat",
        montage=r["montage"],
        tr_first=start,
        tr_last_inclusive=start + NTR - 1,
        tr_count=NTR,
        start_s=round(first + 3 * start, 6),
        disagree_N2_N3=int((a != b).sum()),
        N3_both=int(((a == "N3") & (b == "N3")).sum()),
        N2_both=int(((a == "N2") & (b == "N2")).sum()),
        signal_bytes=int(r["corr_bytes"]),
        signal_sha256=index[paths["signal"]]["sha256"],
        physio_bytes=index[paths["physio"]]["bytes"],
        physio_sha256=index[paths["physio"]]["sha256"],
    )


def sample(cache, index, r, recordings):
    rid = r["run_id"]
    hdr = header(get(recordings / "data", index, rid, "header"))
    c = hdr["common"]
    if (c["DataOrientation"], c["NumberOfChannels"], c["SamplingInterval"], hdr["binary"]) != (
        "VECTORIZED",
        "65",
        "4000",
        "IEEE_FLOAT_32",
    ):
        raise ValueError("incompatible layout")
    names = hdr["names"]
    scalp = [n for n in names if n not in DROP]
    if len(scalp) != 56 or len(set(scalp)) != 56:
        raise ValueError("layout")
    n = int(c["DataPoints"])
    if 4 * n * len(names) != r["signal_bytes"]:
        raise ValueError("length mismatch")
    lo = int(np.floor((r["start_s"] - PADDING) * FS))
    hi = int(np.ceil((r["start_s"] + 3 * NTR + PADDING) * FS))
    if not 0 <= lo < hi <= n:
        raise ValueError("padding")
    dest = cache / "clips" / (rid + ".npz")
    dest.parent.mkdir(exist_ok=True, parents=True)
    if dest.is_file():
        with np.load(dest, allow_pickle=False) as z:
            if (
                z["signal"].shape != (65, hi - lo)
                or str(z["source_hash"]) != r["signal_sha256"]
                or int(z["lo"]) != lo
            ):
                raise ValueError("inconsistent local excerpt")
        return dest
    with tempfile.TemporaryDirectory(dir=cache) as td:
        # Only the verified time window enters the new analysis directory.
        p = get(recordings / "data", index, rid, "signal")
        vec = np.memmap(p, dtype="<f4", mode="r", shape=(len(names), n), order="C")
        data = vec[:, lo:hi].copy()
        del vec
        if not np.all(np.isfinite(data)):
            raise ValueError("non-finite sample: " + rid)
        tmp = Path(td) / "window.npz"
        np.savez(tmp, signal=data, lo=lo, source_hash=r["signal_sha256"], names=np.array(names))
        tmp.replace(dest)
    return dest
