"""Selected definitions from the parent study, clock_check.py."""

from __future__ import annotations
import re, datetime as dt, hashlib
import numpy as np


def header(p):
    text = p.read_text(encoding="utf-8-sig")
    dic = {}
    h = {}
    for line in text.splitlines():
        line = line.strip()
        if line.startswith("["):
            h = dic.setdefault(line, {})
        elif "=" in line and not line.startswith(";"):
            k, v = line.split("=", 1)
            h[k.strip()] = v.strip()
    common = dic["[Common Infos]"]
    n = int(common["NumberOfChannels"])
    names = [dic["[Channel Infos]"][f"Ch{i + 1}"].split(",")[0] for i in range(n)]
    coords = [dic.get("[Coordinates]", {}).get(f"Ch{i + 1}", "") for i in range(n)]
    coords_digest = hashlib.sha256(";".join(coords).encode()).hexdigest()
    return dict(
        common=common,
        names=names,
        coords=coords,
        coords_hash=coords_digest,
        binary=dic["[Binary Infos]"]["BinaryFormat"],
        channels=[dic["[Channel Infos]"][f"Ch{i + 1}"] for i in range(n)],
        history=text.splitlines()[1].split("/", 1)[-1],
    )


def events(p):
    s = p.read_text(encoding="utf-8-sig")

    def pos(pattern):
        return np.array(list(map(int, re.findall(r"^Mk\d+=" + pattern + r",(\d+),", s, re.M))), int)

    date = re.findall(r"^Mk\d+=New Segment,,\d+,\d+,\d+,(\d{14,20})", s, re.M)
    return dict(
        r128=pos("Response,R128"),
        pulse=pos("Pulse Artifact,R"),
        segments=pos("New Segment,"),
        sync_off=pos("SyncStatus,Sync Off"),
        date=dt.datetime.strptime(date[0], "%Y%m%d%H%M%S%f" if len(date[0]) > 14 else "%Y%m%d%H%M%S")
        if date and int(date[0])
        else None,
    )


STAGE = {
    ("1", "0"): "N3",
    ("2", "0"): "N3",
    ("3", "0"): "N2",
    ("4", "0"): "N1",
    ("4", "1"): "REM",
    ("6", "0"): "wake",
    ("0", "0"): "unknown",
}


def scores(p):
    rows = [x.split() for x in p.read_text(encoding="utf-8-sig").splitlines() if x.strip()]
    if rows[0] not in (["Time", "Score", "REM", "MRIon"], ["fa", "Score", "REM", "MRIon"]):
        raise ValueError("score schema")
    table = [(t, STAGE[(a, b)], float(f)) for t, a, b, f in rows[1:]]
    time, stage, frac = map(np.asarray, zip(*table))
    if not np.all((frac >= 0) & (frac <= 1)):
        raise ValueError("MRIon fraction")
    return time, stage, frac


def boundaries(frac):
    """Times relative to the *row-zero* origin, a hypothesis, not a calibration."""
    ix = np.flatnonzero(frac > 0)
    if len(ix) < 2:
        raise ValueError("no identifiable transition")
    i, j = int(ix[0]), int(ix[-1])
    return (i + 1 - frac[i]) * 30, (j + frac[j]) * 30, int(np.sum(frac[i + 1 : j] != 1.0))


def stable_times(stage, frac, times, margin=0.0):
    """Within scanned N2/N3 for both row-zero and row-one alignment conventions.
    A true value requires the entire interval in the common mask.
    """
    t = np.asarray(times, float)
    ok = np.isin(stage, ["N2", "N3"]) & (frac == 1)
    lo = np.floor((t - margin) / 30).astype(int) - 1
    hi = np.floor((t + margin) / 30).astype(int)
    bad = np.r_[0, np.cumsum(~ok)]
    return (
        (lo >= 0)
        & (hi < len(stage))
        & (bad[np.clip(hi + 1, 0, len(stage))] == bad[np.clip(lo, 0, len(stage))])
    )
