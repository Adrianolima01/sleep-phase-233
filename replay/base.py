"""Local bindings used by the unmodified five analysis modules in provenance/frozen."""

from pathlib import Path
import sys
import numpy as np

from sources import read, save, csv_out, digest
from summaries import Tables
from catalogue import require as check, SLEEP_LOCK

# Names required by the original modules using "from base import *".
__all__ = [
    "Path",
    "sys",
    "np",
    "read",
    "save",
    "csv_out",
    "digest",
    "Tables",
    "check",
    "N",
    "CAL",
    "ROOT",
    "REF",
    "approved",
    "selected",
    "controls",
    "short",
    "ids",
]

N = 200
CAL = 24
ROOT = Path(__file__).resolve().parents[1]
REF = None
_RECORDS = ()
_APPROVED = {}


def bind(ref, pairs):
    """Recompute this binding from the selected inventory before importing frozen code."""
    global REF, _RECORDS, _APPROVED
    REF = ref
    _RECORDS = tuple(pairs)
    _APPROVED = {}
    assert len(_RECORDS) == 26
    for (v, paths), (code, start, volumes, sha) in zip(_RECORDS[-3:], SLEEP_LOCK, strict=True):
        obj = v["files"]["phase"]
        check(
            (v["sleep"], v["start"], v["volumes"], obj["sha256"]) == (code, start, volumes, sha),
            "Window or digest changed",
        )
        key = paths["phase"]
        rid = v["run_id"]
        check(
            key == "/".join([*rid.split("_")[:2], "func-complex", rid + "_bold.nii.gz"]), "Wrong image"
        )
        _APPROVED[rid] = dict(start=start, count=N, volumes=volumes, key=key, **obj)
    check(len(_APPROVED) == 3, "Duplicate target")
    frozen = ROOT / "provenance" / "frozen"
    record = read(ROOT / "provenance" / "order.json")
    for name, sha in record["files_included"].items():
        path = (ROOT / name).resolve()
        check(path.parent == frozen and digest(path) == sha, "Frozen code mismatch")
    sys.path[:0] = [str(frozen), str(ROOT)]


def approved(rid):
    check(rid in _APPROVED, "An unapproved sleep image was requested")
    return dict(_APPROVED[rid])


def records():
    rows = read(REF / "selection.json") + read(REF / "extension.json")
    for r, (v, _) in zip(rows, _RECORDS, strict=True):
        check(
            (r["code"], r["run_id"], r["person"], r["group"], r["tr_first"], r["tr_count"])
            == (v["code"], v["run_id"], v["run_id"].split("_")[0], v["group"], v["start"], N),
            "Unexpected prepared data",
        )
    return rows


def selected():
    return records()[-3:]


def controls():
    return [
        dict(r, awake=v["awake"])
        for r, (v, _) in zip(records(), _RECORDS, strict=True)
        if v["group"] == "primary"
    ]


def short(r):
    return r["code"]


def ids(r):
    return dict(run_id=r["run_id"], person=r["person"], source=r.get("awake", r["run_id"]))
