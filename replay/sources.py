"""Local-only input checks and serialization. Network access lives in catalogue.py."""

from __future__ import annotations
from pathlib import Path
import csv, hashlib, json, re

HERE = Path(__file__).resolve().parent
COMMIT = "d2514e77f6aec06b912ec366536d9bc08a62dc92"
TARURL = "https://codeload.github.com/OpenNeuroDatasets/ds005127/tar.gz/" + COMMIT
ORIGIN = "https://s3.amazonaws.com/openneuro.org/ds005127/"
SLEEP = re.compile(r"(sub-\d{5})_(ses-[12])_task-sleep_acq-\d{8}T\d{4}")
AWAKE = re.compile(r"(sub-\d{5})_(ses-[12])_task-(rest|motion)_acq-\d{8}T\d{4}")


def read(path):
    return json.loads(Path(path).read_text(encoding="utf-8-sig"))


def save(path, obj):
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    s = json.dumps(obj, indent=2, allow_nan=False, ensure_ascii=False)
    tmp = path.with_suffix(path.suffix + ".partial")
    # Preserve the original selection byte hash on POSIX as well as Windows.
    tmp.write_text(s + "\n", encoding="utf8", newline="\r\n")
    tmp.replace(path)


def csv_out(path, rows):
    rows = list(rows)
    if not rows:
        raise ValueError(f"empty table: {path}")
    keys = list(dict.fromkeys(k for r in rows for k in r))
    path = Path(path)
    path.parent.mkdir(exist_ok=True, parents=True)
    with path.open("w", encoding="utf-8", newline="") as f:
        wr = csv.DictWriter(f, fieldnames=keys)
        wr.writeheader()
        wr.writerows(rows)


def digest(path):
    with open(path, "rb") as f:
        return hashlib.file_digest(f, "sha256").hexdigest()


def targets(run_id):
    """Return only non-image sleep targets or an explicitly awake scan."""
    a = AWAKE.fullmatch(run_id)
    if a:
        return {"awake": f"{a[1]}/{a[2]}/func-complex/{run_id}_bold.nii.gz"}
    m = SLEEP.fullmatch(run_id)
    if not m:
        raise ValueError("invalid run")
    pair = f"{m[1]}/{m[2]}"
    eeg = f"derivatives/eeg_gac_cbc/{pair}/{run_id}_eeg."
    raw = f"{pair}/eeg/{run_id}_eeg."
    return dict(
        header=eeg + "vhdr",
        markers=eeg + "vmrk",
        signal=eeg + "dat",
        motion=f"derivatives/afni_proc_motionpars/{pair}/{run_id}.1D",
        physio=f"{pair}/biopac/{run_id}.svd",
        rawheader=raw + "vhdr",
        rawmarkers=raw + "vmrk",
        score=f"derivatives/sleep_scoring_mr/{pair}/{run_id}.txt",
    )


def get(root, index, rid, kind, online=False):
    rel = targets(rid)[kind]
    if rel not in index:
        raise FileNotFoundError(rel)
    meta = index[rel]
    root = Path(root).resolve()
    p = root / rel
    if p.resolve() != p or p.is_symlink() or root not in p.resolve().parents:
        raise ValueError("redirected path refused")

    def verify(q):
        if q.stat().st_size != meta["bytes"] or digest(q) != meta["sha256"]:
            raise ValueError("size or hash mismatch: " + rel)

    if p.is_file():
        verify(p)
        return p
    raise FileNotFoundError("Missing verified object. Use the explicit fetch command.")
