"""Selected definitions from the parent study, biopac.py."""

from pathlib import Path
from math import prod
import struct, tempfile
import numpy as np
from sources import get

TYPES = {
    1: "u1",
    2: "i2",
    3: "i4",
    4: "f4",
    5: "f8",
    6: "c8",
    9: "c16",
    12: "u2",
    13: "u4",
    14: "i8",
    15: "u8",
}


def unpack(raw):
    if len(raw) < 64 or len(raw) > 500_000_000:
        raise ValueError("size")
    endian = "<" if struct.unpack_from("<f", raw, 4)[0] == 1 else ">"
    at = 0

    def take(n):
        nonlocal at
        if n < 0 or at + n > len(raw):
            raise ValueError("bounds")
        at += n
        return memoryview(raw)[at - n : at]

    def arr(dtype, n):
        d = np.dtype(endian + dtype)
        return np.frombuffer(take(d.itemsize * n), d)

    def u64():
        return int(arr("u8", 1)[0])

    def block(depth=0):
        if depth > 8:
            raise ValueError("depth")
        typ, ndim = u64(), u64()
        if not 1 <= ndim <= 6:
            raise ValueError("dimensions")
        dims = tuple(int(i) for i in arr("u8", ndim)[::-1])
        n = prod(dims)
        if n > 120_000_000:
            raise ValueError("count")
        if typ == 7:
            if n > 10000:
                raise ValueError("strings")
            return [bytes(take(int(l))).decode("latin-1") for l in arr("u4", n)]
        if typ == 8:
            nt = int(arr("u4", 1)[0])
            if n > 2000 or nt > 2000 or n * nt > 30000:
                raise ValueError("metadata size")
            fields = block(depth + 1)
            if not isinstance(fields, list) or len(set(fields)) != nt or len(fields) != nt:
                raise ValueError("metadata tags")
            out = [{k: block(depth + 1) for k in fields} for _ in range(n)]
            return out[0] if n == 1 else out
        if typ not in TYPES:
            raise ValueError("type: " + str(typ))
        return arr(TYPES[typ], n).reshape(dims)

    sig, one, extent, version = arr("f4", 4)
    if sig != 0 or one != 1 or extent != 8 or not 11 <= version <= 11.41:
        raise ValueError("format")
    take(16)
    k = u64()
    if k != 3:
        raise ValueError("item count")
    sizes = list(map(int, arr("u8", 2)))
    if sum(sizes) + at != len(raw):
        raise ValueError("file length")
    out = []
    for size in sizes:
        end = at + size
        out.append(block() if size else None)
        if at != end:
            raise ValueError("object length")
    return out


def fetch_one(cache, index, r, recordings):
    rid = r["run_id"]
    path = cache / "biopac" / (rid + ".npz")
    path.parent.mkdir(exist_ok=True, parents=True)
    if path.exists():
        with np.load(path, allow_pickle=False) as z:
            if str(z["source_hash"]) != r["physio_sha256"]:
                raise ValueError("bio mismatch")
        return path
    with tempfile.TemporaryDirectory(dir=cache) as folder:
        p = get(recordings / "data", index, rid, "physio")
        d, h = unpack(p.read_bytes())
        if not isinstance(d, dict):
            raise ValueError("unk signal")
        keyset = ("MRTRIGGER", "ANALOG", "RESPBELLOWS", "PULSEOX")
        sig = {k: v for k, v in d.items() if k in keyset}
        if not ({"ANALOG", "MRTRIGGER"} & sig.keys()):
            raise ValueError(rid + " no candidate trigger")
        if len(set(len(a) for a in sig.values())) != 1:
            raise ValueError("length")
        if any(a.ndim != 1 for a in sig.values()):
            raise ValueError("array")
        tmp = Path(folder) / "short.npz"
        # Some files have an empty second item. Assume the other runs' nominal
        # 1000 Hz only for the cadence screen, then fit to the early R128s.
        stated = h is not None and "SAMPLING_FREQUENCY_HZ" in h
        rate = float(np.ravel(h["SAMPLING_FREQUENCY_HZ"])[0]) if stated else 1000.0
        comments = [str(c["SZCOMMENTTEXT"][0]) for c in h["CHANNEL"]] if h and "CHANNEL" in h else []
        np.savez_compressed(
            tmp,
            source_hash=r["physio_sha256"],
            hz=rate,
            rate_stated=stated,
            channels=list(d),
            comments=comments,
            **sig,
        )
        tmp.replace(path)
    return path
