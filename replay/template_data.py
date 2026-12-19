"""Pinned public FieldTrip template geometry. Geometry only, no package code."""

from pathlib import Path
from hashlib import sha1
from sources import save, digest

PIN = "1dc3bf1d56f7641564e4dc2e9427fd2fd3140c80"
FILES = {
    "headmodel/standard_bem.mat": ("60d2bccfb8355157187f82cd2a3e39c251bba21f", 7287774),
    "electrode/standard_1005.elc": ("4e695328b358db671ae94329ccaa42f44b80b773", 10478),
    "sourcemodel/cortex_20484.surf.gii": ("a71d31ab7376ad3f7249ea74e24608ca10849be3", 576128),
    "sourcemodel/cortex_5124.surf.gii": ("2defa17ca14bbdacd55d5129d56acb8f059e86e7", 134715),
}


def checked(path, bid, n):
    if not path.is_file() or path.stat().st_size != n:
        raise ValueError(path.name)
    if sha1(b"blob " + str(n).encode() + b"\0" + path.read_bytes()).hexdigest() != bid:
        raise ValueError("wrong git blob " + path.name)


def files(cache, online=False, results=None):
    base = cache / "template"
    root = "https://raw.githubusercontent.com/fieldtrip/fieldtrip/" + PIN + "/template/"
    record = []
    out = {}
    for rel, (bid, n) in FILES.items():
        p = base / Path(rel).name
        if p.is_symlink() or p.resolve() != p.absolute():
            raise ValueError("redirect")
        if not p.is_file():
            raise FileNotFoundError(p.name)
        checked(p, bid, n)
        record.append(dict(url=root + rel, blob=bid, sha256=digest(p), bytes=n))
        out[p.name] = p
    if results is not None:
        save(results / "template_sources.json", record)
    return out
