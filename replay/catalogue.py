"""Stage only the pinned public inputs. The replay itself has no network route."""

from pathlib import Path
from concurrent.futures import ThreadPoolExecutor
from dataclasses import dataclass
import argparse
import hashlib
import json
import re
import shutil
import subprocess
import tarfile
import tempfile

from sources import AWAKE, COMMIT, ORIGIN, SLEEP, TARURL, digest, targets

HERE = Path(__file__).resolve().parent
PLAN = HERE / "selection.json"
PLAN_SHA = "e772fa7281d1b1bc0d4026e3d70690745141150423ccf3d2478642101452079a"
SLEEP_LOCK = (
    ("S1a", 74, 436, "2b1a255d8cd81d11f1e89dd96fed64449d408a6e7128e6fade215fd4fc69aed0"),
    ("S1b", 321, 567, "2493f1201a466a330b323b5be9e691576bbc1260910bb68a0a4ce62786aa2863"),
    ("S2", 197, 486, "7ebd641a897f1959235eaec8fd1833cd2c7df833ceb9a8f50fda8e933bbb83a6"),
)
TEMPLATE_ROOT = "https://raw.githubusercontent.com/fieldtrip/fieldtrip/1dc3bf1d56f7641564e4dc2e9427fd2fd3140c80/template/"


def require(value, message):
    if not value:
        raise ValueError(message)


def plan():
    # Normalize CRLF in a checkout with autocrlf. All binaries use exact byte checks.
    encoded = PLAN.read_text(encoding="utf8").encode("utf8")
    require(hashlib.sha256(encoded).hexdigest() == PLAN_SHA, "Selection changed")
    spec = json.loads(encoded)
    windows = spec["windows"]
    require(spec["commit"] == COMMIT and len(windows) == 26, "Wrong release or count")
    approved = [
        (w["sleep"], w["start"], w["volumes"], w["files"]["phase"]["sha256"])
        for w in windows
        if "sleep" in w
    ]
    require(tuple(approved) == SLEEP_LOCK, "Only three specific windows are permitted")
    require([w["person"] for w in windows[-3:]] == ["P13", "P13", "P14"], "Sleep grouping")
    require(not {w["person"] for w in windows[:-3]} & {"P13", "P14"}, "Group overlap")
    return spec


def outside(path):
    p = Path(path).expanduser().resolve()
    repo = HERE.parent
    require(
        not p.is_relative_to(repo) and not repo.is_relative_to(p),
        "Choose a sibling directory outside this checkout",
    )
    return p


def checked_path(root, key):
    root = root.resolve()
    p = root / key
    require(p.is_relative_to(root) and p.resolve() == p and not p.is_symlink(), "Redirected cache path")
    return p


def download(url, dest, size, prefix=False):
    require(url.startswith((ORIGIN, TEMPLATE_ROOT)) or url == TARURL, "Unknown source")
    require(0 < size <= 2_000_000_000, "Unreasonable size")
    args = [
        "curl",
        "-q",
        "-fsS",
        "--proto",
        "=https",
        "--retry",
        "3",
        "--connect-timeout",
        "30",
        "--max-time",
        "1800",
        "--max-filesize",
        str(size),
    ]
    if prefix:
        args += ["--range", "0-8191"]
    subprocess.run([*args, "--output", str(dest), url], check=True, stdin=subprocess.DEVNULL)


def index(path):
    """Parse git-annex names only. Never extract a tar member or follow a link."""
    ptr = {}
    with tarfile.open(path, "r:gz") as tar:
        for item in tar:
            root, _, rel = item.name.partition("/")
            require(root == "ds005127-" + COMMIT, "Unexpected metadata release")
            if item.issym():
                m = re.search(r"SHA256E-s(\d+)--([a-f0-9]{64})", item.linkname)
                if m:
                    require(rel not in ptr, "Duplicate annex pointer")
                    ptr[rel] = dict(bytes=int(m[1]), sha256=m[2])
    listing = "\n".join(f"{k}\t{v['bytes']}\t{v['sha256']}" for k, v in sorted(ptr.items()))
    require(
        hashlib.sha256(listing.encode()).hexdigest() == plan()["annex_sha256"],
        "Annex inventory differs",
    )
    return ptr


def release_index(cache, fetch=False):
    p = checked_path(cache, "release.tar.gz")
    if not p.exists():
        if not fetch:
            raise FileNotFoundError("Missing metadata archive. Use fetch or import-data first.")
        with tempfile.TemporaryDirectory(dir=cache) as td:
            tmp = Path(td) / "inventory"
            download(TARURL, tmp, 30_000_000)
            idx = index(tmp)
            tmp.replace(p)
            return idx
    return index(p)


def local_keys(dataset):
    # Ignore all other MRI series, even when the user has a full dataset.
    for pattern in (
        "sub-*/ses-*/eeg/*_task-sleep_*_eeg.vhdr",
        "sub-*/ses-*/func-complex/*_task-rest_*_bold.nii.gz",
    ):
        for p in dataset.glob(pattern):
            yield p.relative_to(dataset).as_posix()


def run_hash(rid):
    return hashlib.sha256(rid.encode("ascii")).hexdigest()


def resolve(keys):
    """Map hashed public keys to the exact BIDS objects on the reader's machine."""
    names = {}
    for key in keys:
        leaf = key.rsplit("/", 1)[-1]
        if leaf.endswith("_eeg.vhdr") and "/eeg/" in key:
            rid = leaf.removesuffix("_eeg.vhdr")
            if not SLEEP.fullmatch(rid) or targets(rid)["rawheader"] != key:
                continue
        elif "_task-rest_" in leaf and leaf.endswith("_bold.nii.gz"):
            rid = leaf.removesuffix("_bold.nii.gz")
            if not AWAKE.fullmatch(rid) or targets(rid)["awake"] != key:
                continue
        else:
            continue
        names[run_hash(rid)] = rid
    grouped = {}
    for w in plan()["windows"]:
        rid = names.get(w["run_key_hash"])
        require(rid and SLEEP.fullmatch(rid), "Selected EEG header missing for " + w["code"])
        who, night = rid.split("_")[:2]
        require(grouped.setdefault(w["person"], who) == who, "Person mismatch")
        paths = targets(rid)
        v = {**w, "run_id": rid}
        if "control" in w:
            rest = names.get(w["control_key_hash"])
            require(
                rest and AWAKE.fullmatch(rest) and rest.startswith(who + "_") and "_task-rest_" in rest,
                "Missing paired rest recording for " + w["code"],
            )
            paths["rest"] = targets(rest)["awake"]
            v["awake"] = rest
        if "sleep" in w:
            paths["phase"] = f"{who}/{night}/func-complex/{rid}_bold.nii.gz"
            paths["magnitude_prefix"] = f"{who}/{night}/func/{rid}_bold.nii.gz"
        require(set(w["files"]) == set(paths), "Unrecognized file class")
        yield v, paths
    require(len(grouped) == len(set(grouped.values())) == 14, "Unexpected person count")


@dataclass(frozen=True)
class Item:
    label: str
    url: str
    key: str
    size: int
    sha: str
    kind: str


def objects(pairs, idx=None):
    items = []
    for v, paths in pairs:
        for kind, key in paths.items():
            meta = v["files"][kind]
            prefix = kind == "magnitude_prefix"
            if idx is not None:
                require(
                    key in idx and (prefix or idx[key] == meta), "Object disagrees with public archive"
                )
            rel = "data/" + key + (".first8192" if prefix else "")
            items.append(
                Item(v["code"] + "/" + kind, ORIGIN + key, rel, meta["bytes"], meta["sha256"], kind)
            )
    for t in plan()["templates"]:
        require(t["url"].startswith(TEMPLATE_ROOT), "Wrong template pin")
        leaf = t["url"].rsplit("/", 1)[-1]
        items.append(Item(leaf, t["url"], "template/" + leaf, t["bytes"], t["sha256"], "template"))
    require(len(items) == len(set(o.key for o in items)) == 230, "Inventory mismatch")
    require(
        sum(o.kind == "phase" for o in items) == 3 and sum(o.kind == "rest" for o in items) == 12,
        "Unexpected scan count",
    )
    return items


def verify(path, item):
    if not path.is_file() or path.stat().st_size != item.size or digest(path) != item.sha:
        raise ValueError(f"Missing or mismatched input {item.label}. Check the release and download.")


def stage(cache, items, jobs=2, dataset=None, templates=None, online=False):
    require(not (dataset and online), "Choose fetch or import")
    cache.mkdir(parents=True, exist_ok=True)
    missing = [o for o in items if not checked_path(cache, o.key).exists()]
    if online or dataset:
        require(
            shutil.disk_usage(cache).free > sum(o.size for o in missing) + 1_000_000_000,
            "Insufficient disk for inputs",
        )

    def one(obj):
        dest = checked_path(cache, obj.key)
        if dest.exists() or (not online and not dataset):
            verify(dest, obj)
            return
        dest.parent.mkdir(exist_ok=True, parents=True)
        with tempfile.TemporaryDirectory(dir=cache) as td:
            tmp = Path(td) / "part"
            prefix = obj.kind == "magnitude_prefix"
            if online:
                download(obj.url, tmp, obj.size, prefix)
            else:
                root = templates if obj.kind == "template" else dataset
                name = obj.key.split("/", 1)[1]
                src = root / name
                if prefix and not src.is_file():
                    src = root / name.removesuffix(".first8192")
                require(
                    src.is_file() and src.resolve().is_relative_to(root), "Materialize " + obj.label
                )
                if prefix:
                    with src.open("rb") as f:
                        tmp.write_bytes(f.read(8192))
                else:
                    require(
                        src.stat().st_size == obj.size, "Wrong size or annex pointer for " + obj.label
                    )
                    shutil.copyfile(src, tmp)
            verify(tmp, obj)
            require(not dest.exists(), "Concurrent writer")
            tmp.replace(dest)

    with ThreadPoolExecutor(max_workers=jobs) as pool:
        for i, _ in enumerate(pool.map(one, items), 1):
            if i % 20 == 0 or i == len(items):
                print(f"Verified {i}/{len(items)} objects", flush=True)


def inventory(cache, check=True):
    pairs = list(resolve(local_keys(cache / "data")))
    items = objects(pairs)
    if check:
        stage(cache, items)
    return pairs, items


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="cmd", required=True)
    for op in ("fetch", "import-data", "verify"):
        p = sub.add_parser(op)
        p.add_argument("--cache", required=True, type=outside)
        if op == "import-data":
            p.add_argument("--dataset", type=outside, required=True)
            templates = p.add_mutually_exclusive_group(required=True)
            templates.add_argument("--templates", type=outside)
            templates.add_argument(
                "--fetch-templates",
                action="store_true",
                help="Fetch just the four pinned template files (8 MB)",
            )
        elif op == "fetch":
            p.add_argument("--jobs", type=int, choices=(1, 2, 3, 4), default=2)
    a = parser.parse_args()
    plan()
    if a.cmd == "fetch":
        a.cache.mkdir(parents=True, exist_ok=True)
        idx = release_index(a.cache, True)
        items = objects(list(resolve(idx)), idx)
        stage(a.cache, items, a.jobs, online=True)
    elif a.cmd == "import-data":
        for src in filter(None, (a.dataset, a.templates)):
            require(
                not a.cache.is_relative_to(src) and not src.is_relative_to(a.cache),
                "Use separate directories",
            )
        items = objects(list(resolve(local_keys(a.dataset))))
        if a.fetch_templates:
            stage(a.cache, [item for item in items if item.kind == "template"], online=True)
        stage(a.cache, items, dataset=a.dataset, templates=a.templates)
    else:
        _, items = inventory(a.cache)
    print(f"{len(items)} public inputs, {sum(o.size for o in items):,} bytes. All checks passed.")


if __name__ == "__main__":
    main()
