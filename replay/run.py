"""Rebuild the research results from a staged dataset. Does not connect to the network."""

from pathlib import Path
import os
import argparse
import time

for name in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "NUMEXPR_NUM_THREADS"):
    os.environ[name] = "1"
if not __debug__:
    raise SystemExit("Enable Python assertions for the recording replay.")

import base
import catalogue
import compare
from sources import save, read, digest
from catalogue import require, outside

HERE = Path(__file__).resolve().parent


def check_prep(build, prep):
    """Report platform-dependent byte identity separately from numerical agreement."""
    expected = read(HERE / "intermediate_hashes.json")
    changed = []
    for name, sha in expected.items():
        file = build / name
        if name == "fields.json":
            file = prep / name
        elif name.startswith("processed/"):
            for row in base.selected():
                if row["code"] in name:
                    file = build / name.replace(row["code"], row["run_id"])
        if digest(file) != sha:
            changed.append(name)
    result = dict(total=len(expected), byte_identical=len(expected) - len(changed), different=changed)
    print("Frozen intermediate hashes", result["byte_identical"], "/", result["total"], flush=True)
    return result


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--cache", type=outside, required=True)
    parser.add_argument(
        "--out", type=outside, required=True, help="New directory outside the repository and cache"
    )
    parser.add_argument(
        "--jobs", type=int, choices=(1, 2, 3, 4), default=2, help="Parallel slices in the dense model"
    )
    parser.add_argument(
        "--step", choices=("all", "prepare", "measure", "supplement", "audit", "compare"), default="all"
    )
    a = parser.parse_args()
    start = time.monotonic()
    out, cache = a.out, a.cache
    require(
        not out.is_relative_to(cache) and not cache.is_relative_to(out),
        "Keep inputs and output separate",
    )
    if a.step in ("all", "prepare"):
        require(not out.exists(), "Choose a fresh output directory")
    else:
        require(out.is_dir() and (out / "prepared.json").is_file(), "Run prepare first")
    print("Checking all pinned inputs", flush=True)
    pairs, items = catalogue.inventory(cache)
    out.mkdir(parents=True, exist_ok=True)
    build = out / "build"
    ref, prep = build / "ref", build / "fields"
    base.bind(ref, pairs)

    if a.step in ("all", "prepare"):
        import preprocess
        import geometry_build

        preprocess.prepare(cache, build, ref, pairs)
        geometry_build.prepare(build, ref, prep, a.jobs)
        save(out / "prepared.json", check_prep(build, prep))
    else:
        require(
            read(out / "prepared.json") == check_prep(build, prep), "Different preprocessing inputs"
        )
        from predict import verify_geometry

        verify_geometry(build, prep)

    if a.step in ("all", "measure"):
        import measure

        raw = build / "fits"
        measure.calculate(cache, build, prep, raw, pairs, items)
        measure.compact(raw, out / "inputs")
        measure.regenerate(out)

    if a.step in ("all", "supplement"):
        from provenance.source_check import compute

        compute(ref, build, out / "source")

    if a.step in ("all", "audit"):
        import diagnostics

        diagnostics.calculate(cache, out, pairs)

    if a.step in ("all", "compare"):
        results = compare.verify_output(out, extra=True)
        elapsed = round(time.monotonic() - start, 1)
        save(
            out / "replay_receipt.json",
            dict(
                environment=compare.environment(),
                entry=a.step,
                elapsed_seconds_this_command=elapsed,
                public_inputs=len(items),
                input_bytes=sum(q.size for q in items),
                selection_sha256=catalogue.PLAN_SHA,
                historical_intermediates=read(out / "prepared.json"),
                comparisons=results,
                scope="Reanalysis of the same selected public files. This receipt is a local computation record.",
            ),
        )
        print("Recording replay verified. See replay_receipt.json.", flush=True)


if __name__ == "__main__":
    main()
