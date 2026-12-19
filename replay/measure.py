"""Run the frozen measurements, then construct the compact public tables from the new run."""

from pathlib import Path
import csv
import tempfile
import numpy as np

import base
from catalogue import require, checked_path, verify
from sources import save, read


def calculate(recordings, build, prep, output, pairs, items):
    # The caller has verified the complete public inventory and bound the frozen code.
    import stage, distributed, review, decision

    permitted = {}
    objects = {obj.key: obj for obj in items}
    for v, paths in pairs:
        if "phase" in paths:
            require(paths["phase"] == base.approved(v["run_id"])["key"], "Unexpected target")
            rid, kind = v["run_id"], "phase"
        elif "rest" in paths:
            rid, kind = v["awake"], "rest"
        else:
            continue
        obj = objects["data/" + paths[kind]]
        require(obj.kind == kind, "Object type")
        path = checked_path(recordings, obj.key)
        verify(path, obj)
        permitted[rid] = path
    require(len(permitted) == 15, "Expected 12 rest plus three selected sleep scans")

    def lookup(row):
        return permitted[row.get("awake", row["run_id"])]

    geometry = stage.geometry_from(build)
    for task, group in [("results", base.selected()), ("controls", base.controls())]:
        awake = task == "controls"
        dest = output / task
        require(not dest.exists(), "Refusing to overwrite results")
        with tempfile.TemporaryDirectory(dir=build) as td:
            for r in group:
                stage.one(build, prep, r, lookup(r), Path(td), geometry)
            stage.collect(Path(td), dest, group)
        # The frozen script prints original run names. Keep those logs with the private build only.
        from contextlib import redirect_stdout

        with (dest / "details.log").open("x", encoding="utf8") as log, redirect_stdout(log):
            distributed.main(build, prep, dest, group, lookup)
        review.raw_check(build, prep, dest, lookup, awake)
        save(dest / "decision.json", decision.evaluate(dest, awake))
        review.offline(dest, awake)
        decision.verify_rechecks(dest)
        print(f"Checked {task} against a second fit from normalized complex samples.", flush=True)


def compact(raw, dest):
    """Generate ALL numerical inputs used downstream. Historical receipts cannot be recreated."""
    dest.mkdir(parents=True, exist_ok=False)
    mini = {}
    for task, group in [("results", base.selected()), ("controls", base.controls())]:
        sleep = task == "results"
        labels = ["S1a", "S1b", "S2"] if sleep else [f"R{i + 1:02d}" for i in range(12)]
        rename = {r["run_id"]: code for r, code in zip(group, labels, strict=True)}
        t = base.Tables(raw / task)
        require([r["run_id"] for r in t("windows")] == list(rename), "Unexpected row order")
        with np.load(raw / task / "sufficient.npz", allow_pickle=False) as arc:
            for r, label in zip(group, labels, strict=True):
                tag = "w" + base.short(r) + "_"
                keys = ("G", "cross", "power", "folds", "lag") if sleep else ("G", "cross", "power")
                for name in keys:
                    mini[label + "_" + name] = arc[tag + name]
        files = (
            "windows",
            "effects",
            "distributed_shifts",
            "shifts",
            "crossfit",
            "prediction",
            "quality",
            "sparse",
        )
        for name in files if sleep else ("effects",):
            rows = []
            for row in t(name):
                if not sleep and (
                    row["model"] not in ("F", "Z") or row["partial"] != "D" or row["level"] == "base"
                ):
                    continue
                cols = {k: v for k, v in row.items() if k not in ("run_id", "person", "source")}
                rows.append(dict(window=rename[row["run_id"]], **cols))
            path = dest / (("sleep_" if sleep else "awake_") + name + ".csv")
            with path.open("x", encoding="utf8", newline="") as f:
                wr = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
                wr.writeheader()
                wr.writerows(rows)
    np.savez_compressed(dest / "statistics.npz", **mini)
    save(
        dest / "source_record.json",
        {
            "original_decision": read(raw / "results" / "decision.json"),
            "original_equal_person_mean": read(raw / "results" / "summary.json")["equal_person_mean"],
            "note": "Calculated anew. Historical acquisition timestamps and checksums belong to the earlier run.",
        },
    )


def regenerate(output):
    import direct_check as direct
    import direction_check as orient

    direct.SRC = output / "inputs"
    tables = direct.tables()
    tables.update(orient.tables())
    require(len(tables) == 12, "Measurement tables")
    direct.write_or_verify(tables, output / "measured")
    # Figure generation normally reads the compact CSVs from the release.
    import figure

    figure.ROOT = output
    (output / "results.svg").write_text(figure.render(), encoding="utf8", newline="\n")
    return tables
