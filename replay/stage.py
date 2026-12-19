"""Selected definitions from the parent study, direct/stage.py."""

from base import *
from engine import read_images, analyze, report
from predict import eeg
from filters import score as score_sparse
from folded import geometry


def geometry_from(cache):
    return geometry(cache, (20484, 768, "flat"))


def one(cache, prep, r, path, folder, a):
    if "awake" in r:
        n = total = 100
        start = 0
    else:
        m = approved(r["run_id"])
        n = N
        start = m["start"]
        total = m["volumes"]
        check(path.name == m["key"].split("/")[-1] and path.stat().st_size == m["bytes"], "target file")
    seq = eeg(cache, r, n)
    image = read_images(path, start, n, total)
    stat, quality = analyze(image, seq, cache, prep)
    effects, lag, cv, diag = report(stat, seq)
    sparse, shift = score_sparse(cache, r, image, a)
    del image
    additions = {name: np.asarray(x) for name, x in shift.items()}
    base = folder / short(r)
    np.savez_compressed(base.with_suffix(".npz"), **stat, **additions, swap=seq["perm"])

    def attach(v):
        return [dict(**ids(r), **row) for row in v]

    log = dict(
        input=ids(r),
        quality=dict(**ids(r), **quality, **diag),
        effects=attach(effects),
        shifts=attach(lag),
        crossfit=attach(cv),
        sparse=sparse,
    )
    save(base.with_suffix(".json"), log)
    # The real analysis is run without inspecting intermediate outcomes.
    print("Scored", r["code"], flush=True)


def collect(folder, out, runs):
    out.mkdir(exist_ok=True, parents=True)
    analyses = [read((folder / short(r)).with_suffix(".json")) for r in runs]
    for r, b in zip(runs, analyses):
        check(b["input"] == ids(r), "stale analysis")
    combined = {}
    for name in ("quality", "effects", "shifts", "crossfit", "sparse"):
        values = (
            [q[name] for q in analyses]
            if name == "quality"
            else [row for q in analyses for row in q[name]]
        )
        combined[name] = values
        csv_out(out / (name + ".csv"), values)
    archive = {}
    for r in runs:
        with np.load((folder / short(r)).with_suffix(".npz"), allow_pickle=False) as q:
            for k in q.files:
                archive["w" + short(r) + "_" + k] = q[k]
    np.savez_compressed(out / "sufficient.npz", **archive)
    summaries(combined, runs, out)


def single(rows, **key):
    vals = [r for r in rows if all(r[k] == v for k, v in key.items())]
    check(len(vals) == 1, "one expected")
    return vals[0]


def summarize_people(rows):
    # The *same* run weights are used for estimates and shift surrogates.
    order = list(dict.fromkeys(r["person"] for r in rows))
    stats = []
    for p in order:
        v = [r for r in rows if r["person"] == p]
        keys = [k for k in v[0] if k not in ("run_id", "person", "source")]
        stats.append(
            dict(person=p, windows=len(v), **{k: float(np.mean([r[k] for r in v])) for k in keys})
        )
    final = {
        k: float(np.mean([q[k] for q in stats])) for k in stats[0] if k not in ("windows", "person")
    }
    return stats, final


def summaries(c, runs, out):
    people = {r["person"] for r in runs}

    def get(r, m="F", level="adjusted", nuis="D"):
        return single(c["effects"], run_id=r["run_id"], level=level, model=m, partial=nuis)

    metrics = []
    predictions = []
    draws = 50000
    rng = np.random.default_rng(233147)
    random = []
    for r in runs:
        rid = r["run_id"]
        rows = [v for v in c["shifts"] if v["run_id"] == rid]
        lag = lambda name: single(rows, name=name)["beta"]
        main = get(r)
        q = single(c["quality"], run_id=rid)
        p = dict(
            **ids(r),
            front=main["beta"],
            front_base=get(r, "F", "base", "none")["beta"],
            front_nuisance=get(r, "F", "adjusted", "none")["beta"],
            front_strict=get(r, "F", "strict")["beta"],
            front_both=get(r, "F", "adjusted", "DZ")["beta"],
            front_angle=main["raw_angle"],
            logmag=main["log_magnitude"],
            added=main["plus06_recovered"],
            negative_added=main["minus06_recovered"],
            alternative_added=main["deep06_recovered"],
            motion_added=main["motion_recovered"],
            cycle=lag("cycle"),
            parity=lag("parity"),
            volume=lag("volume"),
            negative=q["negative"],
            positive=q["positive"],
            dist=get(r, "Z")["beta"],
            axis_X=get(r, "X", "adjusted", "DYZ")["beta"],
            axis_Y=get(r, "Y", "adjusted", "DXZ")["beta"],
            axis_Z=get(r, "Z", "adjusted", "DXY")["beta"],
            dist_A=get(r, "A")["beta"],
            dist_B=get(r, "B")["beta"],
            folded=single(c["sparse"], run_id=rid, filter="ordinary")["beta"],
            bounded=single(c["sparse"], run_id=rid, filter="bounded")["beta"],
        )
        for label in ("F", "Z", "cycle_F"):
            v = [w for w in c["crossfit"] if w["run_id"] == rid and w["model"] == label]
            denom = sum(x["base_sse"] for x in v)
            fixed = lambda val: (
                1.0e6 * sum(2 * val * x["held_cross"] - val**2 * x["held_energy"] for x in v) / denom
            )
            data = [a for a in runs if a["person"] != r["person"]]
            own = lambda row: lag_from(c, row) if label == "cycle_F" else get(row, label)["beta"]
            j = float(
                np.mean(
                    [
                        np.mean([own(w) for w in data if w["person"] == h])
                        for h in sorted(people - {r["person"]})
                    ]
                )
            )
            pred = dict(
                **ids(r),
                model=label,
                training_beta_other_people=j,
                cv_ppm=1.0e6 * sum(x["reduction"] for x in v) / denom,
                plus06_ppm=fixed(0.6),
                minus06_ppm=fixed(-0.6),
                other_ppm=fixed(j),
            )
            predictions.append(pred)
            for key in ("cv_ppm", "plus06_ppm", "minus06_ppm", "other_ppm"):
                p[label + "_" + key] = pred[key]
        metrics.append(p)
        z = np.array([x["beta"] for x in rows if x["name"].startswith("roll")])[6:-5]
        random.append(rng.choice(z, size=draws))
    stats, final = summarize_people(metrics)
    # Window-specific offsets are independent in this diagnostic only. The
    # resulting envelope is not a population CI or a cross-person test.
    samples = np.mean(
        [
            np.mean([a for r, a in zip(runs, random) if r["person"] == person], axis=0)
            for person in sorted(people)
        ],
        axis=0,
    )
    null = dict(
        draws=draws,
        sd=float(samples.std()),
        median=float(np.median(samples)),
        low=float(np.quantile(samples, 0.025)),
        high=float(np.quantile(samples, 0.975)),
        abs_tail=float((np.sum(abs(samples) >= abs(final["front"])) + 1) / (draws + 1)),
    )
    csv_out(out / "windows.csv", metrics)
    csv_out(out / "people.csv", stats)
    csv_out(out / "prediction.csv", predictions)
    save(
        out / "summary.json",
        dict(
            n_people=len(stats),
            windows=len(metrics),
            setting="awake controls" if "awake" in runs[0] else "exploratory sleep subset",
            equal_person_mean=final,
            shifts=null,
            caution="Diagnostic offsets, not inferential p values. Acquisition sign uncalibrated.",
        ),
    )
    return final


def lag_from(c, row):
    return single(c["shifts"], run_id=row["run_id"], name="cycle")["beta"]
