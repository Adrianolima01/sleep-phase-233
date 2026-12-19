"""Rebuild the 26 EEG designs, motion/physiology regressors and audit the slice clock."""

import gzip
import shutil
import numpy as np
import nibabel as nib

from audit import contents
from biopac import fetch_one
from catalogue import require
from clock_check import events, header, scores, boundaries
from sources import save, get, csv_out
from signals import make_eeg, nuisance, OFFSET
from select_eeg import window, sample, FS
from model import sensors


def schedule(cache, v, paths, idx, layouts):
    """Resolve frame 0 from raw R128, reselect stable NREM and audit corrected-EEG markers."""
    rid = v["run_id"]

    def local(kind):
        return get(cache / "data", idx, rid, kind)

    raw = header(local("rawheader"))
    corr = header(local("header"))
    rr = events(local("rawmarkers"))
    cc = events(local("markers"))
    require(raw["names"] == corr["names"] and len(raw["names"]) == 65, "Channel mismatch")
    require(
        float(raw["common"]["SamplingInterval"]) == 200
        and float(corr["common"]["SamplingInterval"]) == 4000,
        "Unexpected EEG clock",
    )
    require(
        rr["date"] is not None and rr["date"] == cc["date"] and len(cc["segments"]) == 1,
        "Unaligned EEG clocks",
    )
    require(not len(rr["sync_off"]) and not len(cc["sync_off"]), "Sync flag")
    rt = (rr["r128"] - 1) / 5000
    ct = (cc["r128"] - 1) / FS
    require(len(rt) == len(ct) and len(rt) - v["volumes"] in range(3), "Marker count")
    for t in (rt, ct):
        np.testing.assert_allclose(np.diff(t), 3.0, atol=1.0e-8, rtol=0)
    max_diff = 1000 * np.max(abs(ct - rt))
    require(max_diff <= 4.01, "Trigger displacement")
    motion = np.loadtxt(local("motion"))
    require(motion.shape == (v["volumes"], 6) and np.isfinite(motion).all(), "Motion table")
    _, _, frac = scores(local("score"))
    onset = 1000 * (rt[0] - boundaries(frac)[0] - 30)
    require(abs(onset) < 50, "Scoring onset")
    montage = "/".join(corr["names"][i] for i in (8, 9, 19, 28, 29))
    layouts.setdefault(
        montage + "_" + corr["coords_hash"][:10], dict(names=corr["names"], coords=corr["coords"])
    )
    who, night = rid.split("_")[:2]
    row = window(
        cache,
        idx,
        dict(
            run_id=rid,
            person=who,
            night=night,
            raw_start_s=rt[0],
            volumes=v["volumes"],
            montage=montage,
            corr_bytes=v["files"]["signal"]["bytes"],
        ),
    )
    row.update(group=v["group"], code=v["code"])
    require(
        row["tr_first"] == v["start"]
        and row["tr_count"] == 200
        and row["tr_last_inclusive"] < v["volumes"],
        "Reselected sleep frames differ",
    )
    clock = dict(
        design=v["code"],
        first=v["start"],
        count=200,
        markers=len(rt),
        extra_markers=len(rt) - v["volumes"],
        max_marker_error_ms=float(max_diff),
        score_onset_error_ms=float(onset),
        N2_both=row["N2_both"],
        N3_both=row["N3_both"],
        split_N2_N3=row["disagree_N2_N3"],
    )
    return row, clock


def geometry_audit(cache, v, paths):
    """Check the public magnitude prefix against the paired complex image and model coordinates."""
    from dense import voxels
    from sphere import STEP

    path = cache / "data" / paths["phase"]
    img = nib.load(path)
    with gzip.open(cache / "data" / (paths["magnitude_prefix"] + ".first8192"), "rb") as f:
        hdr = nib.Nifti1Header.from_fileobj(f, check=False)
    require(hdr.get_data_shape() == img.shape == (96, 72, 50, v["volumes"]), "Dimensions")
    require(hdr.get_dim_info()[2] == 2 and int(hdr["slice_code"]) == 5, "Slice order")
    require(hdr.get_xyzt_units() == ("mm", "sec"), "Header units")
    expected = np.r_[1:50:2, 0:50:2]
    times = np.array(hdr.get_slice_times())
    np.testing.assert_array_equal(times.argsort(), expected)
    np.testing.assert_allclose(times, OFFSET, rtol=0, atol=1.0e-7)
    np.testing.assert_allclose(hdr.get_zooms(), [2.5, 2.5, 2.4, 3.0], rtol=0, atol=1.0e-6)
    for affine in [hdr.get_best_affine(), img.affine]:
        require("".join(nib.aff2axcodes(affine)) == "PLS", "Native axis orientation")
    # Affine axes need not be aligned with the scanner field. Compare nominal index signs separately.
    for k in (0, 24, 49):
        i, j, p = voxels(k)
        q = np.stack([i, j, np.full(len(i), k)], axis=1) - (np.array(img.shape[:3]) - 1) / 2
        np.testing.assert_allclose(p, q[:, [1, 0, 2]] * [-1.0, -1.0, 1.0] * STEP, atol=1.0e-12)

    def tilt(a):
        vector = a[:3, 2]
        return float(np.degrees(np.arccos(np.clip(vector[2] / np.linalg.norm(vector), -1, 1))))

    return dict(
        window=v["sleep"],
        code=int(hdr["slice_code"]),
        tr_s=float(hdr.get_zooms()[3]),
        slice_ms=float(1000.0 * float(hdr["slice_duration"])),
        orientation="PLS",
        magnitude_affine_tilt_deg=tilt(hdr.get_best_affine()),
        complex_affine_tilt_deg=tilt(img.affine),
        affine_max_abs_diff_mm=float(np.max(abs(img.affine - hdr.get_best_affine()))),
        complex_slice_code=int(img.header["slice_code"]),
    )


def prepare(recordings, build, ref, pairs):
    idx = {k: v["files"][role] for v, paths in pairs for role, k in paths.items()}
    for p in ("template", "processed"):
        (build / p).mkdir(exist_ok=False, parents=True)
    for p in ("standard_bem.mat", "standard_1005.elc", "cortex_20484.surf.gii", "cortex_5124.surf.gii"):
        shutil.copyfile(recordings / "template" / p, build / "template" / p)
    layouts, rows, clocks, grids = {}, [], [], []
    for v, paths in pairs:
        r, c = schedule(recordings, v, paths, idx, layouts)
        rows.append(r)
        clocks.append(c)
        if "sleep" in v:
            grids.append(geometry_audit(recordings, v, paths))
    save(ref / "montages.json", layouts)
    require(len(layouts) == 2 and len(sensors(ref)[0]) == 56, "Unexpected sensor geometry")
    save(ref / "selection.json", rows[:-3])
    save(ref / "extension.json", rows[-3:])
    csv_out(build.parent / "geometry.csv", grids)
    for r, c, (v, _) in zip(rows, clocks, pairs, strict=True):
        eeg_path = sample(build, idx, r, recordings)
        bio_path = fetch_one(build, idx, r, recordings)
        require(
            {"signal": contents(eeg_path), "physio": contents(bio_path)} == v["excerpt_digests"],
            "Excerpt contents changed for " + v["code"],
        )
        y = make_eeg(build, r, ref)
        pose, z, diag = nuisance(build, idx, r, recordings)
        require(z.shape == (50, 26, 200) and diag["verified_clock"], "Physiology missing or ambiguous")
        require(np.isfinite(z).all() and np.isfinite(y["levels"]).all(), "Invalid regressors")
        c.update(
            held_physio_median_abs_ms=diag["median_late_ms"],
            held_physio_max_abs_ms=diag["max_late_ms"],
            physiology_regressors=diag["phys_columns"],
        )
        dest = build / "processed" / r["run_id"]
        np.savez(
            dest.with_suffix(".npz"),
            levels=y["levels"],
            cv=y["cv"],
            frontal=y["frontal"],
            waves=y["waves"],
        )
        np.savez(dest.with_suffix(".nuisance.npz"), pose=pose, z=z)
        print("Rebuilt EEG and physiology", v["code"], flush=True)
    csv_out(build.parent / "clock.csv", clocks)
