"""Selected definitions from the parent study, signals.py."""

from __future__ import annotations
import numpy as np
from scipy import signal
from sources import get
from clock_check import events
from model import sensors
from sphere import TE
from select_eeg import NTR, FS

ORDER = np.r_[1:50:2, 0:50:2]

OFFSET = np.argsort(ORDER) * 0.060


def clip(cache, r, results):
    with np.load(cache / "clips" / (r["run_id"] + ".npz"), allow_pickle=False) as z:
        if str(z["source_hash"]) != r["signal_sha256"]:
            raise ValueError("incorrect source hash")
        names, coords = sensors(results)
        sel = [list(z["names"]).index(n) for n in names]
        x = z["signal"]
        start = float(r["start_s"]) - int(z["lo"]) / FS
    if start < 14.99 or x.shape[1] / FS - start < 614.99 or not np.isfinite(x).all():
        raise ValueError("data boundaries")
    return x[sel].astype(float), start, names


def fir(data, band, fs=FS):
    """Fixed symmetric 12 s Hamming-windowed sinc, 6 s support per side."""
    kernel = signal.firwin(int(12 * fs) + 1, band, pass_zero=False, window="hamming", fs=fs)
    # Subtract per-channel offset. The correction for unequal FIR DC leakage
    # below makes the kernel insensitive to an arbitrary channel constant.
    kernel -= kernel.sum() / len(kernel)
    out = np.empty_like(data, dtype=float)
    for j in range(0, len(data), 8):
        x = data[j : j + 8]
        out[j : j + 8] = signal.fftconvolve(x, kernel[None, :], mode="same", axes=-1)
    return out


def slow_envelope(data, fs=FS):
    """Bergamo-inspired diagnostic; input is 0.3-45 Hz and average referenced."""
    if len(data) < 4:
        raise ValueError("four leads needed")
    y = np.partition(data, 3, axis=0)[1:4].mean(0)
    y -= y.mean()
    down = 1 + np.flatnonzero((y[:-1] >= 0) & (y[1:] < 0))
    up = 1 + np.flatnonzero((y[:-1] < 0) & (y[1:] >= 0))
    if not len(up) or not len(down):
        return np.empty((0, 4))
    down = down[down < up[-1]]
    up = up[np.searchsorted(up, down)]
    valid = ((up - down) >= 0.25 * fs) & ((up - down) <= 1 * fs)
    rows = []
    for a, b in zip(down[valid], up[valid]):
        i = int(a + np.argmin(y[a:b]))
        rows.append((a / fs, i / fs, (b - a) / fs, float(y[i])))
    return np.array(rows).reshape(-1, 4)


def integrate(y, ts, fs=FS, duration=TE):
    """Mean of the piecewise-linear waveform over [t,t+TE]. ts in seconds."""
    if duration <= 0:
        raise ValueError("duration")
    y = np.asarray(y, float)
    t = np.asarray(ts) * fs
    if np.any(t < -1e-9) or np.any(t + fs * duration > y.shape[-1] - 1 + 1e-9):
        raise ValueError("sampling out of bounds")
    y = y.reshape(-1, y.shape[-1])
    a, b = t.ravel(), (t + fs * duration).ravel()
    out = np.empty((len(y), len(a)))
    for j in range(0, len(y), 8):
        v = y[j : j + 8]
        cum = np.concatenate(
            [np.zeros((len(v), 1)), np.cumsum((v[:, 1:] + v[:, :-1]) * 0.5, axis=1)], axis=1
        )

        def at(u):
            i = np.clip(np.floor(u).astype(int), 0, y.shape[-1] - 2)
            frac = u - i
            return cum[:, i] + frac * v[:, i] + (0.5 * frac * frac) * (v[:, i + 1] - v[:, i])

        out[j : j + len(v)] = (at(b) - at(a)) / (fs * duration)
    return out.reshape((len(y),) + t.shape)


def sampling(start, offset=OFFSET, lag=0):
    return start + 3 * np.arange(NTR)[None, :] + np.asarray(offset)[:, None] + lag


def make_eeg(cache, r, results):
    raw, start, names = clip(cache, r, results)
    sl = slice(round(start * FS), round(start * FS) + 600 * FS)
    before = raw[:, sl]
    lo = fir(raw, (0.5, 2))
    centered = lo[:, sl] - lo[:, sl].mean(0)
    # Frame-level diagnostics, not model selection criteria.
    fr = [names.index(x) for x in ("F3", "Fz", "F4")]
    frontal = lo[fr].mean(0) - lo.mean(0)
    sd = np.std(centered, axis=1)
    lowhigh = np.flatnonzero((sd < 0.125 * np.median(sd)) | (sd > 6 * np.median(sd)))
    base = dict(
        run_id=r["run_id"],
        person=r["person"],
        group=r["group"],
        montage=r["montage"],
        n_channels=len(raw),
        min_slow_sd=float(sd.min()),
        max_slow_sd=float(sd.max()),
        median_slow_sd=float(np.median(sd)),
        frontal_slow_sd=float(np.std(frontal[sl])),
        channel_flags="|".join(names[k] for k in lowhigh),
        flagged_count=int(len(lowhigh)),
        peak_absolute_slow_uV=float(abs(centered).max()),
        high_excursion_fraction=float((np.max(abs(centered), axis=0) > 250).mean()),
    )
    f, P = signal.welch(before - before.mean(0), FS, nperseg=30 * FS, axis=-1)
    band = (f >= 0.5) & (f <= 2)
    power = P[:, band].sum(1)
    harmonics = band & (abs(f * 3 - np.round(f * 3)) < 1e-8)
    base["tr_bin_fraction"] = float(np.median(P[:, harmonics].sum(1) / np.maximum(power, 1e-22)))
    i = np.argmin(abs(f - 1 / 0.06))
    neighbor = np.mean(P[:, np.r_[i - 6 : i - 2, i + 3 : i + 7]], axis=1)
    base["gradient_bin_over_neighbor"] = float(np.median(P[:, i] / np.maximum(neighbor, 1e-22)))
    broad = fir(raw, (0.3, 45))[:, sl]
    broad -= broad.mean(0)
    waves = slow_envelope(broad)
    base["envelope_events"] = len(waves)
    base["envelope_median_trough_uV"] = float(np.median(waves[:, 3])) if len(waves) else None
    if (
        not np.all(np.isfinite(lo))
        or not np.isfinite(sd).all()
        or sd.max() > 1e5
        or not sd.min() > 1e-6
    ):
        base["review"] = True
    else:
        base["review"] = False
    del broad, centered, before, raw
    # Store EEG averages, not frames of observed MRI phase.
    levels = integrate(lo, sampling(start)).transpose(1, 0, 2)
    levels -= levels.mean(axis=1, keepdims=True)
    # Measured timing sensitivity of the design on the actual waveform.
    ref = np.diff(integrate(frontal, sampling(start))[0], axis=-1)
    scenarios = {
        "lag_minus_60ms": (OFFSET, -0.060),
        "lag_plus_60ms": (OFFSET, 0.060),
        "lag_plus_4ms": (OFFSET, 0.004),
        "lag_plus_30ms": (OFFSET, 0.030),
        "lag_plus_120ms": (OFFSET, 0.120),
        "reverse_z": (OFFSET[::-1], 0),
        "swap_parity": (np.argsort(np.r_[0:50:2, 1:50:2]) * 0.060, 0),
        "volume_only": (np.zeros(50), 0),
        "sequential": (np.arange(50) * 0.060, 0),
        "lag_plus_TR": (OFFSET, 3.0),
    }
    timing = []
    for what, (off, lag) in scenarios.items():
        alt = np.diff(integrate(frontal, sampling(start, off, lag))[0], axis=-1)
        x = alt - alt.mean(1, keepdims=True)
        y = ref - ref.mean(1, keepdims=True)
        timing.append(
            dict(
                run_id=r["run_id"],
                group=r["group"],
                person=r["person"],
                scenario=what,
                signed_cosine=cosine(x, y),
                transfer=gain(x, y),
                opposite_fraction=float(np.mean(x * y < 0)),
            )
        )
    return dict(
        levels=levels,
        cv=lo[:, sl][:, ::25],
        diagnostics=base,
        timing=timing,
        waves=waves,
        frontal=frontal[sl],
    )


def gain(x, y):
    a = np.sum(x * x)
    if not a > 0:
        raise ValueError("zero prediction")
    return float(np.sum(x * y) / a)


def cosine(x, y):
    a = np.sqrt(np.sum(x * x) * np.sum(y * y))
    if not a > 0:
        raise ValueError("degenerate cosine")
    return float(np.sum(x * y) / a)


def trigger_edges(series, hz):
    # A TTL candidate must have clear separation and a 3 s pulse train.
    x = np.asarray(series)
    lo, hi = np.percentile(x, [0.01, 99.99])
    if hi - lo < 0.25:
        return np.array([], int)
    crossing = 1 + np.flatnonzero((x[:-1] <= (hi + lo) * 0.5) & (x[1:] > (hi + lo) * 0.5))
    if len(crossing) > 1 and np.any(np.diff(crossing) < 0.4 * hz):
        # Treat sub-400 ms double crossings as a single pulse.
        crossing = crossing[np.r_[True, np.diff(crossing) > 0.4 * hz]]
    return crossing


def sync(pulse, markers, hz):
    """Use the first 40 percent only. The rest evaluate the affine clock."""
    if len(pulse) != len(markers) or len(pulse) < 20 or np.max(abs(np.diff(pulse) / hz - 3)) > 0.025:
        raise ValueError(f"pulse check: {len(pulse)} vs {len(markers)}")
    n = int(0.4 * len(pulse))
    if np.max(abs(np.diff(markers) - 3)) > 1e-6:
        raise ValueError("irregular R128")
    slope, intercept = np.polyfit(pulse[:n] / hz, markers[:n], 1)
    if abs(slope - 1) > 0.001:
        raise ValueError("clock rate")
    error_ms = 1000 * (pulse[n:] / hz * slope + intercept - markers[n:])
    return float(slope), float(intercept), error_ms


def nuisance(cache, index, r, recordings):
    """Return frame-level nuisance designs with a slice axis, plus clock diagnostics."""
    rid = r["run_id"]
    rr = events(get(recordings / "data", index, rid, "rawmarkers"))
    ce = events(get(recordings / "data", index, rid, "markers"))
    raw = (rr["r128"] - 1) / 5000
    tt = sampling(r["start_s"]) + TE / 2
    mid = raw[r["tr_first"]]
    if abs(mid - r["start_s"]) > 1e-5:
        raise ValueError("time origin")
    motion = np.loadtxt(get(recordings / "data", index, rid, "motion"))
    pos = motion[r["tr_first"] : r["tr_first"] + NTR]
    if pos.shape != (NTR, 6):
        raise ValueError("motion shape")
    # Retain pose and its first derivative relative to the actual prior frame.
    start = r["tr_first"]
    prev = motion[max(0, start - 1)]
    delta = np.diff(pos, axis=0, prepend=prev[None, :])
    pose = np.broadcast_to(np.c_[pos, delta].T[None, :, :], (50, 12, NTR))
    diag = dict(
        run_id=rid,
        person=r["person"],
        group=r["group"],
        n_raw_pulses=len(raw),
        median_pose_step=float(np.median(np.linalg.norm(delta, axis=1))),
        high_pose_step_frac=float(np.mean(np.linalg.norm(delta, axis=1) > 0.3)),
    )
    phys = []
    # Corrected EEG pulse markers are a separate check on the pulse oximeter.
    beats = (ce["pulse"] - 1) / FS
    b = beats[(beats > tt.min() - 3) & (beats < tt.max() + 3)]
    diag["pulse_markers_in_window"] = len(b)
    if len(b) > 100 and b[0] < tt.min() and b[-1] > tt.max() and np.all(np.diff(b) > 0):
        phi = 2 * np.pi * np.interp(tt, b, np.arange(len(b)))
        phys.extend([np.sin(phi), np.cos(phi), np.sin(2 * phi), np.cos(2 * phi)])
        diag["max_RR_s"] = float(np.max(np.diff(b)))
    path = cache / "biopac" / (rid + ".npz")
    if not path.exists():
        raise FileNotFoundError(path)
    z = np.load(path, allow_pickle=False)
    if str(z["source_hash"]) != r["physio_sha256"]:
        raise ValueError("mismatched source")
    hz = float(z["hz"])
    diag["rate_stated"] = bool(z["rate_stated"]) if "rate_stated" in z.files else len(z["comments"]) > 0
    valid = []
    for key in ("MRTRIGGER", "ANALOG"):
        if key in z.files:
            edges = trigger_edges(z[key], hz)
            diag[key + "_rising"] = len(edges)
            try:
                rate, offset, error = sync(edges, raw, hz)
                valid.append((key, rate, offset, error))
            except ValueError:
                pass
    diag["verified_clock"] = len(valid) == 1
    if len(valid) == 1:
        key, rate, offset, error = valid[0]
        diag.update(
            source=key,
            biopac_hz=hz,
            ppm=(rate - 1) * 1e6,
            max_late_ms=float(abs(error).max()),
            median_late_ms=float(np.median(abs(error))),
            n_late=len(error),
            offset_s=offset,
        )
        for tag, band in (("RESPBELLOWS", (0.08, 0.5)), ("PULSEOX", (0.55, 2.0))):
            if tag not in z.files:
                continue
            # A fixed finite segment around the clip limits memory.
            times = (tt - offset) / rate
            lo = max(0, int((times.min() - 15) * hz))
            hi = int((times.max() + 15) * hz) + 1
            series = z[tag][lo:hi].astype(float)
            if hi > len(z[tag]) or not np.all(np.isfinite(series)) or series.std() < 1e-7:
                continue
            y = signal.resample_poly(series, 25, round(hz))
            y = signal.sosfiltfilt(signal.butter(3, band, btype="bandpass", fs=25, output="sos"), y)
            a = signal.hilbert(y)
            phase = np.unwrap(np.angle(a))
            xx = np.arange(len(y)) / 25 + lo / hz
            theta = np.interp(times, xx, phase)
            amplitude = np.interp(times, xx, abs(a))
            diag[tag + "_median_Hz"] = float(np.median(np.diff(phase)[250:-250]) * 25 / (2 * np.pi))
            diag[tag + "_amplitude"] = float(np.median(amplitude))
            phys.extend([np.sin(theta), np.cos(theta), np.sin(2 * theta), np.cos(2 * theta), amplitude])
    z.close()
    diag["phys_columns"] = len(phys)
    combined = np.concatenate([pose, np.stack(phys, axis=1)], axis=1) if phys else pose
    return pose, combined, diag
