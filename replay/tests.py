"""Offline tests with synthetic signals and local fixtures. Never download or open an MRI recording."""

from pathlib import Path
import hashlib
import os
import sys
import tempfile
import unittest
from unittest.mock import patch

for var in ("OPENBLAS_NUM_THREADS", "OMP_NUM_THREADS", "MKL_NUM_THREADS"):
    os.environ[var] = "1"

import numpy as np
import nibabel as nib

import base
import catalogue as cat
from compare import same_csv, arrays
from signals import OFFSET, integrate
from select_eeg import contiguous
from clock_check import stable_times
from sources import targets
from triggers import waveform

sys.path[:0] = [str(base.ROOT / "provenance" / "frozen")]
import diagnostics as alt
from engine import fold_operators
from dense import voxels
from sphere import STEP


class InputBoundary(unittest.TestCase):
    def test_selection(self):
        windows = cat.plan()["windows"]
        self.assertEqual([w["sleep"] for w in windows if "phase" in w["files"]], ["S1a", "S1b", "S2"])
        self.assertEqual([w["start"] for w in windows[-3:]], [74, 321, 197])
        self.assertEqual([w["person"] for w in windows[-3:]], ["P13", "P13", "P14"])
        self.assertEqual(len({w["person"] for w in windows[:-3]}), 12)
        self.assertEqual(sum(len(w["files"]) for w in windows), 226)

    def test_changed_window(self):
        modified = cat.PLAN.read_text(encoding="utf8").replace('"start": 74,', '"start": 75,')
        self.assertNotEqual(modified, cat.PLAN.read_text(encoding="utf8"))
        with tempfile.TemporaryDirectory() as td:
            f = Path(td) / "altered.json"
            f.write_text(modified, encoding="utf8")
            with patch.object(cat, "PLAN", f), self.assertRaisesRegex(ValueError, "Selection changed"):
                cat.plan()

    def test_forbidden_input(self):
        with self.assertRaises(ValueError):
            base.approved("unlisted")
        with self.assertRaises(ValueError):
            targets("../relative")
        with self.assertRaises(ValueError):
            cat.outside(base.ROOT / "cache")
        with self.assertRaises(ValueError):
            cat.checked_path(base.ROOT, "../outside")
        with self.assertRaises(ValueError):
            list(cat.resolve([]))

    def test_changed_contents(self):
        with tempfile.TemporaryDirectory() as td:
            p = Path(td) / "input"
            p.write_bytes(b"same length")
            item = cat.Item(
                "test",
                "unused",
                "input",
                p.stat().st_size,
                hashlib.sha256(p.read_bytes()).hexdigest(),
                "mock",
            )
            cat.verify(p, item)
            p.write_bytes(b"fake length")
            with self.assertRaises(ValueError):
                cat.verify(p, item)

    def test_no_implicit_download(self):
        with tempfile.TemporaryDirectory() as td:
            item = cat.Item("test", "unused", "missing", 8, "irrelevant", "mock")
            with patch.object(cat, "download", side_effect=AssertionError("network request")):
                with self.assertRaises(ValueError):
                    cat.stage(Path(td), [item])
                with self.assertRaises(FileNotFoundError):
                    cat.release_index(Path(td))

    def test_local_magnitude_header(self):
        # A full local data copy has a .nii.gz, not the prefix file used by the staging cache.
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            src, cache = root / "dataset", root / "selected"
            src.mkdir()
            prefix = bytes(range(256)) * 32
            (src / "image.nii.gz").write_bytes(prefix + b"unused payload")
            item = cat.Item(
                "test",
                "unused",
                "data/image.nii.gz.first8192",
                8192,
                hashlib.sha256(prefix).hexdigest(),
                "magnitude_prefix",
            )
            with patch.object(cat, "download", side_effect=AssertionError("network request")):
                cat.stage(cache, [item], dataset=src)
            self.assertEqual((cache / item.key).read_bytes(), prefix)
            self.assertFalse((cache / "data" / "image.nii.gz").exists())

    def test_refuse_missing_data_pointer(self):
        with tempfile.TemporaryDirectory() as td:
            root = Path(td)
            src = root / "dataset"
            src.mkdir()
            (src / "signal.dat").write_bytes(b"pointer")
            item = cat.Item("W01/signal", "unused", "data/signal.dat", 100, "unused", "signal")
            with self.assertRaisesRegex(ValueError, "Wrong size or annex pointer"):
                cat.stage(root / "selected", [item], dataset=src)
            self.assertFalse((root / "selected" / item.key).exists())

    def test_table_comparison(self):
        with tempfile.TemporaryDirectory() as td:
            a, b = Path(td) / "a", Path(td) / "b"
            a.write_text("id,slope\nx,0.25\n")
            b.write_text("id,slope\nx,0.2500000001\n")
            self.assertEqual(same_csv(a, b), 1)
            for row in ("y,0.25", "x,-0.25", "x,nan", "x,0.25\nx,0.25"):
                b.write_text("id,slope\n" + row + "\n")
                with self.assertRaises(ValueError):
                    same_csv(a, b)

    def test_array_comparison(self):
        with tempfile.TemporaryDirectory() as td:
            a, b = Path(td) / "a.npz", Path(td) / "b.npz"
            np.savez(a, x=np.ones(6))
            np.savez(b, x=np.ones(6))
            self.assertEqual(arrays(a, b)["equal_arrays"], 1)
            np.savez(b, x=np.ones(5))
            with self.assertRaises(ValueError):
                arrays(a, b)


class RecordingMath(unittest.TestCase):
    def test_timing(self):
        expected = [(k // 2) * 0.06 + (1.5 if k % 2 == 0 else 0.0) for k in range(50)]
        np.testing.assert_allclose(OFFSET, expected, atol=1e-12, rtol=0)
        y = np.arange(600.0, dtype=float) / 250
        t = np.array([0.0874, 0.754, 1.09])
        np.testing.assert_allclose(integrate(y, t)[0], t + 0.018, atol=1e-12, rtol=0)
        with self.assertRaises(ValueError):
            integrate(y, np.array([-1.0]))

    def test_sleep_mask(self):
        stage = np.array(["N2", "N3", "wake", "N2", "N3", "N2"])
        mask = stable_times(stage, np.ones(6), np.array([10.0, 45.0, 74.0, 95.0, 130.0]), margin=1.75)
        np.testing.assert_array_equal(mask, [False, True, False, False, True])
        self.assertEqual(contiguous([False, True, True, True, True, False, True], n=2), 2)
        self.assertIsNone(contiguous([True, False, True], n=2))

    def test_no_training_neighbors(self):
        rng = np.random.default_rng(12)
        z = rng.normal(size=(26, 175))
        test_rows = []
        for j, tr, ts, train, test in fold_operators(z):
            self.assertGreaterEqual(np.min(abs(tr[:, None] - ts[None, :])), 6)
            np.testing.assert_allclose(train[ts], 0)
            np.testing.assert_allclose(test[ts], np.eye(len(ts)))
            np.testing.assert_allclose(z @ train, 0, atol=1.0e-12)
            np.testing.assert_allclose(z @ test, 0, atol=1.0e-12)
            test_rows.extend(ts)
        self.assertEqual(test_rows, list(range(175)))

    def test_geometric_orientation(self):
        affine = np.eye(4)
        p = np.array([[0.0, -1, 0], [-1, 0, 0], [0, 0, 1]])
        angle = np.deg2rad(7.0)
        c, s = np.cos(angle), np.sin(angle)
        R = np.array([[c, 0, s], [0, 1, 0], [-s, 0, c]])
        affine[:3, :3] = (R @ p) * STEP * 1000
        mock = nib.Nifti1Image(np.zeros((2, 2, 2), dtype=np.complex64), affine)
        np.testing.assert_allclose(alt.nearest_rotation(mock), R, atol=2e-9)
        i, j, pos = voxels(10)
        coords = (np.stack([i, j, np.full(len(i), 10)], axis=1) - [47.5, 35.5, 24.5]) * STEP
        np.testing.assert_allclose(pos, coords @ p.T, atol=1.0e-12)

    def test_known_phase_sign(self):
        rng = np.random.default_rng(27)
        positions = rng.normal(size=(160, 3)) * 0.03
        theta = rng.normal(size=(160, 200)) * 0.04
        theta[:, 24:] = np.arange(176) * 0.025
        u = (1 + rng.random(theta.shape)) * np.exp(1j * theta)
        _, y, w, q = alt.calibration(u, positions)
        _, other, wo, qo = alt.calibration(u.conj(), positions)
        np.testing.assert_allclose(y, np.sin(0.025), atol=1e-12)
        np.testing.assert_allclose(other, -y, atol=1e-12)
        np.testing.assert_allclose(w, wo)
        np.testing.assert_allclose(q @ q.T, qo @ qo.T, atol=1e-12)
        # The nested fit removes an exact quadratic field.
        curve = w[:, 0] * positions[:, 0] * positions[:, 1]
        self.assertGreater(np.linalg.norm(alt.project(curve, q[:, :3])), 1.0e-5)
        np.testing.assert_allclose(alt.project(curve, q), 0.0, atol=1.0e-12)

    def test_timing_control_scores(self):
        rng = np.random.default_rng(28)
        u = rng.normal(size=(19, 6))
        e = rng.normal(size=(6, 175))
        q = alt.basis(rng.normal(size=(175, 11)))
        d, y = alt.project(rng.normal(size=(2, 19, 175)), q)
        out = np.zeros((164, 3))
        alt.rolling(out, y, d, u, e, q)
        for idx in (0, 80, 163):
            v = alt.project(u @ np.roll(e, idx + 6, axis=1), q)
            np.testing.assert_allclose(
                out[idx], [np.sum(v * v), np.sum(v * d), np.sum(v * y)], rtol=1.0e-10, atol=1.0e-9
            )

    def test_reference_cycles(self):
        rng = np.random.default_rng(912)
        x = rng.integers(-200, 200, size=(300, 65), dtype=np.int16)
        w = waveform(np.tile(x, (50, 1))[None, :, :])
        self.assertEqual(w.shape, (1, 50, 299))
        self.assertGreater(np.linalg.norm(w), 0.0)
        np.testing.assert_allclose(w[0, 0], w[0, 49])


if __name__ == "__main__":
    unittest.main()
