"""Run with python -m unittest -v from the unzipped CLI directory."""
import argparse
import json
from pathlib import Path
import tempfile
import unittest

import numpy as np
from PIL import Image
import tifffile

from innervq import as_mask, distribution, gaps, plane, read_path, run, sample

HERE = Path(__file__).resolve().parent
REF = HERE / "reference"
if not REF.is_dir():
    REF = HERE.parent / "public" / "reference"


class Profiles(unittest.TestCase):
    def setUp(self):
        self.array = np.zeros((65, 121), dtype=np.uint8)
        self.array[:, [20, 60, 100]] = 255
        self.vertices = np.array([[0.0, 32], [120.0, 32]])
        self.path = sample(self.array, self.vertices, False, 1)

    def test_three_bars(self):
        stats, rows, runs = gaps(self.path, 5, "px")
        self.assertEqual(stats["near_pct"], 25)
        self.assertEqual(len(rows), 120)
        self.assertEqual([g["length"] for g in runs], [15, 30, 30, 15])
        self.assertEqual([g["border_limited"] for g in runs], [1, 0, 0, 1])
        # Midpoints are 1, 2, ... px from the outer pixel edge.
        # A disk tangent at 5 px is still fully in frame.
        self.assertEqual(stats["border_limited_bins"], 8)
        self.assertEqual([r["border_limited"] for r in rows[:5]], [1, 1, 1, 1, 0])
        self.assertEqual(stats["median_gap"], 22.5)

    def test_ecdf(self):
        _, _, gaps_list = gaps(self.path, 5, "px")
        rows = distribution(gaps_list)
        self.assertEqual([row["ecdf"] for row in rows], [0.5, 1.0])
        self.assertEqual([row["ecdf_unflagged"] for row in rows], [0.0, 1.0])
        self.assertEqual([row["count"] for row in rows], [2, 2])
        self.assertEqual(distribution([]), [])
        self.assertIsNone(distribution(gaps(self.path, 0.01, "px")[2])[0]["ecdf_unflagged"])

    def test_equality_and_empty_gap_set(self):
        stats, _, _ = gaps(self.path, 0.5, "px")
        self.assertEqual(stats["near_length"], 6)
        stats, _, runs = gaps(self.path, 20, "px")
        self.assertEqual(stats["near_pct"], 100)
        self.assertEqual(stats["longest_gap"], 0)
        self.assertIsNone(stats["median_gap"])
        self.assertFalse(runs)

    def test_closed_path_across_origin(self):
        square = np.array([[10, 12], [30, 12], [30, 32], [10, 32]])
        p = sample(self.array, square, True, 1)
        s, rows, runs = gaps(p, 3, "px")
        self.assertEqual([g["length"] for g in runs], [34, 34])
        self.assertEqual(runs[-1]["wraps"], 1)
        self.assertEqual(rows[0]["gap_id"], rows[-1]["gap_id"])
        self.assertEqual(s["near_pct"], 15)
        self.assertEqual(s["gap_length"] + s["near_length"], s["arc_length"])
        _, _, whole = gaps(p, 0.01, "px")
        self.assertEqual([g["length"] for g in whole], [80])

    def test_anisotropic_spacing_and_interpolation(self):
        a = np.zeros((7, 8), dtype=bool)
        a[1, 1] = True
        v = np.array([[3, 2], [5, 2]])
        p = sample(a, v, False, 4, 2, 3)
        self.assertAlmostEqual(p["distance"][0], np.hypot(6, 3))
        p = sample(a, v, False, 2, 2, 3)
        self.assertAlmostEqual(p["distance"][0], (5 + np.hypot(6, 3)) / 2)
        self.assertEqual(p["length"], 4)

    def test_bad_inputs(self):
        for a in (np.zeros((6, 6)), np.ones((6, 6)), np.arange(16).reshape(4, 4)):
            with self.assertRaises(ValueError):
                as_mask(a)
        for pts in (np.array([[0, 0], [1, 0], [0, 0]]), [[0, 0], [-1, 2]],
                    [[0, 0], [float("nan"), 0]]):
            with self.assertRaises(ValueError):
                sample(self.array, pts, False, 2)
        for size in (0, -1, 1e-9, float("inf")):
            with self.assertRaises(ValueError):
                sample(self.array, self.vertices, False, size)

    def test_plane_and_coordinates(self):
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            tiff = d / "stack.tif"
            tifffile.imwrite(tiff, np.stack([self.array, self.array // 2]).astype("u2"),
                             photometric="minisblack", compression="deflate")
            np.testing.assert_array_equal(plane(tiff, 1, 0), self.array // 2)
            rgb = d / "channels.png"
            Image.fromarray(np.stack([self.array, self.array // 2, self.array], -1)).save(rgb)
            np.testing.assert_array_equal(plane(rgb, 0, 1), self.array // 2)
            with self.assertRaises(ValueError):
                plane(rgb, 0, 3)
            path = d / "path.csv"
            path.write_text("x_px,y_px\n0,1\n1,2\n5,3\n0,1\n", encoding="utf8")
            p, closed = read_path(path, None)
            self.assertTrue(closed)
            self.assertEqual(len(p), 3)
            with self.assertRaises(ValueError):
                read_path(path, False)

    def test_replay_and_no_overwrite(self):
        defaults = dict(image=None, mask=None, replay=None, boundary=None, spacing=None,
                        step=None, cutoff=None, threshold=None, closed=None, page=None, channel=None)
        with tempfile.TemporaryDirectory() as folder:
            d = Path(folder)
            image = d / "original-image.png"
            trace = d / "path.csv"
            Image.fromarray(self.array).save(image)
            trace.write_text("x_px,y_px\n0,32\n120,32\n", encoding="utf8")
            settings = defaults | dict(image=image, threshold=128, spacing=(0.5, 0.8),
                                       boundary=trace, step=0.5, cutoff=2.5, out=d/"run")
            first = run(argparse.Namespace(**settings))
            self.assertEqual(first["unit"], "um")
            self.assertEqual(first["longest_gap"], 15)
            self.assertNotIn(image.name, (d/"run"/"parameters.json").read_text())
            second = run(argparse.Namespace(**(defaults | dict(replay=d/"run", out=d/"check"))))
            self.assertEqual(first, second)
            for filename in ["profile.csv", "summary.csv", "gaps.csv", "gap_ecdf.csv"]:
                self.assertEqual((d/"run"/filename).read_bytes(), (d/"check"/filename).read_bytes())
            with self.assertRaises(FileExistsError):
                run(argparse.Namespace(**settings))
            exported = d/"run"/"boundary.csv"
            original = exported.read_bytes()
            exported.write_text("x_px,y_px\n0,32\n119,32\n", encoding="utf8")
            with self.assertRaisesRegex(ValueError, "checksums"):
                run(argparse.Namespace(**(defaults | dict(replay=d/"run", out=d/"tampered"))))
            exported.write_bytes(original)
            meta = json.loads((d/"run"/"parameters.json").read_text())
            meta["height"] += 1
            (d/"run"/"parameters.json").write_text(json.dumps(meta))
            with self.assertRaises(ValueError):
                run(argparse.Namespace(**(defaults | dict(replay=d/"run", out=d/"bad"))))

    def test_published_field(self):
        a = as_mask(plane(REF/"mask.png", 0, 0))
        p, closed = read_path(REF/"boundary.csv", None)
        self.assertEqual(a.sum(), 49275)
        self.assertEqual(len(p), 4043)
        self.assertFalse(closed)
        stats, rows, runs = gaps(sample(a, p, closed, 1), 20, "px")
        self.assertEqual(len(rows), 3413)
        self.assertEqual(len(runs), 16)
        self.assertAlmostEqual(stats["arc_length"], 3412.27957955)
        self.assertAlmostEqual(stats["near_pct"], 33.636097275)
        self.assertAlmostEqual(stats["longest_gap"], 448.90522450)
        self.assertEqual(stats["border_limited_bins"], 44)
        self.assertTrue(max(runs, key=lambda g: g["length"])["touches_open_end"])


if __name__ == "__main__":
    unittest.main()

