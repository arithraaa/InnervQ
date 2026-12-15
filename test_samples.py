"""Rebuild both calibration fields and compare all gap intervals with the Python CLI."""

import argparse
import contextlib
import csv
import importlib.util
import io
import json
import tempfile
import unittest
from pathlib import Path

import numpy as np
from innervq import plane, run

HERE = Path(__file__).resolve().parent
BASE = HERE if (HERE / "scripts").is_dir() else HERE.parent
SCRIPT = BASE / "scripts" / "generate_synthetic_samples.py"


class SyntheticFields(unittest.TestCase):
    @classmethod
    def setUpClass(cls):
        cls.temp = tempfile.TemporaryDirectory()
        cls.addClassCleanup(cls.temp.cleanup)
        cls.root = Path(cls.temp.name)
        spec = importlib.util.spec_from_file_location("test_generator", SCRIPT)
        generator = importlib.util.module_from_spec(spec)
        spec.loader.exec_module(generator)
        with contextlib.redirect_stdout(io.StringIO()):
            generator.generate(cls.root)
        cls.catalog = json.loads((cls.root / "expected.json").read_text())

    def test_pair_has_the_same_nuclei_and_less_foreground(self):
        a, b = [self.root / f"{label}.tif" for label in ("intact", "denervated")]
        np.testing.assert_array_equal(plane(a, 1, 0), plane(b, 1, 0))
        intact = plane(a, 0, 0) >= 128
        denervated = plane(b, 0, 0) >= 128
        self.assertFalse(np.any(denervated & ~intact))
        self.assertLess(denervated.sum(), intact.sum())

    def check_field(self, label: str, n: int, longest_width: int):
        expected = self.catalog["presets"][label]
        self.assertEqual(expected["gap_count"], n)
        self.assertEqual(max(r["x_gap_px"] for r in expected["gaps"]), longest_width)
        references = None
        for source, channel, mask in [
            (".png", 1, False),
            (".tif", 0, False),
            ("-mask.png", 0, True),
        ]:
            with self.subTest(field=label, source=source):
                path = self.root / (label + source)
                dest = self.root / ("out-" + label + source)
                stats = run(
                    argparse.Namespace(
                        image=None if mask else path,
                        mask=path if mask else None,
                        threshold=None if mask else 128,
                        page=0,
                        channel=channel,
                        closed=None,
                        boundary=self.root / "boundary.csv",
                        replay=None,
                        out=dest,
                        cutoff=20,
                        step=1,
                        spacing=None,
                    )
                )
                self.assertEqual(stats["samples"], 1635)
                self.assertEqual(stats["gap_count"], n)
                self.assertAlmostEqual(
                    stats["near_pct"], expected["near_pct"], places=9
                )
                self.assertAlmostEqual(
                    stats["longest_gap"], expected["longest_gap"], places=9
                )
                self.assertEqual(stats["border_limited_bins"], 0)
                with (dest / "gaps.csv").open(encoding="utf-8") as f:
                    rows = list(csv.DictReader(f))
                for seen, designed in zip(rows, expected["gaps"], strict=True):
                    self.assertEqual(int(seen["bins"]), designed["bins"])
                    self.assertAlmostEqual(
                        float(seen["length"]), designed["measured_px"], places=9
                    )
                    self.assertAlmostEqual(
                        float(seen["start_s"]),
                        designed["first_bin"] * stats["actual_step"],
                        places=9,
                    )
                profile = (dest / "profile.csv").read_bytes()
                if references is None:
                    references = profile
                self.assertEqual(profile, references)

    def test_narrow(self):
        self.check_field("intact", 24, 26)

    def test_wide(self):
        self.check_field("denervated", 15, 316)


if __name__ == "__main__":
    unittest.main()
