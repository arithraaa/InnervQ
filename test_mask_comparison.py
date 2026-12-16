"""Small artificial examples for the six-mask comparator. No downloads."""

import json
import math
import tempfile
import unittest
from pathlib import Path

import numpy as np
from PIL import Image

from innervq_validate import compute_proximity_rate as rate
from innervq_validate import dice_score as dice
from innervq_validate import json_safe, read_mask
from innervq_validate import validate_against_ground_truth as validate


class TestMaskAgreement(unittest.TestCase):
    def setUp(self):
        self.z = np.zeros((12, 13), bool)
        self.one = ~self.z
        self.nerve = self.z.copy()
        self.nerve[4, 3] = 1
        self.vessel = self.z.copy()
        self.vessel[8, 6] = self.vessel[8, 7] = 1
        self.epi = self.z.copy()
        self.epi[0] = 1

    def test_radius_border_and_nontarget_neighbor(self):
        s = self.one.copy()
        s[4, 3] = False
        self.assertEqual(
            rate(self.nerve, self.vessel, s, self.epi, 5, 0),
            {"eligible_vessel_px": 2, "near_vessel_px": 1, "rate_pct": 50.0},
        )
        self.assertEqual(
            rate(self.nerve, self.vessel, s, self.epi, 4.9999, 0)["rate_pct"], 0.0
        )
        v = self.z.copy()
        v[1, 0] = v[10, 11] = v[11, 11] = v[2, 12] = True
        self.assertEqual(rate(v, v, s, self.epi, 0, 1)["eligible_vessel_px"], 1)
        self.assertEqual(rate(v, v, s, self.epi, 0, 0)["eligible_vessel_px"], 4)
        self.assertTrue(math.isnan(rate(v, v, s, self.epi, 0, 6)["rate_pct"]))

    def test_empty_or_undefined(self):
        self.assertTrue(math.isnan(dice(self.z, self.z)))
        self.assertEqual(dice(self.nerve, self.z), 0.0)
        self.assertEqual(
            rate(self.z, self.vessel, self.one, self.z, 20, 0)["rate_pct"], 0.0
        )
        v = validate(
            self.nerve, self.z, self.nerve, self.vessel, self.one, self.epi, 5, 0
        )
        self.assertTrue(math.isnan(v["shift_pp"]))
        self.assertIsNone(
            json.loads(json.dumps(json_safe(v), allow_nan=False))["vessel_component_pp"]
        )
        v = validate(
            self.nerve, self.vessel, self.nerve, self.vessel, self.one, self.z, 5, 0
        )
        self.assertEqual(v["shift_pp"], 0.0)
        self.assertTrue(math.isnan(v["local_shift_pp"]))
        self.assertTrue(
            math.isnan(rate(self.one, self.one, self.one, self.one, 5, 0)["rate_pct"])
        )

    def test_inputs(self):
        for level in (1, 255, 65535):
            self.assertEqual(
                dice(self.nerve.astype(np.uint16) * level, self.nerve), 1.0
            )
        for bad in (
            np.ones((2, 2, 2)),
            np.ones((2, 0)),
            np.array([[0, 1, 255]]),
            np.array([[0.0, np.nan]]),
            np.array([[-2, 0]]),
            np.array([[9]]),
        ):
            with self.assertRaises(ValueError):
                dice(bad, bad)
        with self.assertRaises(ValueError):
            dice(self.nerve, self.z.T)
        for r, m in [
            (-1, 0),
            (float("nan"), 0),
            (float("inf"), 0),
            (1, -1),
            (1, 0.5),
            (1, True),
        ]:
            with self.assertRaises(ValueError):
                rate(self.z, self.z, self.one, self.epi, r, m)
        with self.assertRaises(ValueError):
            validate(
                self.z,
                self.z,
                self.z,
                self.z,
                self.one,
                self.epi,
                reference_kind="verified",
            )

    def test_file_encodings_and_multiple_planes(self):
        with tempfile.TemporaryDirectory() as tmp:
            f = Path(tmp) / "test.tif"
            for suffix in (".png", ".tif"):
                p = f.with_suffix(suffix)
                Image.fromarray(self.nerve.astype(np.uint16) * 65535).save(p)
                np.testing.assert_array_equal(read_mask(p), self.nerve)
            im = Image.fromarray(self.z)
            im.save(f, save_all=True, append_images=[im])
            with self.assertRaises(ValueError):
                read_mask(f)
            im.convert("RGB").save(f)
            with self.assertRaises(ValueError):
                read_mask(f)

    def test_balanced_substitutions(self):
        r = self.nerve.copy()
        r[8, 7] = 1
        v = self.vessel.copy()
        v[7, 1] = True
        a = validate(
            self.nerve,
            self.vessel,
            r,
            v,
            self.one,
            self.epi,
            5,
            0,
            reference_kind="manual",
        )
        b = validate(r, v, self.nerve, self.vessel, self.one, self.epi, 5, 0)
        self.assertAlmostEqual(a["shift_pp"], 50 - 100)
        self.assertAlmostEqual(
            a["nerve_component_pp"] + a["vessel_component_pp"], a["shift_pp"]
        )
        self.assertAlmostEqual(a["shift_pp"], -b["shift_pp"])
        self.assertAlmostEqual(a["vessel_component_pp"], -b["vessel_component_pp"])
        self.assertEqual(a["nerve_dice"], 2 / 3)
        self.assertEqual(a["vessel_dice"], 4 / 5)
        self.assertAlmostEqual(a["ref_nerve_pred_vessel_pct"], 100.0)
        self.assertAlmostEqual(a["pred_nerve_ref_vessel_pct"], 200 / 3)
        self.assertAlmostEqual(
            a["local_shift_pp"],
            a["shift_pp"]
            - a["prediction"]["local_reference_pct"]
            + a["reference"]["local_reference_pct"],
        )

    def test_direct_euclidean_enumeration(self):
        rng = np.random.default_rng(942)
        for _ in range(12):
            nerve, vessel, sub, epi = [
                rng.random((11, 17)) < p for p in (0.05, 0.1, 0.8, 0.1)
            ]
            for r in (0, 1, np.sqrt(2), 4.3):
                y, x = np.indices(nerve.shape)
                near = np.zeros_like(nerve)
                for i, j in np.argwhere(nerve):
                    near |= (y - i) ** 2 + (x - j) ** 2 <= r * r
                valid = sub & ~epi & (y >= 2) & (x >= 2) & (y < 9) & (x < 15)
                result = rate(nerve, vessel, sub, epi, r, 2)
                self.assertEqual(
                    result["near_vessel_px"], int((valid & near & vessel).sum())
                )
                self.assertEqual(
                    result["eligible_vessel_px"], int((valid & vessel).sum())
                )


if __name__ == "__main__":
    unittest.main()
