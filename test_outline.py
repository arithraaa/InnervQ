"""Small, exhaustively solvable images for an independent check of both endpoints."""

import itertools
import unittest

import numpy as np

from innervq_outline import (
    band,
    bounds,
    dice_units,
    geometry,
    inspect_outline,
    rank_pixels,
    witness,
)


def brute(nerve, vessel, sub, epi, width, cutoff, margin, floor, fixed):
    """No transforms, optimized search, bucketing helpers or published scores."""
    p = list(np.ndindex(nerve.shape))
    w, h = nerve.shape

    def d2(i, j):
        return (i[0] - j[0]) ** 2 + (i[1] - j[1]) ** 2

    area = [
        i
        for i in p
        if sub[i]
        and not epi[i]
        and margin <= i[0] < w - margin
        and margin <= i[1] < h - margin
    ]
    hit = {i: int(any(nerve[j] and d2(i, j) <= cutoff**2 for j in p)) for i in area}
    group = {
        i: (
            i[0] // 256,
            i[1] // 256,
            int(min(d2(i, j) for j in p if epi[j]) ** 0.5 // 20),
        )
        for i in area
    }
    editable = [
        i
        for i in area
        if any(vessel[i] != vessel[j] and d2(i, j) <= width**2 for j in p)
    ]
    initial = {i for i in area if vessel[i]}
    assert len(editable) <= 13
    values = []
    for bits in itertools.product((False, True), repeat=len(editable)):
        altered = initial ^ {i for i, flip in zip(editable, bits, strict=True) if flip}
        if fixed and len(altered) != len(initial):
            continue
        if not altered or len(initial & altered) * 20000 < floor * (
            len(initial) + len(altered)
        ):
            continue
        hits = sum(hit[i] for i in altered)
        expected = 0
        for region in set(group.values()):
            sites = {i for i in area if group[i] == region}
            expected += len(sites & altered) * sum(hit[i] for i in sites) / len(sites)
        values.append(100 * (hits - expected) / len(altered))
    return min(values), max(values)


class OutlineTests(unittest.TestCase):
    def test_extrema_exhaustively(self):
        rng = np.random.default_rng(7964)
        # Include both sides of tile x=256 and a boundary at depth 20.
        for case in range(24):
            shape = (5, 6) if case < 21 else (23, 258)
            epi = np.zeros(shape, bool)
            epi[0] = 1
            sub = np.zeros(shape, bool)
            sub[-4:-1, -5:-1] = 1
            v = rng.random(shape) < 0.4
            v[-3, -3] = True
            nerve = np.zeros(shape, bool)
            nerve[-5:, -6:] = rng.random((5, 6)) < 0.09
            g = geometry(nerve, v, sub, epi, 1, 1)
            width = 1 + case % 2
            rank = rank_pixels(g, width)
            for fixed in [False, True]:
                floor = (5500, 6667, 8000, 9090, 10000)[case % 5]
                ref = brute(nerve, v, sub, epi, width, 1, 1, floor, fixed)
                r = bounds(g, rank, floor / 10000, fixed)
                for idx, k in enumerate(("low", "high")):
                    self.assertAlmostEqual(ref[idx], r[k + "_pp"], places=10)
                    alt = witness(g, rank, r, k)
                    self.assertTrue((alt[~g.inside] == v[~g.inside]).all())
                    self.assertFalse(((alt != v) & ~band(v, width)).any())
                    self.assertAlmostEqual(
                        ref[idx], g.measure(alt)["local_difference_pp"], places=10
                    )

    def test_one_pixel_requires_a_side_and_no_off_frame_padding(self):
        a = np.zeros((6, 6), bool)
        self.assertFalse(band(a, 1).any())
        self.assertFalse(band(~a, 4).any())
        a[2, 2] = True
        self.assertEqual(int(band(a, 1).sum()), 5)
        self.assertFalse(band(a, 1)[1, 1])
        self.assertTrue(band(a, 2)[1, 1])
        for w in (0, 1.25, True, -1, 100):
            with self.assertRaises(ValueError):
                band(a, w)

    def test_dice_budget(self):
        self.assertEqual(dice_units(".9900"), 9900)
        for k in (0, 1.01, None, "nan", "inf", 0.99999, -0.01):
            with self.assertRaises(ValueError):
                dice_units(k)
        a = np.zeros((15, 15), bool)
        e = a.copy()
        e[0] = True
        v = a.copy()
        v[2:9, 2:9] = 1
        n = a.copy()
        n[10, 3] = 1
        # 49 labels. One addition gives Dice 98/99, just below .99.
        r = inspect_outline(n, v, ~e, e, cutoff_px=1, border_margin=1)
        self.assertAlmostEqual(r["high_pp"], r["low_pp"])
        v[9, 8] = True
        r = inspect_outline(n, v, ~e, e, cutoff_px=1, border_margin=1)
        self.assertEqual(r["high_added"], 1)
        self.assertEqual(r["high_removed"], 0)
        for k in ("low", "high"):
            self.assertGreaterEqual(r[k + "_dice"], 0.99)

    def test_empty_or_ambiguous(self):
        a = np.zeros((8, 8), bool)
        e = a.copy()
        e[0] = True
        v = a.copy()
        v[3:6, 3:6] = 1
        r = inspect_outline(
            a, v, ~e, e, width_px=1, min_dice=0.5, cutoff_px=1, border_margin=1
        )
        self.assertEqual([r["low_pp"], r["high_pp"]], [0, 0])
        for masks in (
            (a, v, a, e),
            (a, a, ~e, e),
            (a, v, ~e, a),
            (a, v[:-1], ~e, e),
            (a, v * 37, ~e, e),
        ):
            with self.assertRaises(ValueError):
                geometry(*masks, 1, 1)
        with self.assertRaises(ValueError):
            geometry(a, v, ~e, e, 2, 1)
