"""Generate deterministic InnervQ calibration fields, with an independent answer key.

From neuroregen/ run
    python scripts/generate_synthetic_samples.py --out public/samples
In the CLI ZIP the same command works with --out samples.

TIFF page 0 is PGP9.5 and page 1 is DAPI. In the lossless RGB PNG the red
plane is empty, green is PGP9.5 and blue is DAPI. All planes are uint8.
A threshold of 128 on PGP9.5 exactly recovers the supplied binary mask.
These are numerical test inputs. No human or animal images enter the generator.
"""

from __future__ import annotations

import argparse
import csv
import hashlib
import itertools
import json
import math
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image, ImageDraw, ImageFilter

W, H, RADIUS, HALF, THRESHOLD = 1536, 792, 20, 2, 128
SEED = 134212026
# Distances between crossing *centres*. Keep both endpoints covered.
SPACING = [
    56,
    64,
    50,
    70,
    60,
    58,
    62,
    52,
    68,
    60,
    54,
    66,
    56,
    64,
    52,
    68,
    60,
    56,
    64,
    50,
    70,
    54,
    66,
    60,
]
CROSSINGS = np.r_[48, 48 + np.cumsum(SPACING)]
PRESETS = {"intact": [], "denervated": [5, 6, 11, 12, 13, 14, 15, 20, 21]}


def edge() -> np.ndarray:
    """Define one common smooth contour with known pixel-centre coordinates."""
    x = np.arange(CROSSINGS[0], CROSSINGS[-1] + 1, 4)
    u = x / W
    y = (
        385
        + 78 * np.sin(2 * np.pi * (1.53 * u - 0.15))
        + 26 * np.sin(2 * np.pi * (4.2 * u + 0.24))
        + 17 * np.cos(2 * np.pi * (6.14 * u + 0.29))
    )
    return np.column_stack([x, y.round(4)])


def design_metrics(path: np.ndarray, centres: np.ndarray) -> dict:
    """Compute true x gaps, continuous arc gaps and midpoint estimates without an EDT.

    In a protected strip around the path each crossing spans x_i ± 2. At the
    20 px cutoff the exact endpoints are x_i + 22 and x_(i+1) - 22. The path
    is monotone in x. Interpolation onto arc length gives the continuous
    intervals. Count midpoints independently to predict the inspector's bins.
    """
    x, y = path.T
    arc = np.r_[0.0, np.hypot(np.diff(x), np.diff(y)).cumsum()]
    n = math.ceil(arc[-1] - 1e-10)
    ds = float(arc[-1] / n)
    midpoints = (np.arange(n) + 0.5) * ds
    rows = []
    for i, (left, right) in enumerate(itertools.pairwise(centres), 1):
        start, end = int(left + HALF + RADIUS), int(right - HALF - RADIUS)
        a, b = np.interp([start, end], x, arc)
        hits = np.flatnonzero((midpoints > a) & (midpoints < b))
        assert len(hits)
        rows.append(
            {
                "gap_id": i,
                "x_start_px": start,
                "x_end_px": end,
                "clear_columns": int(right - left - 2 * HALF - 1),
                "x_gap_px": end - start,
                "arc_gap_px": float(b - a),
                "first_bin": int(hits[0]),
                "bins": len(hits),
                "measured_px": len(hits) * ds,
            }
        )
    missed = sum(row["bins"] for row in rows)
    return {
        "cutoff": RADIUS,
        "max_step": 1,
        "samples": n,
        "arc_length": float(arc[-1]),
        "gap_count": len(rows),
        "near_pct": 100 * (n - missed) / n,
        "longest_gap": max(r["measured_px"] for r in rows),
        "gaps": rows,
    }


def noise(rng, w, h):
    """Low-frequency variation for the display channels."""
    tile = Image.fromarray(rng.integers(0, 256, (h, w), dtype=np.uint8))
    return (
        np.asarray(tile.resize((W, H), Image.Resampling.BICUBIC), dtype=np.float32)
        / 255
    )


def tissue(path: np.ndarray) -> tuple[np.ndarray, np.ndarray, np.ndarray]:
    """DAPI-like textured nuclei, denser in the curved superficial band."""
    rng = np.random.default_rng(SEED)
    y, x = np.mgrid[:H, :W].astype(np.float32)
    curve = np.interp(np.arange(W), *path.T)
    depth = y - curve
    thickness = 214 + 31 * np.sin(x * 0.015) + 22 * np.cos(x * 0.008)
    stain = (depth > -thickness) & (depth < 0)
    outside = np.maximum(0, -depth - thickness)
    attenuation = np.exp(-outside / 13)
    grain = noise(rng, 137, 66)
    illumination = 0.62 + 0.57 * noise(rng, 13, 7)
    background = (3 + grain * 10 + stain * (18 + 27 * grain)) * attenuation
    dapi = background.copy()
    # Elliptical, rotated nuclei with nonuniform density and fluorescent centres.
    for row in range(5200):
        cx = int(rng.integers(W))
        dense = row < 3700
        cy = round(curve[cx] + (rng.uniform(-232, 2) if dense else rng.uniform(7, 490)))
        if not (0 <= cy < H) or cy < curve[cx] - thickness[0, cx]:
            continue
        sx, sy = (
            (rng.uniform(4, 9), rng.uniform(5, 12))
            if dense
            else (rng.uniform(3, 6), rng.uniform(6, 15))
        )
        a = rng.uniform(-1.35, 1.35) if dense else rng.uniform(-2.5, 2.5)
        xr = slice(max(0, cx - 19), min(W, cx + 20))
        yr = slice(max(0, cy - 19), min(H, cy + 20))
        dx, dy = x[yr, xr] - cx, y[yr, xr] - cy
        t = ((dx * np.cos(a) + dy * np.sin(a)) / sx) ** 2 + (
            (dy * np.cos(a) - dx * np.sin(a)) / sy
        ) ** 2
        intensity = rng.uniform(72, 209) if dense else rng.uniform(37, 134)
        patch = intensity * np.exp(-t * t * 1.1) * (0.71 + 0.43 * grain[yr, xr])
        dapi[yr, xr] = np.maximum(dapi[yr, xr], patch + background[yr, xr])
    dapi = dapi * illumination * attenuation + rng.normal(2, 4, dapi.shape)
    dapi = np.clip(dapi, 0, 250).astype(np.uint8)
    base = (
        (4 + 12 * grain + np.minimum(dapi, 120) * 0.15 + stain * 5)
        * attenuation
        * illumination
    )
    return dapi, base, curve


def fibres(curve: np.ndarray, centres: np.ndarray) -> np.ndarray:
    """Grow stylized branches from the crossing sites, outside a protected band."""
    canvas = Image.new("L", (W, H))
    draw = ImageDraw.Draw(canvas)
    for x0 in centres:
        rng = np.random.default_rng(SEED + int(x0))
        c = int(x0)
        y0 = round(curve[c])
        # The 21-px Chebyshev dilation of the full path is wider than the
        # measurement disk, including all four interpolation neighbours.
        sl = curve[max(0, c - 25) : min(W, c + 26)]
        a, b = math.floor(sl.min()) - 26, math.ceil(sl.max()) + 26
        draw.rectangle((c - HALF, a, c + HALF, b), fill=255)
        for direction, start in ((-1, a), (1, b)):
            x, y = float(c), float(start)
            angle = rng.uniform(-0.45, 0.45)
            length = rng.integers(12, 28) if direction < 0 else rng.integers(46, 76)
            drift = rng.uniform(-0.45, 0.45)
            points = [(x, y)]
            for i in range(length):
                angle = np.clip(
                    0.83 * angle + drift * 0.16 + rng.normal(0, 0.24), -1.03, 1.03
                )
                x += 7 * np.sin(angle)
                y += direction * 7 * np.cos(angle)
                if y < y0 - 192 or y >= H:
                    break
                points.append((x, y))
                if i > 2 and rng.random() < 0.14:
                    bx, by, ba = x, y, angle + rng.choice([-1, 1]) * 0.83
                    branch = [(x, y)]
                    for _ in range(rng.integers(3, 17)):
                        ba += rng.normal(0, 0.21)
                        bx += np.sin(ba) * 5
                        by += direction * abs(np.cos(ba)) * 5
                        branch.append((bx, by))
                    draw.line(
                        branch, fill=255, width=int(rng.integers(1, 4)), joint="curve"
                    )
            if len(points) > 1:
                draw.line(
                    points, fill=255, width=4 if direction > 0 else 3, joint="curve"
                )
    mask = np.asarray(canvas) > 0
    # No off-axis branch may intrude into a neighbouring interval's cutoff disk.
    for x in range(W):
        band = curve[max(0, x - 23) : min(W, x + 24)]
        a, b = math.floor(band.min()) - 23, math.ceil(band.max()) + 24
        mask[a:b, x] = bool(np.min(np.abs(centres - x)) <= HALF)
    return mask


def render(mask: np.ndarray, base: np.ndarray) -> np.ndarray:
    """Keep the line intensities and background strictly separated at 128."""
    rng = np.random.default_rng(SEED + 1)
    m = Image.fromarray(mask.astype(np.uint8) * 255)
    glow = np.asarray(m.filter(ImageFilter.GaussianBlur(3.6)), dtype=float)
    bg = np.clip(base + 0.61 * glow + rng.normal(1, 3, mask.shape), 0, 112)
    fg = np.clip(
        150 + 98 * noise(rng, 96, 85) + rng.normal(0, 10, mask.shape), 145, 255
    )
    return np.where(mask, fg, bg).astype(np.uint8)


def digest(file: Path) -> dict:
    return {
        "bytes": file.stat().st_size,
        "sha256": hashlib.sha256(file.read_bytes()).hexdigest(),
    }


def generate(out: Path) -> dict:
    """Write raw, display, mask, coordinates and independently calculated targets."""
    out.mkdir(exist_ok=True, parents=True)
    path = edge()
    dapi, base, curve = tissue(path)
    with (out / "boundary.csv").open("w", encoding="utf-8", newline="") as f:
        w = csv.writer(f, lineterminator="\n")
        w.writerow(["x_px", "y_px"])
        w.writerows([[int(x), y] for x, y in path])
    index = {
        "version": 1,
        "width": W,
        "height": H,
        "seed": SEED,
        "threshold": THRESHOLD,
        "half_width": HALF,
        "channels": {"png": ["empty", "PGP9.5", "DAPI"], "tif": ["PGP9.5", "DAPI"]},
        "boundary": path.tolist(),
        "presets": {},
    }
    for name, omit in PRESETS.items():
        centres = np.delete(CROSSINGS, omit)
        answer = design_metrics(path, centres)
        mask = fibres(curve, centres)
        pgp = render(mask, base)
        assert np.array_equal(pgp >= THRESHOLD, mask)
        rgb = np.stack([np.zeros_like(pgp), pgp, dapi], axis=-1)
        tif, png = out / f"{name}.tif", out / f"{name}.png"
        image = Image.fromarray(rgb)
        image.save(png, compress_level=8)
        image.resize((176, 91), Image.Resampling.LANCZOS).save(
            out / f"{name}-thumb.webp", quality=87
        )
        Image.fromarray(mask.astype(np.uint8) * 255).save(out / f"{name}-mask.png")
        tifffile.imwrite(
            tif,
            np.stack([pgp, dapi]),
            photometric="minisblack",
            compression="zlib",
            compressionargs={"level": 6},
            metadata={"axes": "CYX", "Name": name},
            software="InnervQ synthetic test generator",
        )
        assert np.array_equal(tifffile.imread(tif), np.stack([pgp, dapi]))
        with Image.open(png) as decoded:
            assert np.array_equal(np.asarray(decoded)[:, :, 1:], rgb[:, :, 1:])
        index["presets"][name] = dict(
            centres=centres.tolist(),
            files={"png": digest(png), "tif": digest(tif)},
            mask_pixels=int(mask.sum()),
            **answer,
        )
        print(
            f"{name}   {answer['samples']} bins   {answer['gap_count']} gaps   "
            f"{answer['near_pct']:.6f}% within 20 px   longest {answer['longest_gap']:.6f} px"
        )
        print(
            "Exact x widths after cutoff (px)", [g["x_gap_px"] for g in answer["gaps"]]
        )
        print(
            "Expected discrete arc lengths (px)",
            [round(g["measured_px"], 5) for g in answer["gaps"]],
        )
    (out / "expected.json").write_text(
        json.dumps(index, indent=2) + "\n", encoding="utf8"
    )
    return index


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, default=Path("samples"))
    generate(parser.parse_args().out)
