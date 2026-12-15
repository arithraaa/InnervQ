"""InnervQ 2.0.0. Recompute one 2D mask-to-boundary distance profile.

Examples
    python innervq.py --mask reference/mask.png --boundary reference/boundary.csv --cutoff 20 --step 1 --out result
    python innervq.py --replay unzipped-export --out replicated
    python innervq.py --image field.tif --threshold 500 --boundary edge.csv --spacing 0.4 0.5 --cutoff 5 --step 0.5 --out run
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import json
import math
from itertools import groupby
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image, PngImagePlugin
from scipy import ndimage

VERSION = "2.0.0"
METHOD = "2d-edt-bilinear-midpoints-v1"


def spacing(x: float, y: float) -> tuple[float, float]:
    """Spacing is always supplied in X, Y order, even though arrays use Y, X."""
    if not all(1e-6 <= v <= 1e6 for v in (x, y)):
        raise ValueError("Invalid X or Y pixel spacing")
    return float(x), float(y)


def plane(source: Path, page: int, channel: int) -> np.ndarray:
    """Decode one page without applying contrast, resizing, projection or resampling."""
    if page < 0 or channel < 0:
        raise ValueError("Page and channel indices start at zero")
    if source.suffix.lower() in {".tif", ".tiff"}:
        with tifffile.TiffFile(source) as f:
            if page >= len(f.pages):
                raise ValueError("Page exceeds the TIFF page count")
            frame = f.pages[page]
            orientation = frame.tags.get("Orientation")
            if (frame.photometric not in {1, 2} or frame.planarconfig != 1
                    or (orientation and orientation.value != 1)):
                raise ValueError("Expected black-zero grayscale or interleaved top-left RGB TIFF")
            a = frame.asarray()
    elif source.suffix.lower() == ".png":
        if page:
            raise ValueError("PNG must have page 0")
        with Image.open(source) as im:
            if im.mode in {"P", "PA"} or "transparency" in im.info:
                raise ValueError("Export indexed or transparent PNGs as grayscale")
            if im.mode in {"RGB", "RGBA", "LA"} and source.read_bytes()[24] == 16:
                raise ValueError("Use a single 16-bit grayscale PNG or RGB TIFF to preserve precision")
            a = np.asarray(im)
    else:
        raise ValueError("Expected TIFF or PNG")
    if a.dtype.kind not in {"u", "b"} or a.dtype.itemsize > 2:
        raise ValueError("Use an unsigned integer plane, 1, 8 or 16 bits")
    if a.ndim == 3:
        if a.shape[2] in {2, 4}:
            if np.any(a[..., -1] != np.iinfo(a.dtype).max):
                raise ValueError("Transparency is ambiguous")
            a = a[..., :-1]
        if a.shape[2] not in {1, 3} or channel >= a.shape[2]:
            raise ValueError("Invalid interleaved channel")
        a = a[..., channel]
    elif a.ndim != 2 or channel:
        raise ValueError("Expected a single XY plane and valid channel")
    return a


def as_mask(a: np.ndarray, threshold: int | None = None) -> np.ndarray:
    """Explicit thresholding or a verified two-valued foreground mask."""
    if threshold is not None:
        if threshold < 1 or threshold > 65535 or int(threshold) != threshold:
            raise ValueError("Use a positive integer threshold")
        m = a >= threshold
    else:
        values = np.unique(a)
        if len(values) != 2 or values[0] != 0:
            raise ValueError("A binary mask must contain zero and one positive foreground level")
        m = a != 0
    if not np.any(m) or np.all(m):
        raise ValueError("Foreground and background must both be present")
    return m


def read_path(filename: Path, closed: bool | None) -> tuple[np.ndarray, bool]:
    """CSV uses ordered, zero-based pixel centres. Repeating the first vertex closes the path."""
    with filename.open(encoding="utf-8-sig", newline="") as stream:
        rows = csv.reader(stream)
        if [s.strip().lower() for s in next(rows, [])] != ["x_px", "y_px"]:
            raise ValueError("First row must be x_px,y_px")
        vertices = []
        for row in rows:
            if not row or (len(row) == 1 and not row[0].strip()):
                continue
            if len(row) != 2:
                raise ValueError(f"Expected two coordinates at line {rows.line_num}")
            vertices.append(tuple(map(float, row)))
    repeat = len(vertices) > 2 and vertices[0] == vertices[-1]
    if repeat:
        vertices.pop()
    if repeat and closed is False:
        raise ValueError("Closed CSV conflicts with the requested open path")
    return np.asarray(vertices, dtype=float), bool(repeat or closed)


def sample(mask: np.ndarray, vertices: np.ndarray, closed: bool, max_step: float,
           sx: float = 1, sy: float = 1) -> dict:
    """Sample a calibrated SciPy EDT at uniform arc midpoints by bilinear interpolation."""
    sx, sy = spacing(sx, sy)
    if not math.isfinite(max_step) or max_step <= 0:
        raise ValueError("Positive finite sampling step required")
    if mask.ndim != 2 or min(mask.shape) < 2 or not mask.any() or mask.all():
        raise ValueError("A nondegenerate 2D mask is required")
    h, w = mask.shape
    p = np.asarray(vertices, dtype=float)
    if p.ndim != 2 or p.shape[1] != 2 or len(p) < (3 if closed else 2):
        raise ValueError("Insufficient boundary vertices")
    if not np.isfinite(p).all() or np.any(p < 0) or np.any(p > [w-1, h-1]):
        raise ValueError("An invalid vertex lies outside the image")
    if len(p) > 50000 or len(np.unique(p, axis=0)) != len(p):
        raise ValueError("Expected at most 50000 distinct vertices")
    if closed:
        x, y = p.T
        if abs((x*np.roll(y, -1) - y*np.roll(x, -1)).sum()) <= 1e-10:
            raise ValueError("A closed path must enclose area")
        p = np.vstack((p, p[0]))
    ds = np.hypot(*(np.diff(p, axis=0) * [sx, sy]).T)
    s = np.r_[0.0, ds.cumsum()]
    length = float(s[-1])
    n = max(1, math.ceil(length/max_step - 1e-10))
    if n > 50000:
        raise ValueError("Increase step to obtain at most 50000 samples")
    step = length / n
    arc = (np.arange(n) + 0.5) * step
    x, y = [np.interp(arc, s, col) for col in p.T]
    distances = ndimage.distance_transform_edt(~mask.astype(bool), sampling=(sy, sx))
    d = ndimage.map_coordinates(distances, [y, x], order=1, mode="nearest")
    border = np.minimum.reduce([(x+0.5)*sx, (w-0.5-x)*sx, (y+0.5)*sy, (h-0.5-y)*sy])
    return dict(s=arc, x=x, y=y, distance=d, border=border, closed=closed, step=step, length=length)


def gaps(profile: dict, cutoff: float, unit: str) -> tuple[dict, list[dict], list[dict]]:
    """Return a field summary, ordered interval rows and all above-cutoff runs."""
    if not math.isfinite(cutoff) or cutoff <= 0:
        raise ValueError("Cutoff must be finite and positive")
    d, step, closed = profile["distance"], profile["step"], profile["closed"]
    near = d <= cutoff + 1e-12 * max(1, cutoff)
    n = len(near)
    limited = (profile["border"] < cutoff) & ~near
    transitions = np.flatnonzero(np.diff((~near).astype(int), prepend=0, append=0))
    ranges = [(int(a), int(b)) for a, b in transitions.reshape(-1, 2)]
    if closed and len(ranges) > 1 and not (near[0] or near[-1]):
        ranges[-1] = (ranges[-1][0], ranges[0][1]+n)
        ranges.pop(0)
    gap_ids = np.zeros(n, dtype=int)
    events = []
    for gid, (a, b) in enumerate(ranges, 1):
        idx = np.arange(a, b) % n
        gap_ids[idx] = gid
        events.append(dict(gap_id=gid, start_s=a*step, end_s=(b-n if b > n else b)*step,
                           length=(b-a)*step, unit=unit, wraps=int(b > n),
                           touches_open_end=int(not closed and (a == 0 or b == n)),
                           border_limited=int(limited[idx].any()), bins=b-a))
    sizes = [g["length"] for g in events]
    summary = dict(unit=unit, closed=int(closed), samples=n, actual_step=step, cutoff=cutoff,
                   arc_length=profile["length"], near_length=int(near.sum())*step,
                   near_pct=100*int(near.sum())/n, gap_count=len(sizes), gap_length=sum(sizes),
                   longest_gap=max(sizes, default=0), median_gap=float(np.median(sizes)) if sizes else None,
                   border_limited_bins=int(limited.sum()))
    bins = [dict(i=i, s=profile["s"][i], x_px=profile["x"][i], y_px=profile["y"][i],
                 distance=d[i], cutoff=cutoff, unit=unit, near=int(near[i]),
                 gap_id=int(gap_ids[i]) or None, border_limited=int(limited[i])) for i in range(n)]
    return summary, bins, events


ECDF_COLUMNS = ("length unit count unflagged_count cumulative_count "
                "cumulative_unflagged ecdf ecdf_unflagged").split()


def distribution(intervals: list[dict]) -> list[dict]:
    """Empirical gap lengths, including a sensitivity series without flagged runs."""
    def kept(gap):
        return not gap["touches_open_end"] and not gap["border_limited"]

    selected = sum(kept(g) for g in intervals)
    ordered = sorted(intervals, key=lambda g: g["length"])
    total = unflagged = 0
    rows = []
    for length, group in groupby(ordered, key=lambda g: g["length"]):
        group = list(group)
        clean = sum(kept(g) for g in group)
        total += len(group)
        unflagged += clean
        rows.append(dict(length=length, unit=group[0]["unit"], count=len(group),
                         unflagged_count=clean, cumulative_count=total, cumulative_unflagged=unflagged,
                         ecdf=total/len(intervals), ecdf_unflagged=unflagged/selected if selected else None))
    return rows


def write_csv(path: Path, rows: list[dict], columns: list[str] | None = None) -> None:
    with path.open("w", newline="", encoding="utf-8") as stream:
        out = csv.DictWriter(stream, fieldnames=columns or list(rows[0]), lineterminator="\n")
        out.writeheader()
        out.writerows(rows)


def input_hashes(mask: Path, boundary: Path) -> dict[str, str]:
    """Identify the exact PNG and CSV byte streams that will be replayed."""
    return {name: hashlib.sha256(file.read_bytes()).hexdigest()
            for name, file in (("mask.png", mask), ("boundary.csv", boundary))}


def source_record(mask: Path | None, boundary: Path) -> dict | None:
    """Attach citation details only for the specific bundled reference files."""
    if mask is None or mask.name != "mask.png" or boundary.name != "boundary.csv":
        return None
    if mask.resolve().parent != boundary.resolve().parent:
        return None
    path = mask.parent/"source.json"
    if not path.exists():
        return None
    original = {"mask.png": "c44b00c4adb5224d74e5c3d1972747729cd890ccbfe6e89abfb78daa6b0e70d9",
                "boundary.csv": "ad0dd71f2f9bd3b69f7e9e1f34a12ca6e2d1ec75bf8636c80f6faa0e7b1856b9"}
    if input_hashes(mask, boundary) != original:
        return None
    metadata = json.loads(path.read_text(encoding="utf8"))
    return metadata if metadata.get("field") == "13421_Series001" else None


def run(args: argparse.Namespace) -> dict:
    """Read only explicit local paths. Never overwrite an existing run."""
    if args.replay:
        if any(x is not None for x in (args.boundary, args.threshold, args.spacing, args.cutoff,
                                        args.step, args.closed, args.page, args.channel)):
            raise ValueError("--replay uses saved parameters only")
        params = json.loads((args.replay/"parameters.json").read_text(encoding="utf-8"))
        if params["method"] != METHOD or params["unit"] not in {"px", "um"}:
            raise ValueError("Unsupported replay method or unit")
        args.mask = args.replay/"mask.png"
        args.boundary = args.replay/"boundary.csv"
        expected = params.get("input_sha256")
        if expected and input_hashes(args.mask, args.boundary) != expected:
            raise ValueError("Replay inputs do not match the exported SHA-256 checksums")
        args.step, args.cutoff = params["max_step"], params["cutoff"]
        if not isinstance(params["closed"], bool):
            raise ValueError("Invalid closure flag")
        args.closed = params["closed"]
        if params["unit"] == "um":
            args.spacing = [params["pixel_size_x"], params["pixel_size_y"]]
        elif params["pixel_size_x"] != 1 or params["pixel_size_y"] != 1:
            raise ValueError("Pixel-only runs require unit spacing")
    else:
        if not args.boundary or args.cutoff is None or args.step is None:
            raise ValueError("Provide --boundary, --cutoff and --step")
        if bool(args.image) != (args.threshold is not None):
            raise ValueError("--image requires --threshold. Use --mask for a binary input")
    if args.replay:
        provenance = params.get("provenance", {})
    else:
        provenance = dict(source_type="image" if args.image else "mask", threshold=args.threshold,
                          page=args.page or 0, channel=args.channel or 0)
        source = source_record(args.mask, args.boundary)
        if source is not None:
            provenance.update(source=source, source_type="reference")
    arr = plane(args.mask or args.image, args.page or 0, args.channel or 0)
    mask = as_mask(arr, args.threshold)
    if args.replay and mask.shape != (params["height"], params["width"]):
        raise ValueError("Mask grid differs from the saved grid")
    points, closed = read_path(args.boundary, args.closed)
    sx, sy = spacing(*(args.spacing or [1, 1]))
    unit = "um" if args.spacing else "px"
    result = sample(mask, points, closed, args.step, sx, sy)
    stats, rows, intervals = gaps(result, args.cutoff, unit)
    path = args.out
    path.mkdir(parents=True, exist_ok=False)
    write_csv(path/"summary.csv", [stats])
    write_csv(path/"profile.csv", rows)
    write_csv(path/"gaps.csv", intervals,
              "gap_id start_s end_s length unit wraps touches_open_end border_limited bins".split())
    write_csv(path/"gap_ecdf.csv", distribution(intervals), ECDF_COLUMNS)
    path_vertices = np.vstack((points, points[0])) if closed else points
    write_csv(path/"boundary.csv", [dict(x_px=x, y_px=y) for x, y in path_vertices])
    pnginfo = PngImagePlugin.PngInfo()
    pnginfo.add_text("Software", "InnervQ " + VERSION)
    pnginfo.add_text("Author", "Arithra Das (software)")
    if provenance and provenance.get("source"):
        pnginfo.add_text("Source", "Jin et al. 2025, doi:10.5281/zenodo.15773443, CC BY 4.0, rotated 90 degrees CCW")
        (path/"source.json").write_text(json.dumps(provenance["source"], indent=2, ensure_ascii=False)+"\n",
                                      encoding="utf8")
    Image.fromarray(mask.astype(np.uint8)*255).save(path/"mask.png", pnginfo=pnginfo)
    meta = dict(innervq_version=VERSION, method=METHOD, unit=unit, pixel_size_x=sx, pixel_size_y=sy,
                width=mask.shape[1], height=mask.shape[0], closed=closed, max_step=args.step,
                actual_step=result["step"], cutoff=args.cutoff,
                software_author="Arithra Das", coordinate_origin="top-left pixel centre (0,0)",
                input_sha256=input_hashes(path/"mask.png", path/"boundary.csv"), provenance=provenance)
    (path/"parameters.json").write_text(json.dumps(meta, indent=2, allow_nan=False)+"\n", encoding="utf-8")
    return stats


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    group = parser.add_mutually_exclusive_group(required=True)
    group.add_argument("--mask", type=Path, help="Binary TIFF or PNG with zero background")
    group.add_argument("--image", type=Path, help="Intensity TIFF or PNG")
    group.add_argument("--replay", type=Path, help="Directory containing an extracted InnervQ export")
    parser.add_argument("--threshold", type=int, help="Inclusive foreground threshold for --image")
    parser.add_argument("--boundary", type=Path, help="Ordered x_px,y_px vertices")
    parser.add_argument("--closed", action="store_true", default=None, help="Join the final point to the first")
    parser.add_argument("--page", type=int, help="Zero-based TIFF page")
    parser.add_argument("--channel", type=int, help="Zero-based channel within a page")
    parser.add_argument("--spacing", nargs=2, type=float, metavar=("X", "Y"), help="Micrometres per pixel")
    parser.add_argument("--step", type=float, help="Maximum arc interval, in pixels or calibrated micrometres")
    parser.add_argument("--cutoff", type=float, help="Near mask if distance <= this value")
    parser.add_argument("--out", required=True, type=Path, help="New output folder")
    args = parser.parse_args()
    try:
        stats = run(args)
    except (ValueError, TypeError, KeyError, OSError, csv.Error, OverflowError) as exc:
        parser.error(str(exc))
    print(json.dumps(stats, indent=2))


if __name__ == "__main__":
    main()

