"""Compare two registered nerve/vessel mask sets on one fixed tissue domain.

The signed change is prediction minus comparison in percentage points. Only
an independent human tracing is a manual reference. Skeletons and alternate
segmentations are sensitivity checks. Input images never leave this process.
"""

from __future__ import annotations

import argparse
import json
import math
from numbers import Integral, Real
from pathlib import Path
from typing import Any

import numpy as np
from scipy.ndimage import distance_transform_edt

KINDS = ("manual", "alternative", "skeleton", "synthetic")
TILE_PX, BAND_PX = 256, 20


def _masks(*arrays: np.ndarray) -> list[np.ndarray]:
    """Accept boolean masks or a single recognized nonzero label per plane."""
    out = []
    for array in arrays:
        a = np.asarray(array)
        if a.ndim != 2 or not a.size or (out and a.shape != out[0].shape):
            raise ValueError(
                "Use nonempty, co-registered 2-D masks of identical shape."
            )
        if a.dtype.kind not in "buif":
            raise ValueError("Mask pixels must be boolean or numeric.")
        if a.dtype == np.bool_:
            out.append(a)
            continue
        level = a.max()
        if level not in (0, 1, 255, 65535) or not np.all((a == 0) | (a == level)):
            raise ValueError("Use binary masks with foreground 1, 255 or 65535.")
        out.append(a != 0)
    return out


def _domain(sub: np.ndarray, epi: np.ndarray, cutoff: float, margin: int) -> np.ndarray:
    if (
        not isinstance(cutoff, Real)
        or isinstance(cutoff, bool)
        or not math.isfinite(cutoff)
        or cutoff < 0
    ):
        raise ValueError("The distance cutoff must be finite and nonnegative.")
    if not isinstance(margin, Integral) or isinstance(margin, bool) or margin < 0:
        raise ValueError("The border margin must be a nonnegative integer.")
    inside = sub & ~epi
    if margin:
        m = int(margin)
        inside[:m] = inside[-m:] = False
        inside[:, :m] = inside[:, -m:] = False
    return inside


def _near(nerve: np.ndarray, cutoff: float) -> np.ndarray:
    # EDT on an all-foreground array would introduce an implicit off-image site.
    if not nerve.any():
        return np.zeros_like(nerve)
    return distance_transform_edt(~nerve) <= cutoff


def _rate(near: np.ndarray, target: np.ndarray) -> dict[str, Any]:
    n = int(np.count_nonzero(target))
    hit = int(np.count_nonzero(target & near))
    return {
        "eligible_vessel_px": n,
        "near_vessel_px": hit,
        "rate_pct": 100.0 * hit / n if n else math.nan,
    }


def compute_proximity_rate(
    nerve_mask: np.ndarray,
    vessel_mask: np.ndarray,
    sub_mask: np.ndarray,
    epi_mask: np.ndarray,
    cutoff_px: float = 20.0,
    border_margin: int = 20,
) -> dict[str, Any]:
    """Evaluate eligible vessel pixels against nerve pixels anywhere in the frame.

    Radius is inclusive, in isotropic pixels. A missing denominator yields NaN.
    No predicted nerve pixels with a nonempty denominator gives zero percent.
    """
    nerve, vessel, sub, epi = _masks(nerve_mask, vessel_mask, sub_mask, epi_mask)
    inside = _domain(sub, epi, cutoff_px, border_margin)
    return _rate(_near(nerve, cutoff_px), inside & vessel)


def _dice(a: np.ndarray, b: np.ndarray) -> float:
    n = int(np.count_nonzero(a)) + int(np.count_nonzero(b))
    return 2.0 * int(np.count_nonzero(a & b)) / n if n else math.nan


def dice_score(mask_a: np.ndarray, mask_b: np.ndarray) -> float:
    """Full-plane Sørensen–Dice overlap. Two empty masks are uninformative."""
    return _dice(*_masks(mask_a, mask_b))


def _regions(inside: np.ndarray, epi: np.ndarray) -> tuple | None:
    """Group the eligible centers by depth from epidermis and native grid tile."""
    if not epi.any() or not inside.any():
        return None
    depth = (distance_transform_edt(~epi)[inside] / BAND_PX).astype(np.int64)
    y, x = np.nonzero(inside)
    cols = (inside.shape[1] + TILE_PX - 1) // TILE_PX
    codes = (y // TILE_PX * cols + x // TILE_PX) * (depth.max() + 1) + depth
    if codes.max() > max(65536, 2 * len(codes)):
        codes = np.unique(codes, return_inverse=True)[1]
    counts = np.bincount(codes)
    return codes, counts


def _measure(
    near: np.ndarray, vessel: np.ndarray, inside: np.ndarray, groups: tuple | None
) -> dict[str, Any]:
    result = _rate(near, vessel & inside)
    reference = math.nan
    n = result["eligible_vessel_px"]
    if groups is not None and n:
        code, total = groups
        hit = np.bincount(code[near[inside]], minlength=len(total))
        targets = np.bincount(code[vessel[inside]], minlength=len(total))
        used = targets > 0
        reference = 100.0 * np.sum(targets[used] * (hit[used] / total[used])) / n
    result["local_reference_pct"] = float(reference)
    result["local_difference_pp"] = result["rate_pct"] - float(reference)
    return result


def validate_against_ground_truth(
    pred_nerve: np.ndarray,
    pred_vessel: np.ndarray,
    gt_nerve: np.ndarray,
    gt_vessel: np.ndarray,
    sub_mask: np.ndarray,
    epi_mask: np.ndarray,
    cutoff_px: float = 20.0,
    border_margin: int = 20,
    *,
    reference_kind: str = "alternative",
) -> dict[str, Any]:
    """Compare registered predictions with a specified reference using fixed guides.

    For compatibility the reference inputs use the gt_ prefix. Provide
    reference_kind='manual' only for independent reader tracings. The six
    inputs cannot assess boundary error. Non-finite results mean undefined.
    """
    if reference_kind not in KINDS:
        raise ValueError(f"Choose reference_kind from {KINDS}.")
    pn, pv, rn, rv, sub, epi = _masks(
        pred_nerve, pred_vessel, gt_nerve, gt_vessel, sub_mask, epi_mask
    )
    eligible = _domain(sub, epi, cutoff_px, border_margin)
    groups = _regions(eligible, epi)
    p_near, r_near = _near(pn, cutoff_px), _near(rn, cutoff_px)
    p = _measure(p_near, pv, eligible, groups)
    r = _measure(r_near, rv, eligible, groups)
    # Mixed comparisons isolate the influence of the two labels. Average both
    # orders of substitution so that the contributions add to the signed shift.
    pr = _rate(p_near, rv & eligible)["rate_pct"]
    rp = _rate(r_near, pv & eligible)["rate_pct"]
    pp, rr = p["rate_pct"], r["rate_pct"]
    return {
        "reference_kind": reference_kind,
        "cutoff_px": float(cutoff_px),
        "border_margin": int(border_margin),
        "band_px": BAND_PX,
        "tile_px": TILE_PX,
        "eligible_px": int(np.count_nonzero(eligible)),
        "nerve_dice": _dice(pn, rn),
        "vessel_dice": _dice(pv, rv),
        "eligible_nerve_dice": _dice(pn & eligible, rn & eligible),
        "eligible_vessel_dice": _dice(pv & eligible, rv & eligible),
        "pred_proximity_pct": pp,
        "gt_proximity_pct": rr,
        "shift_pp": pp - rr,
        "local_shift_pp": p["local_difference_pp"] - r["local_difference_pp"],
        "pred_nerve_ref_vessel_pct": pr,
        "ref_nerve_pred_vessel_pct": rp,
        "nerve_component_pp": ((pp - rp) + (pr - rr)) / 2,
        "vessel_component_pp": ((pp - pr) + (rp - rr)) / 2,
        "prediction": p,
        "reference": r,
    }


def read_mask(path: str | Path) -> np.ndarray:
    """Read one unscaled, grayscale PNG or TIFF mask. Reject ambiguous planes."""
    from PIL import Image

    with Image.open(path) as source:
        if source.format not in ("PNG", "TIFF") or source.n_frames != 1:
            raise ValueError("Use one single-plane PNG or TIFF per mask.")
        if source.mode not in ("1", "L", "I;16", "I;16B", "I;16L", "I"):
            raise ValueError("Use a grayscale mask without color or alpha channels.")
        if source.getexif().get(274, 1) != 1:
            raise ValueError("Normalize image orientation before comparison.")
        return _masks(np.asarray(source))[0]


def json_safe(value: Any) -> Any:
    """Encode undefined values as null without rounding valid measurements."""
    if isinstance(value, dict):
        return {k: json_safe(v) for k, v in value.items()}
    if isinstance(value, float) and not math.isfinite(value):
        return None
    return value


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("pred-nerve", "pred-vessel", "ref-nerve", "ref-vessel", "sub", "epi"):
        parser.add_argument("--" + key, type=Path, required=True)
    parser.add_argument("--reference-kind", choices=KINDS, required=True)
    parser.add_argument("--cutoff-px", type=float, default=20)
    parser.add_argument("--border-margin", type=int, default=20)
    args = parser.parse_args()
    masks = map(
        read_mask,
        (
            args.pred_nerve,
            args.pred_vessel,
            args.ref_nerve,
            args.ref_vessel,
            args.sub,
            args.epi,
        ),
    )
    report = validate_against_ground_truth(
        *masks,
        cutoff_px=args.cutoff_px,
        border_margin=args.border_margin,
        reference_kind=args.reference_kind,
    )
    print(json.dumps(json_safe(report), indent=2, allow_nan=False))


if __name__ == "__main__":
    main()
