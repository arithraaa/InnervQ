"""Bound a local nerve–vessel contrast under eligible vessel-outline edits.

This analysis uses a fixed nerve prediction and tissue guides. The editable
band is measured on the original vessel mask. Its width is NOT a movement
limit. The two extremes are deliberately optimized, not simulated readers.
See OUTLINE_PLAN.md and README.md for the study and assumptions.
"""

from __future__ import annotations

import argparse
import json
from dataclasses import dataclass
from decimal import Decimal, InvalidOperation
from numbers import Integral
from pathlib import Path

import numpy as np
from scipy.ndimage import binary_dilation

from innervq_validate import (
    _domain,
    _masks,
    _measure,
    _near,
    _regions,
    read_mask,
)


def dice_units(value: str | float) -> int:
    """Accept a fraction in (0,1] representable in integer ten-thousandths."""
    try:
        n = Decimal(str(value)) * 10000
    except InvalidOperation as exc:
        raise ValueError("Minimum Dice must be a number in (0, 1].") from exc
    if not n.is_finite() or not 0 < n <= 10000 or n != int(n):
        raise ValueError("Use a positive Dice floor up to 1 with at most 4 decimals.")
    return int(n)


def band(mask: np.ndarray, width: int) -> np.ndarray:
    """Pixel centers within width of an opposite label on the original grid.

    No off-image sites are imputed. A width of 1 uses the four side neighbors.
    The domain restriction is applied after constructing the band.
    """
    if (
        isinstance(width, bool)
        or not isinstance(width, Integral)
        or not 1 <= width <= 16
    ):
        raise ValueError("Use an integer outline width between 1 and 16 pixels.")
    width = int(width)
    y, x = np.ogrid[-width : width + 1, -width : width + 1]
    disk = x * x + y * y <= width * width
    return binary_dilation(mask, structure=disk) & binary_dilation(
        ~mask, structure=disk
    )


@dataclass
class Field:
    """Fixed geometry and residuals on eligible pixel centers only."""

    inside: np.ndarray
    near: np.ndarray
    vessel: np.ndarray
    groups: tuple
    scores: np.ndarray
    count: int
    total: float

    def measure(self, vessel: np.ndarray) -> dict:
        """Recount observed hits and vessel weights from the full binary map."""
        return _measure(self.near, vessel, self.inside, self.groups)


def geometry(nerve, vessel, sub, epi, cutoff_px=20.0, border_margin=20) -> Field:
    """Compute z = 1[near] − local near fraction from the fixed image layers."""
    nerve, vessel, sub, epi = _masks(nerve, vessel, sub, epi)
    inside = _domain(sub, epi, cutoff_px, border_margin)
    if border_margin < cutoff_px:
        raise ValueError(
            "Use a border margin at least as large as the proximity cutoff."
        )
    groups = _regions(inside, epi)
    if groups is None:
        raise ValueError("The local reference needs epidermis and eligible tissue.")
    target = vessel[inside]
    count = int(target.sum())
    if not count:
        raise ValueError("The eligible vessel mask is empty.")
    near = _near(nerve, cutoff_px)
    codes, sizes = groups
    hits = near[inside]
    counts = np.bincount(codes[hits], minlength=len(sizes))
    fraction = counts.astype(float)
    np.divide(counts, sizes, out=fraction, where=sizes > 0)
    z = hits - fraction[codes]
    return Field(inside, near, vessel, groups, z, count, float(z[target].sum()))


@dataclass
class Choices:
    """Ranked, disjoint removable and addable pixels for one signed endpoint."""

    sign: int
    remove: np.ndarray
    add: np.ndarray
    removed_sum: np.ndarray
    added_sum: np.ndarray
    gains: np.ndarray


def rank_pixels(field: Field, width: int) -> tuple[Choices, Choices]:
    """Sort in native row-major order on ties. Both endpoints use the same band."""
    candidates = np.flatnonzero(band(field.vessel, width)[field.inside])
    positive = field.vessel[field.inside][candidates]
    inner, outer = candidates[positive], candidates[~positive]
    out = []
    for sign in (-1, 1):
        rem = inner[np.argsort(sign * field.scores[inner], kind="stable")]
        add = outer[np.argsort(-sign * field.scores[outer], kind="stable")]
        loss = sign * field.scores[rem]
        gains = sign * field.scores[add]
        out.append(
            Choices(
                sign,
                rem,
                add,
                np.r_[0.0, np.cumsum(loss)],
                np.r_[0.0, np.cumsum(gains)],
                gains,
            )
        )
    return tuple(out)


def _best_counts(
    field: Field, ranked: Choices, floor_units: int, fixed_area: bool
) -> tuple[int, int, float]:
    """Maximize the signed mean over feasible integer (deletions, additions).

    With V initial labels, Dice = 2(V-d)/(2V-d+a). For floor m/10000 this
    gives (20000-m)d + m*a <= 2(10000-m)V. For fixed counts an exchange
    argument selects the lowest signed removals and highest additions.
    For each d the best prefix stops when the next addition cannot raise the
    mean. After a non-improving addition all later values are no larger, so
    binary search finds that prefix. The unedited map is always admissible.
    """
    v, m = field.count, floor_units
    budget = 2 * (10000 - m) * v
    max_d = min(ranked.remove.size, budget // (20000 - m))
    if fixed_area:
        max_d = min(max_d, ranked.add.size, budget // 20000)
    d = np.arange(max_d + 1, dtype=np.int64)
    initial = ranked.sign * field.total - ranked.removed_sum[d]
    if fixed_area:
        a = d
    else:
        high = np.minimum((budget - (20000 - m) * d) // m, ranked.add.size)
        a = np.zeros_like(high)
        while np.any(a < high):
            active = np.flatnonzero(a < high)
            mid = (a[active] + high[active]) // 2
            better = (
                ranked.gains[mid] * (v - d[active] + mid)
                > initial[active] + ranked.added_sum[mid]
            )
            a[active[better]] = mid[better] + 1
            high[active[~better]] = mid[~better]
    value = (initial + ranked.added_sum[a]) / (v - d + a)
    i = int(np.argmax(value))
    return int(d[i]), int(a[i]), float(ranked.sign * 100 * value[i])


def bounds(
    field: Field, ranked: tuple[Choices, Choices], min_dice=0.99, fixed_area=False
) -> dict:
    """Return attainable endpoints in percentage points with their edit counts."""
    m = dice_units(min_dice)
    out = {}
    for name, choices, sign in zip(("low", "high"), ranked, (-1, 1), strict=True):
        if choices.sign != sign:
            raise ValueError("Endpoint order must be minimum, maximum.")
        d, a, value = _best_counts(field, choices, m, fixed_area)
        n = field.count
        if 20000 * (n - d) < m * (2 * n - d + a) or (fixed_area and d != a):
            raise ArithmeticError("Invalid edit selection.")
        out[name + "_pp"] = value
        out[name + "_removed"] = d
        out[name + "_added"] = a
        out[name + "_dice"] = 2 * (n - d) / (2 * n - d + a)
    return out


def witness(field: Field, ranked, result, name: str) -> np.ndarray:
    """Rebuild a limiting map, keeping all ineligible pixels exactly unchanged."""
    if name not in ("low", "high"):
        raise ValueError("Endpoint must be low or high.")
    choice = ranked[int(name == "high")]
    image = field.vessel.copy()
    target = image[field.inside]
    target[choice.remove[: result[name + "_removed"]]] = False
    target[choice.add[: result[name + "_added"]]] = True
    image[field.inside] = target
    return image


def inspect_outline(
    nerve,
    vessel,
    sub,
    epi,
    *,
    width_px=1,
    min_dice=0.99,
    fixed_area=False,
    cutoff_px=20.0,
    border_margin=20,
    return_masks=False,
):
    """Run one registered field. Optionally return the two optimized maps."""
    field = geometry(nerve, vessel, sub, epi, cutoff_px, border_margin)
    ranked = rank_pixels(field, width_px)
    result = bounds(field, ranked, min_dice, fixed_area)
    summary = {
        "cutoff_px": float(cutoff_px),
        "border_margin": int(border_margin),
        "width_px": int(width_px),
        "min_dice": dice_units(min_dice) / 10000,
        "fixed_area": bool(fixed_area),
        "vessel_px": field.count,
        "original_pp": 100 * field.total / field.count,
        "editable_inside": len(ranked[0].remove),
        "editable_outside": len(ranked[0].add),
        **result,
    }
    images = {}
    for end in ("low", "high"):
        image = witness(field, ranked, result, end)
        rescore = field.measure(image)
        if abs(rescore["local_difference_pp"] - result[end + "_pp"]) > 1e-10:
            raise ArithmeticError("The reconstructed endpoint did not match its bound.")
        summary[end + "_observed_pct"] = rescore["rate_pct"]
        summary[end + "_local_reference_pct"] = rescore["local_reference_pct"]
        if return_masks:
            images[end] = image
    return (summary, images) if return_masks else summary


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for n in ("nerve", "vessel", "sub", "epi"):
        parser.add_argument("--" + n, type=Path, required=True)
    parser.add_argument("--width-px", type=int, default=1)
    parser.add_argument("--min-dice", default="0.99")
    parser.add_argument("--fixed-area", action="store_true")
    parser.add_argument("--cutoff-px", type=float, default=20)
    parser.add_argument("--border-margin", type=int, default=20)
    parser.add_argument(
        "--save-masks", type=Path, help="New directory for two hypothetical extrema"
    )
    args = vars(parser.parse_args())
    output = args.pop("save_masks")
    try:
        for key in ("nerve", "vessel", "sub", "epi"):
            args[key] = read_mask(args[key])
        result, images = inspect_outline(**args, return_masks=True)
        if output is not None:
            from PIL import Image

            output.mkdir(parents=True, exist_ok=False)
            for name, mask in images.items():
                Image.fromarray(mask.astype(np.uint8) * 255).save(
                    output / f"hypothetical_{name}.png"
                )
        print(json.dumps(result, indent=2, allow_nan=False))
    except (ValueError, OSError) as exc:
        parser.error(str(exc))


if __name__ == "__main__":
    main()
