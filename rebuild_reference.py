"""Recreate the InnervQ reference from the original CC BY 4.0 Zenodo ZIP.

Run with Python 3.12, the pinned requirements, and scikit-image==0.26.0.
The inputs are read directly from the archive. No subject-level metadata
or outcome is inferred. SHA-256 values refer to uncompressed ZIP members.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
from zipfile import ZipFile

import numpy as np
from PIL import Image
from skimage.measure import find_contours
from tifffile import imread

FIELD = "13421_Series001"
MEMBERS = {
    "PGP": ("tif", "bc1017a7c7a64d3fc3d6455db7cb3e513f1e7caf97be0c96f50f2ac6fad4eba6"),
    "DAPI": ("tif", "ddf28bb69b7df9fb4ac272549d6ff752599e89de05c508e193e16ada3250bce9"),
    "PGP_pred/masks": ("png", "f9871c8eab70ce30938a3dfd2e9e844c4f6f6c7e8baed2e55cc45fdd610d6e60"),
    "PGP_epi/masks": ("png", "1dd58d872a72de1a9719d8af02cd7f61834706d12a50d7f6002bb8323c2c9eb1"),
}
AUTHORS = ("Yuying Jin, Annemarie Sodmann, Robert Blum, Claudia Sommer, K. Martin Kortüm, "
           "Julian Brennecke, Annett Wieser, Nicola Giordani, Johanna Güse, Laura Jähnel, "
           "Calvin Terhorst, Leon Flamm, Eva Runau, Daniel Schirmer and Nadine Cebulla")


def prepare(archive: Path, dest: Path) -> None:
    """Use the same 90° CCW rotation on every plane. Never resize analysis inputs."""
    dest.mkdir(exist_ok=True, parents=True)
    layers, sha = {}, {}
    with ZipFile(archive) as z:
        for folder, (extension, expected) in MEMBERS.items():
            relative = f"TrkA_Split/13421/{folder}/{FIELD}.{extension}"
            data = z.read(relative)
            sha[relative] = hashlib.sha256(data).hexdigest()
            if sha[relative] != expected:
                raise ValueError(f"Source checksum differs for {relative}")
            raw = io.BytesIO(data)
            image = imread(raw) if extension == "tif" else np.asarray(Image.open(raw))
            if image.shape != (2048, 2048):
                raise ValueError(f"Unexpected grid in {folder}")
            layers[folder] = np.rot90(image)

    mask = layers["PGP_pred/masks"]
    epi = layers["PGP_epi/masks"]
    for name, plane in [("mask", mask), ("epidermis", epi)]:
        if set(np.unique(plane)) != {0, 255}:
            raise ValueError(f"Expected a binary {name} plane")
        Image.fromarray(plane).save(dest / (name + ".png"))

    # The two spanning contours delimit the predicted epidermal band. Take
    # its deeper side after rotation, with no simplification or smoothing.
    contours = find_contours(epi > 0, 0.5, fully_connected="low")
    edges = [c for c in contours if {c[0, 1], c[-1, 1]} == {0, epi.shape[1] - 1}]
    if len(edges) != 2:
        raise ValueError("Expected two full-width epidermal interfaces")
    edge = max(edges, key=lambda c: np.median(c[:, 0]))
    if edge[0, 1] > edge[-1, 1]:
        edge = edge[::-1]
    if len(edge) != 4043:
        raise ValueError("Reference contour changed")
    with (dest / "boundary.csv").open("w", newline="", encoding="utf-8") as fh:
        writer = csv.writer(fh, lineterminator="\n")
        writer.writerow(["x_px", "y_px"])
        writer.writerows(edge[:, ::-1])

    # Display only. These intensity windows have no role in computing gaps.
    p = np.sqrt(np.clip((layers["PGP"].astype(float) - 180) / 8200, 0, 1))
    d = np.sqrt(np.clip((layers["DAPI"].astype(float) - 420) / 10900, 0, 1))
    rgb = np.stack((3 + 105*p + 52*d, 7 + 231*p + 77*d, 13 + 184*p + 172*d), -1)
    composite = Image.fromarray(np.clip(rgb, 0, 255).astype(np.uint8))
    composite.save(dest / "field.webp", quality=93, method=5)
    # This small preview paints behind the interactive overlay on first load.
    preview = composite.crop((0, 0, 2048, 1056)).resize((1024, 528), Image.Resampling.LANCZOS)
    preview.save(dest / "preview.webp", quality=86, method=5)
    meta = {
        "title": "TrkA abundance is increased in cutaneous nerves in bortezomib-induced neuropathy",
        "authors": AUTHORS,
        "repository": "Zenodo, 2025",
        "doi": "https://doi.org/10.5281/zenodo.15773443",
        "article": "https://pmc.ncbi.nlm.nih.gov/articles/PMC13238710/",
        "license": "CC BY 4.0 · https://creativecommons.org/licenses/by/4.0/",
        "zip": "TrkA_Split.zip",
        "field": FIELD,
        "member_sha256": sha,
        "shape_yx": list(mask.shape),
        "display": "PGP9.5 and DAPI, windowed pseudocolor. Display pixels never enter the transform.",
        "signal": "PGP_pred/masks, supplied prediction. No manual ground truth.",
        "path": "PGP_epi/masks, predicted epidermal band. Deeper full-width 0.5 isoline, left to right.",
        "changes": "InnervQ rotated all planes 90 degrees counterclockwise. No XY resampling for analysis. "
                   "The overlay, contour selection, display transform and measurements are derivative work.",
        "calibration": "Pixel units. ImageJ X/Y resolution is 3.106482 pixels per micron. "
                       "The article reports 610 nm/px for epifluorescence. The mapping is unresolved.",
        "scope": "One field selected for a continuous boundary and visible predicted mask. "
                 "No wound, diagnosis, pain label or treatment contrast is assigned.",
        "vertices": len(edge),
        "mask_pixels": int(np.count_nonzero(mask)),
    }
    meta["derived_sha256"] = {n: hashlib.sha256((dest / n).read_bytes()).hexdigest()
                              for n in ("mask.png", "epidermis.png", "boundary.csv")}
    (dest / "source.json").write_text(json.dumps(meta, indent=2, ensure_ascii=False)+"\n", encoding="utf-8")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("archive", type=Path, help="TrkA_Split.zip from Zenodo 15773443")
    parser.add_argument("destination", type=Path)
    options = parser.parse_args()
    prepare(options.archive, options.destination)

