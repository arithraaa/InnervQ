# InnervQ 2.0.0 · Python CLI

Compute a 2D distance profile and gap intervals along one explicitly specified path. The CLI uses the SciPy Euclidean distance transform independently of the browser implementation. No network or account is needed to run an analysis after installation.

## Install and verify

From this repository's top directory, use CPython 3.12 with a new virtual environment. For Windows, activate with `.venv\Scripts\activate`.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v test_innervq test_samples
python innervq.py --mask reference/mask.png --boundary reference/boundary.csv --step 1 --cutoff 20 --out reference-run
```

Use a new output directory for every command.

The included reference should produce 3,413 intervals over 3,412.280 px, 33.6361% of the arc within 20 px, 16 gaps, a median length of 144.969 px, and a longest observed run of 448.905 px. The longest run reaches a path endpoint. A total of 44 above-cutoff intervals have incomplete image support. These are software checks for one selected field. No population estimates or clinical interpretation are warranted.

## Synthetic test fields

Run these commands from the same directory as `innervq.py`.

```sh
python scripts/generate_synthetic_samples.py --out samples
python innervq.py --image samples/intact.tif --page 0 --threshold 128 --boundary samples/boundary.csv --step 1 --cutoff 20 --out narrow
python innervq.py --image samples/denervated.png --channel 1 --threshold 128 --boundary samples/boundary.csv --step 1 --cutoff 20 --out wide
```

Each TIFF has two 8-bit pages, PGP9.5 first and DAPI second. The RGB PNG carries the same two channels in green and blue, with zero red. The threshold applies to PGP9.5. The corresponding `-mask.png` files can also be passed with `--mask`.

| Synthetic test | Sampled intervals | Gap count | Within 20 px | Longest sampled gap |
| --- | ---: | ---: | ---: | ---: |
| Intact innervation | 1,635 | 24 | 73.57798% | 28.98658 px |
| Denervated edge | 1,635 | 15 | 46.54434% | 352.83663 px |

The generator designs the crossings and computes target intervals without calling InnervQ, SciPy or a distance transform. It records the number of clear pixel columns, horizontal widths after the cutoff, continuous lengths along the curve, first included bin and discretized lengths in `expected.json`. Use `measured_px` when comparing with `gaps.csv` at maximum step 1 px. These are checks of geometry and import fidelity. The fields contain no patient or experimental observations.

## Rerun a browser export

Extract the contents of the downloaded results ZIP so `../results/parameters.json` exists. The command reads the included lossless binary mask, boundary and settings. No original fluorescence image or browser session is necessary. Replay checks the saved SHA-256 digests when present. For intentional edits, start a new analysis with the modified files.

```sh
python innervq.py --replay ../results --out verified-run
```

Check the output files numerically. Rounding and CSV number formatting can differ between implementations. Report any disagreement in classification near the cutoff with the exact masks, step, spacing and version. The web application and CLI each use a relative tolerance of 10⁻¹² with a floor of 10⁻¹² in the chosen unit for a tie.

## Measure a new field

```sh
python innervq.py --mask aligned-mask.png --boundary boundary.csv --step 1 --cutoff 12 --out mask-run
python innervq.py --image plane.tif --page 0 --channel 0 --threshold 500 --boundary boundary.csv --spacing 0.4 0.5 --step 0.4 --cutoff 6 --out calibrated-run
```

The numbers in those commands illustrate the syntax. Choose a segmentation, scale, cutoff and arc step appropriate to the acquisition and question.

- `--mask` expects an aligned grayscale PNG or black-zero TIFF plane with zero background and one positive foreground level. `--image` expects an unsigned intensity plane with an explicit inclusive threshold. For the same Otsu initialization as the browser, copy its numeric threshold. The CLI does no automatic segmentation.
- TIFF page and channel indices are zero-based. Page 1 in the browser is CLI page 0. Interleaved RGB uses channel order R, G, B. Use a single grayscale plane for 16-bit PNG. No registration, projection or physical calibration is inferred from file tags.
- `--boundary` is ordered CSV with header `x_px,y_px`. Coordinates are column, row relative to the centre of the top-left pixel at (0, 0), positive right and down. Sampling supports subpixel locations. Provide distinct vertices within the image. Repeat the first point last or specify `--closed` to close the path. Check explicitly for self-intersections and verify the correct side of a region before analysis.
- `--spacing X Y` sets horizontal and vertical spacing in micrometres per pixel. With spacing supplied, `--step` and `--cutoff` are in µm. Otherwise distances are in pixels. CSV positions `x_px,y_px` always remain pixel coordinates.

## Calculation and outputs

Compute the distance from each pixel centre to the nearest foreground centre with `scipy.ndimage.distance_transform_edt` and axis sampling (Y, X). Split arc length L into N = ceil(L / step) equal intervals, subject to rounding at integer ratios and a 50,000-interval limit. Interpolate the distance raster at each interval midpoint with bilinear interpolation. This differs from querying an exact continuous minimum to a vector trace. Coverage is 100 times the proportion of intervals at or below the cutoff. Adjacent above-cutoff intervals form one gap. A closed trace joins runs around s = 0.

| Output | Contents |
| --- | --- |
| `parameters.json` | Method identifier, software version, grid, spacing, cutoff, step, closure and provenance |
| `mask.png`, `boundary.csv` | Binary measurement input and ordered trace for replay |
| `profile.csv` | Zero-based interval index, arc midpoint s, XY position, distance, criterion, membership and border flag |
| `gaps.csv` | One-based gap ID, start and exclusive end s, length, count, wraparound, open-end and border flags |
| `gap_ecdf.csv` | Empirical cumulative fraction at each distinct gap length for all gaps and the unflagged subset |
| `summary.csv` | Total and covered arc lengths, percentage, interval and gap counts, gap lengths and border count |

Wrapped gaps cross the origin, so their end may be smaller than the start. All-above traces are one full-length gap. If no gap occurs, the maximum is 0 and the median is blank. A gap ending at an open endpoint may continue. An above-cutoff bin is border-limited when its cutoff neighbourhood extends beyond the pixel grid, including the outer half-pixel. Off-frame signal may shorten these gaps. Flagged intervals remain in the estimates.

Each gap contributes once to the empirical cumulative distribution (ECDF). Its value at a length is the fraction of gaps no longer than that length. The unflagged series excludes runs that touch an open endpoint or cross the support of the image. It is blank if all observations are flagged. This sensitivity comparison does not correct for censoring.

Repeat the analysis with plausible masks, cutoffs and step sizes. Inference requires independent specimens and a sampling plan. Pixels, paths and adjacent intervals within a field are dependent. Distances to a prediction quantify apparent spatial proximity only.

## Source and reconstruction

Jin, Y., et al. (2025). *TrkA abundance is increased in cutaneous nerves in bortezomib-induced neuropathy*. [Zenodo 15773443](https://doi.org/10.5281/zenodo.15773443), [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Cite the original dataset separately. The authors and SHA-256 checksums of the source members are listed in `reference/source.json`.

InnervQ selected one human skin field, `13421_Series001`, for a continuous boundary and visible mask. The four planes were rotated 90° counterclockwise. PGP9.5 and DAPI were pseudocolored for display only. The signal is the supplied PGP prediction. The path is the deeper of two spanning 0.5 isolines from the predicted epidermal band, oriented left to right. The signal and region predictions are unverified here. This application assigns no wound stage, diagnosis or pain outcome to the example. The [article](https://pmc.ncbi.nlm.nih.gov/articles/PMC13238710/) reports 610 nm/pixel for epifluorescence, and the TIFF reports 3.106482 pixels per µm. Until the mapping is resolved, leave this field in pixels.

To rebuild the derivatives from the original `TrkA_Split.zip` archive, download it from the Zenodo record. The optional reconstruction uses scikit-image and checks all four original file hashes before writing. Compressed images can differ between encoder versions. Compare decoded pixels and quantitative results.

```sh
python -m pip install scikit-image==0.26.0
python rebuild_reference.py /path/to/TrkA_Split.zip rebuilt
python innervq.py --mask rebuilt/mask.png --boundary rebuilt/boundary.csv --step 1 --cutoff 20 --out rebuilt-run
```

## Software

Das, A. (2026). *InnervQ* (Version 2.0.0) [Computer software]. [innervq.com](https://innervq.com/). Independent research software. Developed with AI assistance. The CLI uses NumPy, SciPy, Pillow, tifffile and imagecodecs. See `requirements.txt` for pinned versions. The reference data license applies to the credited data and adaptations. Research use only.

