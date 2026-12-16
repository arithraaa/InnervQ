# Measuring a tissue edge in InnervQ

[Open the inspector](https://innervq.com/workbench/) · [Python options and file formats](CLI.md) · [Compare registered nerve and vessel masks](VALIDATION.md)

## What is being measured?

Choose a signal mask and an ordered path along an anatomical boundary. InnervQ samples that path at regularly spaced midpoints and looks up the distance to the nearest foreground pixel centre. At a cutoff of 10 µm, for example, a gap is a continuous portion of the path that stays more than 10 µm from the mask. Its length follows the path. The 10 µm value is illustrative.

The output depends on staining, section orientation, segmentation and where the boundary is drawn. It measures geometry in a 2D field. It does not count individual nerve endings or estimate pain.

## Open and check an image

1. In **Open image**, choose a TIFF or PNG. The browser processes the file locally. Use an 8-bit or 16-bit unsigned plane, a binary mask or interleaved RGB. Split unsupported microscope formats into registered planes without changing the pixel grid. The browser limit is 128 MiB per file and 8,388,608 pixels per plane.
2. Select the page or color channel carrying the nerve marker. Check the acquisition log for channel, Z and time. A TIFF page might be a different focal plane. A single measurement uses one 2D signal plane.
3. Choose **Set scale**. Enter X and Y spacing in µm/px. Confirm any suggested values against the acquisition settings, including binning or resizing. If you cannot establish the spacing, keep the field in pixels. If a 50 µm bar spans 100 original image pixels, its horizontal spacing is 0.5 µm/px. Verify vertical spacing separately.
4. Inspect the overlay. For an intensity image, the initial Otsu split uses raw values. A pixel exactly at the threshold is included. Set a documented threshold or import a registered binary mask with zero background and a single nonzero foreground level. Inspect apparent breaks in faint staining and isolated bright debris.
5. Draw a path, select a contour from a filled region mask, or import an ordered CSV. Use the same anatomical convention across specimens. A DAPI image can help locate tissue, but isolated nuclei do not define a continuous anatomical boundary.

Opening a new plane can reset settings. Check the displayed units, mask and path before export.

## Boundary CSV

The origin is the centre of the top-left pixel. X increases to the right and Y increases downward. Coordinates stay in pixels even for calibrated results. Here is a 100-pixel horizontal line in a field at least 101 pixels wide and 33 pixels high.

```csv
x_px,y_px
0,32
100,32
```

Use distinct ordered vertices. Repeat the first vertex at the end only for a closed loop. Do not join disconnected edges. Region contours are extracted at 0.5 with four-connected foreground. Inspect the chosen contour, especially when the region contains holes or touches the frame.

## Interpret and reproduce the result

- **Distance cutoff** sets the maximum distance classified as near signal. **Max. arc step** limits the separation between sampled positions. Both use the active distance unit.
- **Within cutoff** is the fraction of the traced arc classified as near. A large number of short gaps can merge into a smaller number of long gaps when signal is removed.
- **Flags** mark intervals reaching open ends or affected by limited image support. Preserve these flags. Compare the length distribution with and without flagged runs.
- **Export results** saves the binary signal mask, trace, configuration and tables. Retain the original acquisition and analysis choices separately. Review the ZIP and any exported view as research data.

For an independent rerun, extract the result and use `python innervq.py --replay ../results --out replay-run`. Check units and counts in `summary.csv` and individual samples in `profile.csv`.

## Check measurements before comparing groups

Identify a set of fields in advance. Keep calibration, channel choices, anatomical conventions, exclusions and thresholds in the analysis record. Compare with independently traced annotations on the same registered grid. Separate the fields used for parameter selection from those used to assess performance. A repeat calculation with the same mask checks numerical reproducibility. Agreement with independent annotations addresses a different question.

Each field contains many related positions. Treat the specimen or other prespecified biological unit as the unit of replication. Keep wound stage, specimen identifiers and clinical annotations in the appropriate research record.

## Public reference

[Human skin field 13421_Series001](reference/source.json) uses PGP9.5 and epidermal predictions from [Jin et al.](https://doi.org/10.5281/zenodo.15773443). The source TIFF implies about 0.322 µm/px. The [paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC13238710/) reports 0.610 µm/px for epifluorescence. The relationship between these scales remains unresolved. The preset therefore reports pixels.

The image comes from a neuropathy study. It has no wound stage or pain annotation in InnervQ. The two synthetic presets check the measurement on known geometry. The names of those presets describe the simulated examples.
