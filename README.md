# InnervQ

InnervQ measures distances between labeled structures in two-dimensional images. Compare vessel pixels with nearby nerve staining, test how a second set of masks changes the result, or trace gaps along a tissue edge.

[Research figures](https://innervq.com/) · [Boundary workbench](https://innervq.com/workbench/) · [Image guide](GUIDE.md) · [Python CLI](CLI.md) · [Citation](CITATION.cff)

## Reproduce the spatial analyses

As skin heals, do the nerves that restore sensation grow back along new blood vessels? [Human tissue studies](https://pubmed.ncbi.nlm.nih.gov/21616974/) motivate the question. The 151 images analyzed here come from a separate [neuropathy study](https://doi.org/10.5281/zenodo.15773443) with no linked wound stages. They let us test how the choice of comparison tissue and vessel outlines affects a proximity measurement.

The same masks gave a mean difference of +1.63 percentage points (pp) against whole tissue and −1.04 pp after matching by depth and location. Even the most favorable vessel edits along a 1 px band left the latter mean below zero when eligible Dice was at least 0.990 in every field. In 19 individual fields the sign could change. [See the limits for all 18 settings](https://innervq.com/evidence/validation/outline_summary.csv).

[Run InnervQ in Colab](https://colab.research.google.com/github/arithrad7-netizen/InnervQ/blob/main/InnervQ.ipynb) or download the [notebook](InnervQ.ipynb). The default run uses embedded public measurements and needs no image upload. For sensitive images, run the CLI locally or use the browser tool.

| Analysis | Question | Reproduction files |
| --- | --- | --- |
| [Nerves and vessels](https://innervq.com/) | Does the result depend on the tissue chosen for comparison? | [151 fields and regional counts](https://innervq.com/evidence/InnervQ-proximity.zip) |
| [Mask comparison](https://innervq.com/mask-comparison/) | Does a second pair of registered masks change proximity? | [Python instructions](VALIDATION.md) · [Script](innervq_validate.py) |
| [Vessel outlines](VALIDATION.md#bound-sensitivity-to-the-vessel-outline) | How far could the estimate move under a specified edit rule? | [Python solver](innervq_outline.py) · [Exhaustive tests](test_outline.py) · [Field results](https://innervq.com/evidence/validation/outline_fields.csv) |
| [Field replacement](https://innervq.com/field-choice/) | Does an area match persist in other images from the same folders? | [Two-archive tables and code](https://innervq.com/evidence/InnervQ-validation.zip) |
| [Human skin atlas](https://innervq.com/skin-atlas/) | How sensitive is a separate cell-neighborhood estimate to the reference? | [Section measurements, source replay and tests](https://innervq.com/evidence/InnervQ-validation.zip) |

The skin masks are predictions. The example compares a nerve mask with its own centerline. The independent atlas measures cell positions. Paired manual tracings of nerves and vessels in skin are still needed for a direct accuracy check.

## Run the reference field

From this directory, use Python 3.12 and a clean virtual environment.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v test_innervq test_samples test_mask_comparison test_outline
python innervq.py --mask reference/mask.png --boundary reference/boundary.csv --step 1 --cutoff 20 --out reference-run
```

On Windows, use `py -3.12 -m venv .venv` followed by `.venv\Scripts\Activate.ps1` in PowerShell. Use a new output directory for each run.

Check `reference-run/summary.csv` against the expected values for this one field.

| Measure | Result |
| --- | ---: |
| Arc length | 3,412.28 px |
| Arc within 20 px of signal | 33.64% |
| Above-cutoff intervals | 16 |
| Longest observed gap | 448.91 px |

The longest interval touches the end of the trace. It could extend outside the measured path. The [source record](reference/source.json) explains why this field uses pixels.

## Reproduce your own measurement

Choose **Export results** in the browser. Extract the ZIP to a separate directory and supply its path to the CLI.

```sh
python innervq.py --replay ../results --out replay-run
```

For new inputs, see [the guide](GUIDE.md) for channel selection, calibration, mask review and trace conventions. The [CLI reference](CLI.md) describes options, formulas, output columns and failure cases.

## Report an issue

[Report a bug](https://github.com/arithrad7-netizen/InnervQ/issues/new?template=bug_report.yml) or [check existing issues](https://github.com/arithrad7-netizen/InnervQ/issues). Use a synthetic preset or a minimal artificial image to demonstrate the problem. Keep specimen images, clinical information, filenames, local paths and result archives out of public issues.

## Data and citation

The human skin example uses predicted masks and a boundary derived from [Jin et al., 2025](https://doi.org/10.5281/zenodo.15773443), distributed under [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). InnervQ rotated the images and masks 90° counterclockwise and extracted the deeper full-width epidermal contour. Cite the dataset separately. The data license applies to those assets.

Das, A. (2026). *InnervQ* (Version 2.0.0) [Computer software]. https://innervq.com/

Independent research software by Arithra Das. Developed with AI assistance. Research use only. A gap in staining alone cannot establish loss of innervation, pain or a treatment effect.
