# InnervQ

Measure the distance from a traced tissue edge to the nearest nerve-positive pixel. InnervQ reports the fraction of the edge within a chosen distance and the location and length of every gap beyond it.

[Open the browser tool](https://innervq.com/) · [Image guide](GUIDE.md) · [Python CLI](CLI.md) · [Citation](CITATION.cff)

This repository contains the Python command-line implementation, its tests, the public reference inputs and user documentation. The CLI can replay a browser analysis from the exported mask and boundary.

## Run the reference field

From this directory, use Python 3.12 and a clean virtual environment.

```sh
python3.12 -m venv .venv
source .venv/bin/activate
python -m pip install -r requirements.txt
python -m unittest -v test_innervq test_samples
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
