# Nerve–vessel mask comparison

Use [the local browser tool](https://innervq.com/mask-comparison/) or `innervq_validate.py` for two registered sets of nerve and vessel masks. The tissue guides are held fixed. Test one field at a time and keep reader identity, tracing procedures and instrument settings in a separate study record.

## Run the supplied example

Install the dependencies in [README.md](README.md). Download the [analysis ZIP](https://innervq.com/evidence/InnervQ-validation.zip) and extract it to a directory called `checks` beside the script. It contains the original prediction, an alternative centerline, the fixed vessel mask, both tissue guides, and the source-replay code.

```sh
python -m unittest -v test_mask_comparison
python innervq_validate.py --pred-nerve checks/example/nerve.png --pred-vessel checks/example/vessel.png --ref-nerve checks/example/skeleton.png --ref-vessel checks/example/vessel.png --sub checks/example/sub.png --epi checks/example/epi.png --reference-kind skeleton --cutoff-px 20 --border-margin 20
```

The signed quantities use prediction minus comparison in percentage points (pp). In field 95121_Series002, 218 of 43,298 eligible vessel pixels were near the original nerve prediction. With its centerline, 160 were near. The unadjusted shift is +0.134 pp. Subtracting a separately recomputed local reference gives a shift of −0.175 pp. All counts use the entire image regardless of the selected display crop.

## Bound sensitivity to the vessel outline

With four registered binary masks, compute the smallest and largest local difference allowed by a specified vessel overlap and band width. This is an adversarial check. It cannot measure reader accuracy. Choose a new directory name for the two hypothetical masks.

```sh
python -m unittest -v test_outline
python innervq_outline.py --nerve checks/example/nerve.png --vessel checks/example/vessel.png --sub checks/example/sub.png --epi checks/example/epi.png --width-px 1 --min-dice 0.990 --save-masks extremes
cd checks
python outline_study.py
python check_outline.py
```

At 1 px, only eligible sites sharing a side with an opposite vessel label can change. The original outline defines the band once. Add `--fixed-area` to keep the original eligible vessel count. Additions and deletions may be far apart. The solver recomputes the vessel weights in the local reference and rescores both output masks. The [analysis ZIP](https://innervq.com/evidence/InnervQ-validation.zip) includes the derivation, a 151-field replay, the plan and an independent optimality check.

At eligible vessel Dice ≥ 0.990 per field with a 1 px band and variable area, the mean remained negative (−1.635 to −0.439 pp). Both signs were possible for 19 individual fields. Enlarging the band to 4 px allowed a positive mean only if area could change at this Dice setting. The bounds are conditional on fixed nerve and tissue predictions. They do not tell us which mask is correct or how often a reader would change the sign.

## Supply an independent reference

All six masks must have the same pixel spacing, orientation, registration and shape. Use a single grayscale PNG or TIFF plane with values of zero and one foreground code (1, 255 or 65535). Verify the tissue guides, alignment and tracing provenance independently.

| Reference type | Use |
| --- | --- |
| `manual` | Independent human tracings of nerves and vessels in this field |
| `alternative` | Another segmentation |
| `skeleton` | Derived centerline or thinning sensitivity |
| `synthetic` | Artificial input with known geometry |

A vessel pixel is eligible inside the subepidermal guide, outside epidermis and outside the excluded border. It counts as near if a nerve pixel anywhere in the field is within the inclusive pixel-center distance. The local reference combines the near fractions in each 256 px square and 20 px depth band, weighted by the number of eligible vessel pixels. Local difference equals observed minus local reference. A cutoff larger than the margin is sensitive to unseen signal beyond the image.

Dice is reported on the entire grid and inside eligible tissue. If both masks are empty, Dice is undefined. No eligible vessels makes the rate undefined. No nerve signal with eligible vessels gives zero proximity. Missing epidermis prevents depth matching. Undefined results appear as null in JSON. The two component shifts average both orders of changing the nerve and vessel masks. They sum to the observed shift. The historical `gt_proximity_pct` key means comparison rate and must be interpreted with `reference_kind`.

## Evidence and limits

The [notebook](InnervQ.ipynb) compares whole-tissue, depth and local references, demonstrates the registered mask calculation, and reproduces field replacement and donor-weighted analyses. Its default run uses public tables and examples. The linked replay packages contain scripts for processing the underlying archives.

* [Jin et al., TrkA](https://doi.org/10.5281/zenodo.15773443) supplied model predictions. The eligible fields have no independent manual nerve–vessel labels in this analysis.
* [Jin, TRPV1](https://doi.org/10.5281/zenodo.14651374) supplied a second set of tissue and nerve predictions for testing field choice. It lacks the paired vessel mask. Source folders have no verified participant mapping.
* [Restrepo et al., human skin atlas](https://doi.org/10.5281/zenodo.16795569) supplied cell annotations and spatial coordinates for a different assay. The [study](https://doi.org/10.1038/s41588-026-02552-8) describes the tissue and cell labeling. The centroid analysis cannot assess the accuracy of the skin masks.
* [CCM-Seg, Qiao et al.](https://doi.org/10.5281/zenodo.18779434) supplied repeated corneal nerve annotations. Reader agreement is specific to that tissue and task.

The microscopy and atlas source data and adaptations above use [CC BY 4.0](https://creativecommons.org/licenses/by/4.0/). Refer to the archive README for transformations and source filenames. Cite the original studies and [InnervQ](CITATION.cff) separately. The analyses are exploratory and have no clinical validation.

## Wound RNA

The final study section of the notebook checks published cell labels and aggregate RNA counts from human skin. [Download the source scripts, accession list, checksums and counts](https://innervq.com/evidence/InnervQ-wound-marker.zip) to replay the analysis from four GEO series. The [wound analysis](https://innervq.com/wound-healing/) reports results separately for single cells, spatial spots and bulk samples. RNA recovery cannot establish nerve density or validate a microscopy mask.
