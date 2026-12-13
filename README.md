# Cell-type annotation and resolution

This repository accompanies *Mathematical principles and limits of cell-type annotation in single-cell transcriptomics*. It contains code for comparing annotations, evaluating cluster votes and marker sets, and computing limits on agreement with reference categories.

## Start with the mathematical check

The core calculation needs Python 3.10 or later and uses the standard library.

```sh
python -B -m unittest -v
```

Each row of a count matrix represents one distinct retained output. Columns are reference types. Cells in one row must receive the same label. For accuracy, sum the largest permitted count in each row and divide by the number of cells. For balanced accuracy, first divide each column by its total and then average the row maxima over the number of types. The two objectives can select different assignments.

```python
from resolution import ceilings

# Arithmetic example with two outputs and two reference types.
print(ceilings([[2, 1], [8, 0]]))
print(ceilings([[2, 1], [8, 0]], allowed=[[1], []]))
```

An empty list of allowed labels forces abstention and leaves the cell in the denominator. Scores are exact fractions. These maxima use evaluation labels retrospectively. Predictive accuracy on unseen samples requires separate evaluation.

## Check the calculations from the supplementary workbook

With the workbook accompanying the manuscript, run the following commands from the repository root.

```sh
python -m pip install openpyxl==3.1.5
python -B check_tables.py "/path/to/Supplementary Tables.xlsx"
```

The checker reads cached worksheet values locally and leaves the input unchanged. It raises an error if a checked identity fails.

| Worksheets | Calculation |
| --- | --- |
| S11 and S13 | Decompose observed voting errors into the minimum imposed by the partition and excess errors from label choice. |
| S14 and S15 | Compare the best label per cluster with one label per exact name within each dataset. |
| S20–S22 | Contrast within-group and across-group agreement, reconstruct adjusted Rand indices from pair counts, and check subtype separation. |
| S25 and S26 | Recalculate unrestricted and candidate-restricted ceilings before and after projecting full sets onto two subtypes. |
| S27 and S28 | Check membership changes and expression detection fractions. |

## Reanalyse archived predictions and redraw figures

[The reproduction guide](REPRODUCE.md) describes the full workflows and their additional inputs. The source tree includes scripts for the four mathematical groups, comparisons of eight workflows and the scGate sensitivity analysis. The scripts analyse stored predictions. They do not fit the original models or call language services.

The manuscript, supplementary workbook, per-cell records and original benchmark archives are excluded from this code release. Unit tests use small arithmetic examples. Table checks require the workbook, and reproducing the full study requires the separate author archive. The manifest contains file names and checksums only.
