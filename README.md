# Cell-type annotation and resolution

This repository contains reusable code for comparing cell-type annotations in single-cell RNA sequencing. It evaluates cluster votes and marker sets and computes conditional limits on agreement with reference categories.

## Start with the mathematical check

The core calculation needs Python 3.10 or later and uses the standard library.

```sh
python -B -m unittest -v
```

Each row of a count matrix represents one distinct retained output. Columns are reference types. Cells in one row must receive the same label. For accuracy, sum the largest permitted count in each row and divide by the number of cells. For balanced accuracy, first divide each column by its total and then average the row maxima over the number of types. An assignment attains both maxima if the maximizing labels overlap in every row. The calculator breaks ties on the primary score by maximizing the secondary score and reports the resulting loss in percentage points.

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

The checker reads saved Excel values and never writes to the workbook. It accepts both the current eight-sheet workbook and earlier layouts with one sheet per section. In the current workbook the Excel name `Table_S3A`, for example, includes one heading row and the records below it. Sheet positions can change. Preserve the names and column order, and recalculate after editing formulas.

| Sections | What the checker does |
| --- | --- |
| S3A and S3C | Compare observed voting errors with the minimum for fixed clusters. Check how the minimum changes when only vote labels remain. |
| S4D and S4E | Reconstruct membership changes and expression detection fractions. |
| S6A and S6B | Sum attainable matches before and after pooling identical names within a dataset. Keep punctuation and whitespace. |
| S7A–C | Compare within-group and across-group agreement, reconstruct adjusted Rand indices from pair counts and check subtype separation. |
| S7D | Count workflow and dataset combinations without a joint optimum. Check both losses in percentage points. |
| S7F and S7G | Compare unrestricted and candidate-restricted ceilings before and after projection onto two subtypes. |

The workbook permits internal consistency checks. Recovering the actual counts for every reference class within each output state requires the separate cell records. With `--staged`, the checker reconstructs both objectives and the voting limits from these records using exact fractions. The earliest workbook predates the pooled vote calculation. For that layout, the pooled minimum is available only with `--staged`.

## Draw supplementary figures

Install the plotting dependencies from `requirements.txt`. This command produces Figures S3–S6 and S8 and the underlying summary CSV files in a separate directory.

```sh
python -B supplement.py --book "/path/to/Supplementary Tables.xlsx" --out ../private-plots
```

For Figure S7, add `--clusters /path/to/paired_clusters.csv` or supply the staged archive described below. Its marker ranks and pairs of cluster names require the matched input lists. Use `--only S3 S5` to select figures. The layouts target the study cohorts. Keep all plot outputs and input records outside this checkout.

## Reanalyse archived predictions and redraw figures

[The reproduction guide](REPRODUCE.md) describes the full workflows and their additional inputs. The source tree includes scripts for the four mathematical groups, comparisons of eight workflows and the scGate sensitivity analysis. The scripts analyse stored predictions. They do not fit the original models or call language services.

The manuscript, supplementary workbook, per-cell records and original benchmark archives are excluded from this code release. Unit tests use small arithmetic examples. Table checks require the workbook, and reproducing the full study requires the separate author archive. The manifest contains file names and checksums only.

## Examine subtype composition and grouping by name

The first command checks whether normalising case, whitespace and leading list markers changes any group of names within a dataset. It treats synonyms as distinct. The other commands require local paired predictions staged as in the reproduction guide.

```sh
python -B population_summary.py --book "/path/to/Supplementary Tables.xlsx"
python -B population_summary.py --pairs ../annotation-run
python -B subtype_tv.py ../annotation-run
```

For the IFNB comparison the denominator for each CD16 fraction is the sum of the CD14 and CD16 counts for that workflow or the reference. The paired counts separate calls shared by both workflows from changes in either direction. An alternative input to `--pairs` is an aggregate CSV with one row per distinct combination of `truth,scanvi,scsorter` and a nonnegative integer column named `cells`.

The two-type calculation instead conditions on reference membership. With either label available in every state, the balanced accuracy ceiling equals one half of one plus the total variation distance between the two conditional distributions of outputs. `subtype_tv.py` checks this identity against the direct assignment calculation with rational arithmetic. It cannot be used as an estimate of prospective predictive performance.

`test_properties.py` enumerates every assignment for small integer matrices, including ties and forced abstention. It checks both conditional optima and the equality condition for pooling states with the same allowed labels.
