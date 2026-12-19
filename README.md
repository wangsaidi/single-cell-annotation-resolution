# Cell-type annotation and resolution

This repository provides code for comparing single-cell annotations, measuring the agreement that a fixed report permits, and checking how a reporting rule changes cell-type recovery. The scripts use saved predictions. They run locally without calling language models or fitting the original annotation workflows.

## Choose a starting point

| Available inputs | What you can check |
| --- | --- |
| Public code alone | Test the mathematical routines on small examples and compute bounds for your own count matrices. |
| Code and `Supplementary Tables.xlsx` | Check the reported aggregates, replay the IFNB monocyte comparison and draw Figures S1–S6 and S8. |
| Workbook and `Data S1.csv` | Draw all eight supplementary figures, including the marker and cluster-name analysis in Figure S7. |
| Original vector masters | Apply the final layout to Figures 1–6. This optional step repositions existing artwork. |
| Separate archived records | Reconstruct matched groups from individual predictions and examine split membership. Expression-profile calculations require the original count collection as well. |

The public checkout contains code and documentation. Obtain the workbook and cluster CSV from the supplementary files supplied with the article or through the review system. For anonymous review, use the files made available through the editorial system. Route missing file requests through the handling editor to preserve anonymity. The [reproduction guide](REPRODUCE.md) lists the inputs for each additional analysis.

## Set up a local copy

Use the commit identified in the article's data and code availability statement. A Git checkout records its exact identifier with `git rev-parse HEAD`. For a downloaded source archive, select that commit before downloading. Script names are retained for compatibility across releases.

Run the commands from the directory containing this README with Python assertions enabled. The examples assume this layout. Substitute your own paths if the journal renames or separates the files.

```text
project/
  GitHub/                 code checkout and current working directory
  Supplementary Tables.xlsx
  Review inputs/
    Data S1.csv           paired cluster records for S7
    masters/              optional original vector inputs
```

Use a fresh Python environment. The arithmetic examples require Python 3.10 or later. The full plotting environment used Windows, Python 3.14.4 and Arial. Dependencies for all analyses and plots are pinned in `requirements.txt`.

## Test the mathematics

These tests use the Python standard library.

```sh
python -X utf8 -B -m unittest -v test_resolution test_properties test_relabelling
```

A row of a count matrix represents cells with the same retained output. Each column represents a reference type. A relabelling rule assigns a single label to each row. To maximise accuracy, sum the largest permitted count per row and divide by the total number of cells. For balanced accuracy, divide each column by its total first, sum the row maxima and divide by the number of types. One assignment reaches both optima exactly when the optimal labels for the two objectives overlap in every row.

```python
from resolution import ceilings

# Two illustrative outputs and two reference types.
print(ceilings([[2, 1], [8, 0]]))
print(ceilings([[2, 1], [8, 0]], allowed=[[1], []]))
```

An empty set of allowed labels forces abstention. Its cells remain in the denominator. Scores are exact fractions. These ceilings use the evaluated cells' reference labels retrospectively. The held-out checks below address a different question, how many matches other labelled cells can recover from fixed outputs.

## Check the workbook

Install the workbook reader and run the tests and checks. The scripts read saved cell values without editing the workbook. Keep named ranges such as `Table_S3A`, their headings, column order and cached formula results intact.

```sh
python -m pip install openpyxl==3.1.5
python -X utf8 -B -m unittest -v
python -X utf8 -B check_tables.py "../Supplementary Tables.xlsx"
python -X utf8 -B audit_sensitivity.py "../Supplementary Tables.xlsx"
python -X utf8 -B verify_v49.py "../Supplementary Tables.xlsx"
python -X utf8 -B replay_monocytes.py "../Supplementary Tables.xlsx"
python -X utf8 -B population_summary.py --book "../Supplementary Tables.xlsx"
```

| Script | Scope |
| --- | --- |
| `check_tables.py` | Checks voting and pooling, changes in population membership, marker detection, pair counts, objective conflicts and the effect of restricting labels. |
| `audit_sensitivity.py` | Reconstructs constrained optima, conditional expectations, pairing statistics and leave-one-out accounting. Checks aggregate expression summaries against the strata used for standardisation. |
| `verify_v49.py` | Reads named sections across the eight sheets and prints a JSON summary of selected checks. |
| `replay_monocytes.py` | Recomputes the conditional IFNB comparison from aggregate counts. |
| `population_summary.py --book` | Checks the effect of normalising case, spaces and leading list markers on cluster-name grouping. |

### Interpret the IFNB replay

Table S7F gives counts by complete AUCell candidate set and by its projection onto the CD14 and CD16 indicators. An indicator records membership in the set. A cell positive for CD16 and negative for CD14 may still have other candidates. Counting unique calls therefore requires the complete set.

Table S7G checks the pooled membership patterns. Table S7Q retains the fold of each set. For each repetition, subtract the first-half counts in S7T from the corresponding S7Q totals to recover the second half. The replay uses these aggregate records to compare ceilings, leave-one-out calibration and reciprocal half-splits. Each calibration comparison conditions on known monocyte membership and fixed outputs. Recovering the identities of the cells assigned to each split requires the separate cell records.

## Render the figures

Install the plotting dependencies. Use a new or empty output directory outside the checkout for each run.

```sh
python -m pip install -r requirements.txt
python -X utf8 -B render_v49.py --book "../Supplementary Tables.xlsx" --out ../plots-workbook
python -X utf8 -B render_v49.py --book "../Supplementary Tables.xlsx" --clusters "../Review inputs/Data S1.csv" --out ../plots-supplement
```

The first command after installation skips S7. The second draws S1–S8. Choose either command based on available inputs. Add `--only S3 S4` to request a subset. Outputs include PNGs and PDFs under `figures/` and extracted tables under `source_data/` within the chosen destination. See the [cluster CSV specification](REPRODUCE.md#cluster-csv) for S7.

The optional command below also applies the main-figure layouts. It requires the [original masters](REPRODUCE.md#main-figure-masters) used before the layout step.

```sh
python -X utf8 -B render_v49.py --book "../Supplementary Tables.xlsx" --clusters "../Review inputs/Data S1.csv" --masters "../Review inputs/masters" --out ../plots-all
```

### Optional image comparison

If the original Word files are also available, place `Manuscript.docx` and `Supplementary Figures.docx` alongside the workbook. The first command checks the supplementary PNGs present in the output folder. The second requires all fourteen PNGs.

```sh
python -X utf8 -B compare_figures.py --docs .. --figures ../plots-supplement/figures
python -X utf8 -B compare_figures.py --docs .. --figures ../plots-all/figures --all
```

These checks compare image bytes with the PNGs embedded in Word. Font substitution, platform differences or image recompression in Word can change the bytes. Use the numerical checks separately to establish agreement with the workbook.

## Reanalyse the archived records

The [reproduction guide](REPRODUCE.md) covers the separate archive, analysis scripts, expression inputs and earlier drawing workflows. Keep data, artwork, generated tables and any local review files outside the checkout.
