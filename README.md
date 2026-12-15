# Cell-type annotation and resolution

This repository contains reusable code for comparing cell-type annotations in single-cell RNA sequencing. It evaluates cluster votes and marker sets and computes conditional limits on agreement with reference categories.

## V49 companion code

This source distribution extends [commit 7db465174c](https://github.com/wangsaidi/single-cell-annotation-resolution/commit/7db465174c95078d97645cfb948686d0ed09f6c0), the revision cited in the manuscript. It adds workbook checks, the final figure layouts and an optional image comparison. The extra files are specific to this distribution. The source archive contains no manuscript files, study data or artwork.

### Check the tables

Extract the four submission files into a folder named `submission` beside the extracted code folder. Run the commands from the folder containing this README. You can substitute your own paths. Keep Python assertions enabled.

```sh
python -m pip install openpyxl==3.1.5
python -X utf8 -B -m unittest
python -X utf8 -B check_tables.py "../submission/Supplementary Tables.xlsx"
python -X utf8 -B audit_sensitivity.py "../submission/Supplementary Tables.xlsx"
python -X utf8 -B verify_v49.py "../submission/Supplementary Tables.xlsx"
```

`verify_v49.py` reads named ranges across all eight sheets and prints a JSON summary. It checks selected results, including the conflict between the two objectives, the IFNB monocyte comparison and the scGate counts. An unrestricted ceiling uses the reference labels for the evaluated cells. Keep this quantity separate from observed matches and from held-out relabelling results. The latter condition on the existing outputs and, for the monocyte analysis, on known membership in that population.

### Render the final figures

The plotting environment used Windows, Python 3.14.4 and Arial. Use an empty output directory outside this repository for each run.

```sh
python -m pip install -r requirements.txt
python -X utf8 -B render_v49.py --book "../submission/Supplementary Tables.xlsx" --out ../plots
python -X utf8 -B compare_figures.py --docs ../submission --figures ../plots/figures
```

| Figures | Required inputs | What the command does |
| --- | --- | --- |
| S1–S6 and S8 | Supplementary Tables.xlsx | Extracts the source tables and draws seven figures. Use `--only S3 S4` for a subset. |
| S7 | Workbook and either `--clusters FILE` or `--staged DIR` | Uses both names and ordered marker lists for the matched clusters. See the [input schema](REPRODUCE.md#setup). |
| 1–6 | `--masters DIR` containing `Figure_1.pdf` through `Figure_6.pdf`, `Figure_1.svg` and `Figure_1.vsdx` | Applies the final layouts to the approved vector masters. This step does not rerun the annotation models. |

If the additional inputs are available locally, use the following commands after [staging the archive](REPRODUCE.md#setup).

```sh
python -X utf8 -B render_v49.py --book "../submission/Supplementary Tables.xlsx" --staged ../annotation-run --masters ../masters --out ../all-plots
python -X utf8 -B compare_figures.py --docs ../submission --figures ../all-plots/figures --all
```

The optional comparison checks SHA-256 hashes against the PNGs embedded in the original Word files. Without `--all` it checks the images present in the output folder. Font substitutions, a different rendering environment or Word image recompression can change the bytes. Check numerical agreement separately with the workbook scripts. Keep all generated files, paired records and vector masters outside the repository.

## Calculation details and archived workflows

### Start with the mathematical check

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

The extended workbook includes coded, nonzero state-by-type counts. With those sections, run the additional checks from the same directory.

```sh
python -B audit_sensitivity.py "/path/to/Supplementary Tables.xlsx"
```

* S7H–J reconstructs the constrained optima, including ties, forced abstentions and a loss budget of floor(N/100) matches. It also checks the conditional expectation for finite subdivisions of a two-type comparison.
* S7L–M recomputes the adjusted Rand indices, the bounds based on coassignment frequencies and all eligible pairings. Changed rows replace the corresponding baseline counts.
* S7N–O checks how withholding each target label changes assignments for a fixed report. The block histogram separates singletons, ties at the maximum and one-vote leads. S7P checks the accounting for unsupported outputs. Reproducing split-specific outcomes requires the separate records.
* S4F–N checks count totals and directly standardised fractions against the aggregate strata. Recomputing the profile projections requires the original expression archive.

The main checker also accepts `--staged` to reconstruct the optima and voting limits from locally staged records. Older workbook editions may lack the additional counts.

## Repeat the fixed-report and expression analyses

Install the dependencies in `requirements.txt` and follow [the archive instructions](REPRODUCE.md) to create a local staged directory. These commands do not send data to a remote service or fit the original classifiers.

```sh
python -B pairing.py --staged STAGED --out outputs/pairing
python -B pairing.py --counts outputs/pairing/counts.csv --out outputs/recheck
python -B check_transfer.py --staged STAGED --out outputs/transfer
python -B monocyte_projection.py --staged STAGED
python -B paired_profiles.py --root BENCHMARK_COLLECTION --out outputs/profiles
```

The first command uses staged inputs 2 and 6. The second repeats the ranking from aggregate dyad counts alone. The third compares predictions from inputs 2 through 6, holds out reference labels within evaluation folds and checks reciprocal splits. The fixed cell reports can still depend on shared query expression or clusters. No donor-level validation is implied.

The fourth command restricts the comparison to reference monocytes within the matched IFNB subset. It compares complete AUCell candidate sets with the two subtype indicators on identical cells. The ceiling is computed both pooled and by fold. Withholding a reference label uses only other labels within that fold. Unseen outputs trigger abstention, the calibration majority or, for a complete set, a second lookup using only the two indicators. A second lookup with no remaining support also abstains. All results are conditional on monocyte membership.

For the fifth command, set `BENCHMARK_COLLECTION` to the **separate** local collection containing the original `01_*` and `02_*` directories. This needs the scANVI predictions and fold archives, scSorter predictions, dataset registry and marker archive, and the scCATCH count adapter archive. Use `--archive PATH` to specify the adapter tarball. The script checks the reconstructed matrix hashes before comparing test profiles with training means. Removing a marker list does not remove all features used by the annotation workflows.

The public repository contains code and documentation. The workbook, individual records and expression archives are external inputs. Run the checks without Python's optimisation flag. Keep generated tables local until their sharing conditions have been checked.

## Earlier supplementary plots

Use `render_v49.py` above for the manuscript layouts. The command below retains the earlier plotting workflow.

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
