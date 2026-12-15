# Reproducing the archived comparisons

For the V49 workbook checks and final figure layouts, start with the [quick start](README.md#v49-companion-code). The commands below describe the archived analyses and earlier figure outputs. The original Figure 1 drawing script uses the Arial and Cambria font files in the Windows Fonts directory. Its optional Visio export also requires a local Visio installation and `python -m pip install pywin32==312` on Windows.

The `workflows` directory contains the analysis and drawing scripts for the study. It does not contain the private author archive, source benchmark, prediction records, expression values, manuscript, or publication artwork. The scripts check expected cohort sizes and aggregate results. Some fixed annotations, ordering rules and thresholds are specific to these cohorts.

Use the steps below only if you have a local copy of the author archive. The archive remains private. Do not commit it, the staged directory, the plot exports, or any of the regenerated source tables. The scripts work offline once their Python dependencies are installed. They use saved outputs and make no live language model calls.

## Setup

The analysis environment used Python 3.14.4. Run these commands from the repository root with a fresh environment. Replace the archive path with your local file. The destination must be empty or absent and outside the checkout.

```shell
python -m pip install -r requirements.txt
python -B stage_archive.py /path/to/Author_materials_V8.zip ../annotation-run
python -B check_tables.py "/path/to/Supplementary Tables.xlsx" --staged ../annotation-run
python -B supplement.py --book "/path/to/Supplementary Tables.xlsx" --staged ../annotation-run --out ../private-plots
cd ../annotation-run
```

The second Python command compares the displayed summary measures with the held-out cell records. It matches test IDs and reference categories across methods, reconstructs the pooling of vote labels within each dataset, and checks both objectives from distinct recorded outputs. The third command renders S3–S8. For S7 the staged Figure 5 marker audit supplies the ordered lists. The cluster-level records supply the corresponding names. Keep the archived strings exact.

The supplementary plotting script also accepts a separately provided paired cluster CSV. It needs one row per matched cluster, with columns `dataset_id`, `cluster`, `n_cells`, `AICellType`, `GPTCelltype`, `aic_marker_genes`, `gpt_marker_genes`, `ordered_markers_equal`, `marker_sets_equal` and `shared_top10`. Marker lists use the pipe character as separator. The study-specific cohort sizes identify the dataset in the input audit. Duplicate sizes are rejected.

The loader verifies the listed inputs against `input_manifest.json` before writing any of them. It copies Python scripts from this checkout. It never runs scripts from the private archive. The file name of the archive may vary. The checks apply to individual members so unrelated editorial changes can be made without updating the manifest. Keep Python assertions enabled for all runs.

## Numerical checks

From the newly staged directory, run

```shell
python -B scGate/reproduce.py --tables-only
python -B src/reanalyse.py
```

The first command checks the four scGate cohorts and recomputes the sensitivity tables. The second rebuilds the original archive workbook in `output/`, verifies the cached formulas, recomputes agreement, membership and reporting limits, and compares the resulting tables in `checks/` with saved diagnostics. The workbook uses the local template for the earlier tables and the saved tabular inputs for the additional worksheets. The input workbook acts as a reference for the analysis tests. The checks compare paired records within each evaluation subset. This archive workflow retains the older sheet numbering. Pass the current workbook explicitly to the top-level checker for the consolidated tables.

| Script | Function |
|---|---|
| `src/verify_results.py` | Paired predictions, reference measurements, ARI, voting errors and label constraints |
| `src/resolution.py` | Exact relabelling bounds, subtype comparisons and population counts |
| `src/verify_narrative.py` | Verification of selected numerical comparisons |
| `scGate/rank_check.py` | Rank and threshold sensitivity before neighbourhood smoothing |
| `scGate/analyse.py` | Training settings, matched held-out calls and bounds for unknown memberships |

For optional checks against the full original benchmark, set the environment variable `BENCHMARK_ROOT` to the original project's `benchmark/benchmark` directory before running the analysis. Without that external directory, direct checks of source code line ranges, original name keys and full-cohort expression records are skipped. To extract scGate inputs directly from original runs, use a fresh staging directory and run `python -B scGate/reproduce.py --extract /path/to/original/project --tables-only`. That path points to the parent of the first `benchmark` directory.

## Plotting

Each command uses paths relative to the staged directory. The standalone scripts generate local figures and, where relevant, source tables. Result figures use Arial. Verify label spacing after font changes. The separate alignment and collision inspection tools used during editorial review are omitted. The original figure data and checks are retained locally in the author archive.

| Output | Command |
|---|---|
| Fig. 1 and method detail | `python -B figures/fig1/src/draw.py` |
| Fig. 2 | `python -B figures/fig2/draw.py` |
| Fig. 3 | `python -B figures/fig3/draw.py` |
| Fig. 4 | `python -B figures/fig4/draw.py` |
| Fig. 5 | `python -B figures/fig5/draw.py` |
| Fig. 6 | `python -B figures/fig6/draw.py` |
| Figs. S1 and S2 | `python -B scGate/reproduce.py` |

The staging step updates the local evidence entries for panels 2a1 and 6b2. Panel 2a1 shows individual and voted errors alongside the two conditional minima. Panel 6b2 shows how much balanced accuracy is lost when accuracy is maximized. Both calculations use `matched_bounds.py` and `resolution.py`. Their intermediate results are saved as `figures/fig2/source_data/A1_voting.csv` and `figures/fig6/source_data/B_objectives.csv`.

Figure 1 uses the local paired marker audit for the example cluster. The remainder of its geometry is schematic. The script requires Windows, Arial and Cambria fonts, and ReportLab. To export editable Visio documents, install pywin32 and use Windows with the Visio desktop application. From the staged directory run

```shell
cd figures/fig1
python -B src/visio_export.py temp/Figure_1_scene.json temp/Figure_1.vsdx temp/proof.pdf
python -B src/visio_export.py temp/Supplementary_method_detail_scene.json temp/methods.vsdx temp/methods.pdf
```

For figures 2–6, the archived evaluation conditions and layout choices are fixed. Never interpret the conditional ceilings as achieved model accuracy. Counts of separated cell pairs and counts of correctly named cells have different denominators.
