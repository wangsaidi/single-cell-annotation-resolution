# Reproducing the comparisons

Start with the [workbook checks](README.md#check-the-workbook). They use saved counts and paired cluster records and do not require the private record archive. The [rendering commands](README.md#render-the-figures) use the figures and sections in the current article. This guide distinguishes those checks from reconstruction of the original records.

Run commands from the code checkout unless a section specifies another directory. The example paths match the [directory layout](README.md#set-up-a-local-copy). Replace the paths with your own if you downloaded the files separately. Keep Python assertions enabled. Use a fresh destination outside the checkout for every run. Install the full dependencies with `python -m pip install -r requirements.txt` before running plotting or archive workflows.

## Reviewer inputs

### Workbook

Use the original `Supplementary Tables.xlsx`. Keep all eight sheets together. The checkers locate tables by Excel name, so sorting, removing rows or changing columns can invalidate a comparison. In particular, S7Q uses one-based set indices from S7F. The scripts read the workbook in place and print their results to the terminal.

| Sections | Checks available from the workbook |
| --- | --- |
| S1A and S2A | Method and dataset registry coverage |
| S3A–C | Observed voting errors and conditional minimum errors under different reporting rules |
| S4B and S4D–N | Population membership, detection fractions and profile summaries by stratum |
| S5C | Counts of reference types and candidate calls |
| S6A–E | Name pooling, reference composition of four IFNB clusters, and paired names and ranked markers for Figure S7 |
| S7A–D and S7H–M | Pair counts, adjusted Rand indices, constrained assignments and pairing statistics |
| S7F–G and S7Q–T | Complete candidate sets, projections, fold-specific ceilings and calibration |
| S7N–P | Effects of withholding reference labels and unsupported outputs |
| S8E–F | Counts and checks for the gate sensitivity analysis |

To obtain the IFNB comparison with individual fold and repeat matrices, run

```sh
python -X utf8 -B replay_monocytes.py "../Supplementary Tables.xlsx" --details
```

The replay uses S7F, S7G, S7Q and S7T. It reconstructs each complementary half from count differences. Compare the calculated summaries with S7R and S7S. A retrospective ceiling selects labels with access to the evaluated reference. Calibration selects labels from a separate set of labelled cells within the same fold, conditional on the existing reports. Neither procedure tests transfer to new donors.

### Paired cluster records in Table S6E

Figure S7 reads the Excel named range `Table_S6E` on sheet `S6_Names` in `Supplementary Tables.xlsx`. Its first row contains the column headings. Each subsequent row represents a cluster shared by the two naming workflows. The table contains no individual cell identifiers.

| Field | Meaning |
| --- | --- |
| `dataset_id`, `cluster` | Together identify one cluster in one dataset |
| `n_cells` | Number of cells assigned to that cluster |
| `AICellType`, `GPTCelltype` | Exact returned names, including any punctuation and trailing spaces |
| `AICellType_clusters_per_name`, `GPTCelltype_clusters_per_name` | Number of clusters in this dataset given the same exact name by that workflow |
| `aic_marker_genes`, `gpt_marker_genes` | Ordered marker names separated by the pipe character |
| `ordered_markers_equal`, `marker_sets_equal` | Equality of the ordered lists and of the unordered sets, respectively |
| `shared_top10` | Size of the intersection of the two marker sets |

Keep the original strings intact. The reader uses dataset IDs from S2A and checks the name groups and cell totals against S6B, marker agreement against S6C, and cluster sizes for the four IFNB examples against S6D. It recomputes the ordered and unordered comparisons from the gene lists. The text value `False` means that the comparison failed.

Run the following command to draw only Figure S7.

```sh
python -X utf8 -B render_v49.py --book "../Supplementary Tables.xlsx" --only S7 --out ../plots-clusters
```

For legacy input only, `--clusters` can override S6E with a UTF-8 comma-separated file containing the same twelve columns. This option is unnecessary for the supplied workbook.

### Main figure masters

The optional layout step uses eight files from the same original layout set, `Figure_1.pdf` through `Figure_6.pdf`, `Figure_1.svg` and `Figure_1.vsdx`. Run it independently of the workbook with

```sh
python -X utf8 -B render_v49.py --masters "../Review inputs/masters" --out ../plots-main
```

These inputs precede the final layout pass. The finished PDFs have different coordinates and text groupings and cannot be substituted. The scripts move existing plot regions and preserve the original data marks. This is a check of presentation. Recomputing the analyses underlying those panels requires the corresponding tables or records. Reviewers without the masters can still run the workbook analyses and reproduce all eight supplementary figures using the workbook alone.

## Archived predictions

Only follow this section if you have authorised access to the separate analysis archive. Individual predictions, count matrices and original benchmark inputs are outside this repository. For anonymous review, request any additional material through the editor. Readers can use the lead contact listed in the article. Keep any access restrictions attached to the source records.

### Stage the records

Replace `../author-inputs.zip` with the path to the supplied archive. Do not use a ZIP of the code repository. The loader checks each specified member against `input_manifest.json` before staging it. The checks apply to member contents, so the outer archive may be renamed. Executable Python comes from the checkout. The loader does not execute code supplied in the archive.

```sh
python -X utf8 -B stage_archive.py "../author-inputs.zip" ../annotation-run
python -X utf8 -B check_tables.py "../Supplementary Tables.xlsx" --staged ../annotation-run
```

The second command compares workbook summaries with archived cell records. It matches test identifiers and reference categories across methods and reconstructs voting, pooling and the two assignment objectives. To reconstruct the pairs from the private archive instead of reading Table S6E, add `--staged ../annotation-run` to the Figure S7 command. The two optional overrides, `--clusters` and `--staged`, are mutually exclusive.

### Analyse matched reports

Run from the code checkout after staging.

```sh
python -X utf8 -B pairing.py --staged ../annotation-run --out ../pairing
python -X utf8 -B pairing.py --counts ../pairing/counts.csv --out ../pairing-recheck
python -X utf8 -B check_transfer.py --staged ../annotation-run --out ../transfer
python -X utf8 -B monocyte_projection.py --staged ../annotation-run
python -X utf8 -B population_summary.py --pairs ../annotation-run
python -X utf8 -B subtype_tv.py ../annotation-run
```

- `pairing.py` computes pair counts from the staged records or repeats the ranking using the aggregate counts file.
- `check_transfer.py` matches stored outputs, withholds reference labels within folds and checks reciprocal splits.
- `monocyte_projection.py` uses the matched reference monocytes to compare complete candidate sets with the two membership indicators. It evaluates pooled and fold-specific limits and fallback rules for unseen reports.
- `population_summary.py` reports changes in monocyte membership. It can also read a CSV with counts in `cells` for each distinct combination of `truth`, `scanvi` and `scsorter`.
- `subtype_tv.py` checks the binary balanced accuracy ceiling against the total variation identity using exact arithmetic.

### Rebuild archive diagnostics

Run the following two commands from the directory created by the staging step.

```sh
cd ../annotation-run
python -X utf8 -B scGate/reproduce.py --tables-only
python -X utf8 -B src/reanalyse.py
```

The first recomputes the scGate sensitivity tables. The second builds the archive workbook in `output/`, checks cached formulas and compares reconstructed results against saved diagnostics in `checks/`. The archive uses earlier sheet numbering. Use the main checkout's workbook checkers with the current supplement for the manuscript tables.

| Staged script | Purpose |
| --- | --- |
| `src/verify_results.py` | Matched predictions, agreement, voting and assignment constraints |
| `src/resolution.py` | Relabelling bounds, subtype comparisons and population counts |
| `src/verify_narrative.py` | Selected numerical contrasts |
| `scGate/rank_check.py` | Rank and threshold sensitivity before smoothing |
| `scGate/analyse.py` | Training settings, held-out calls and bounds for incomplete membership information |

### Earlier drawing workflows

These commands also run from the staged directory. They reproduce the archived drawing workflows. For publication layouts use the main figure masters and current workbook as described above.

| Output | Command |
| --- | --- |
| Figure 1 and method details | `python -X utf8 -B figures/fig1/src/draw.py` |
| Figures 2–6 | `python -X utf8 -B figures/fig2/draw.py`, replacing `fig2` with the desired figure directory |
| Figures S1 and S2 | `python -X utf8 -B scGate/reproduce.py` |

The staging step updates the evidence for panels 2a1 and 6b2 through `matched_bounds.py` and `resolution.py`. Their source tables are `figures/fig2/source_data/A1_voting.csv` and `figures/fig6/source_data/B_objectives.csv`. Figure 1 is schematic and uses the paired marker audit for the cluster example. The original drawing script requires Windows, Arial, Cambria and ReportLab. Optional editable Visio export also requires Microsoft Visio and `pywin32` on Windows. After the Figure 1 drawing step, run from the staged directory

```sh
cd figures/fig1
python -X utf8 -B src/visio_export.py temp/Figure_1_scene.json temp/Figure_1.vsdx temp/proof.pdf
python -X utf8 -B src/visio_export.py temp/Supplementary_method_detail_scene.json temp/methods.vsdx temp/methods.pdf
```

## Expression analysis and original benchmark inputs

Return to the code checkout. The expression comparison requires a separate collection with the original `01_*` and `02_*` directories. Supply the location of that collection instead of the example path.

```sh
python -X utf8 -B paired_profiles.py --root "../benchmark-collection" --out ../profiles
```

This step needs the scANVI predictions and fold archives, scSorter predictions and marker archive, the dataset registry and the scCATCH count adapter archive. Supply `--archive PATH` to override the adapter tarball location. The script verifies reconstructed matrix hashes before comparing held-out profiles with training means. Excluding markers from this comparison does not remove all features used to obtain the original annotations.

For additional source checks by the archive diagnostics, set `BENCHMARK_ROOT` to the benchmark collection directory before running the staged analysis. To reconstruct the scGate inputs from the original runs in a fresh staged directory, run `python -X utf8 -B scGate/reproduce.py --extract PROJECT_ROOT --tables-only` there. Replace `PROJECT_ROOT` with the parent of the first `benchmark` directory in the original project.
