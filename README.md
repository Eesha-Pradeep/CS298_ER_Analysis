# ER Analysis

Python pipeline in Thonny for standardizing heterogeneous genomic peak datasets and computing pairwise interval overlaps across `ESR1` ChIP-seq / peak files. In this version, the pipeline is split into multiple focused Python files so stages can be run and iterated on independently without re-running everything every time.

## Research Goal

This project investigates Estrogen Receptor (`ESR1`) genomic binding patterns across breast and endometrial datasets and supports broader nuclear receptor crosstalk comparisons (such as whether Estrogen Receptors occupy or compete with Glucocorticoid Receptor binding positions during cancer development).

## Overview

Earlier iterations of this project ran in **Google Colab**, where files lived under `/content`, archives were uploaded directly into the notebook session, and core data packages came pre-installed. Moving to a local **Thonny** workflow changes how paths, input folders, and dependencies behave:

- **Relative Local Paths vs. Colab `/content`:** The scripts resolve paths relative to the `.py` file's location (`__file__`, falling back to `os.getcwd()` if unsaved) and read directly from `ESR_Files/` rather than `/content/ESR_data` or auto-extracting `.zip` uploads. Make sure `ESR_Files/` sits beside the scripts and any `.gz` archives (such as `GSM1858653`) are decompressed before running.
- **Modular Multi-File Pipeline:** Rather than keeping everything in a single script, the workflow is split into separate modules (`pipeline_config.py`, `01_ingest_and_standardize.py`, `02_intersect_and_annotate.py`, and `03_bundle_outputs.py`) so you can re-run specific stages—such as pairwise overlap and annotation—without re-ingesting raw files.
- **Local Package Management:** Unlike Google Colab, Thonny's local Python environment does not ship with every scientific or spreadsheet reader library pre-configured, so dependencies must be installed explicitly into Thonny's interpreter.
- **Large File Runtime:** ChIP-seq peak and bedgraph files can be very large, so parsing raw files, merging contiguous intervals, sorting scores, and running pairwise interval comparisons across multiple datasets may take noticeable time to complete.

The pipeline cleans comment, header, and track lines, standardizes coordinates and signal scores (`chr`, `start`, `end`, `peak`, `pileup`) using `int64` types, detects and merges adjacent/contiguous genomic intervals where one row's `end` matches the next row's `start` on the same chromosome, filters each dataset to its top 5,000 peaks by `pileup`, runs pairwise genomic interval intersection checks via `funA`, writes annotated tables and intersection summaries, and bundles outputs into `esr_pipeline_outputs.zip`.

## Project Structure

- `pipeline_config.py` — Shared configuration constants (`TOP_N_PEAKS = 5000`, supported extensions), directory/file paths, and text/column/chromosome helper functions.
- `01_ingest_and_standardize.py` — Reads raw files from `ESR_Files/`, writes raw CSVs, standardizes columns and integer chromosomes, merges contiguous touching intervals when detected, assigns sequential `peak` IDs (`1..N`), and exports top-5,000 peak tables.
- `02_intersect_and_annotate.py` — Loads top-5,000 peak files, computes pairwise same-chromosome interval overlaps via `funA`, writes annotated CSVs, and outputs ordered and unique pair intersection summaries.
- `03_bundle_outputs.py` — Packages generated output folders and `.txt` summaries into `esr_pipeline_outputs.zip`.
- `ESR_Files/` — Input folder containing raw peak/signal files (`.bed`, `.txt`, `.bedgraph`, `.bdg`, `.xls`).
- `csv_output/`, `standardized_raw_data/`, `uniform_top5000/`, `annotated_top5000/` — Generated intermediate and annotated CSV outputs.
- `peak_intersections.txt`, `peak_intersections_unique.txt`, `esr_pipeline_outputs.zip` — Generated summary reports and output archive.

## Data Sources

Active input `ESR1` datasets in `ESR_Files/` are sourced from NCBI GEO:

| # | Dataset Name | GEO Accession | Original File Name |
|---|---|---|---|
| 1 | `ESR1_MCF7_EpitheliumBreast` | [GSM2736193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2736193) | `GSM2736193_Chunyan_ERa_etoh_vs_Input_peaks` |
| 2 | `ESR1_SUM44_Breast` | [GSM2670868](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2670868) | `GSM2670868_SUM44_WT_repl1_MACS` |
| 3 | `ESR1_T4FD_EpitheliumMammaryGland` | [GSM1967549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1967549) | `GSE75779_16_c_t_ER_ACCTCCAA_L004_R1_001.intersect` |
| 4 | `ESR1_LTED_Breast` | [GSM2061658](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2061658) | `GSM2061658_ERa_LTED_Darbre_peaks` |
| 5 | `ESR1_T47D_EmrbyonicStemCell_Breast` | [GSM1858653](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1858653) | `GSM1858653_GH993_T47D_ER_E2_ChIP_hg19.bedgraph.gz` |
| 6 | `ESR1_endometrioid_adenocarcinoma` | [GSM2144760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2144760) | `GSM2144760_wz152_ATCACGA_L003-s.filtered.intersect.peak` |
| 7 | `ESR1_ZR751_EmbryonicStemCell` | [GSM1858638](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1858638) | `GSM1858638_GH1010_ZR751_ER_E2_ChIP_hg19.bedgraph` |
| 8 | `ESR1_T47D_Breast` | [GSM2305316](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2305316) | `GSM2305316_LTED_noE2_peaks` |

## Notes & Dataset Curation

- **Removed `ESR1_U2OS_Bone` (`GSM641426`):** Excluded from `ESR_Files/` because the file is formatted as raw sequencing/read records rather than standard chromosome peak intervals compatible with the peak-standardization schema.
- **Removed `ESR1_LY2_Breast` (`GSM1556929`):** Excluded from `ESR_Files/` because after merging contiguous touching intervals (`prev end == curr start`), only 22 merged peaks remained.

## What This Code Does

1. **Discovers & Reads Input Files (`pipeline_config.py`, `01_ingest_and_standardize.py`):**
   - Walks `ESR_Files/` (next to the scripts) while skipping `__MACOSX` folders and `._` metadata files.
   - Supports `.bed`, `.txt`, `.bedgraph`, `.bdg`, and `.xls` (`calamine` engine with fallback and text-parser fallback for `.xls`), stripping blank lines and lines starting with `#`, `track`, or `browser`.
2. **Standardizes Schema, Merges Contiguous Peaks & Preserves Numeric Precision (`01_ingest_and_standardize.py`):**
   - Auto-detects headered files (`start`, `end`, and a `pileup` or `freq` column) vs. headerless positional files (`[0, 1, 2, 4]` or `[0, 1, 2, 3]`).
   - Strips leading `chr` prefixes (case-insensitive), keeps valid integer chromosomes, coerces `start`, `end`, and `pileup` to numeric values (`int64` for coordinates and chromosome numbers), detects and merges adjacent touching intervals on the same chromosome where `prev end == curr start`, assigns 1-based `peak` IDs, and saves intermediate tables to `csv_output/` and `standardized_raw_data/`.
3. **Filters Top 5,000 Peaks per Dataset (`01_ingest_and_standardize.py`):**
   - Sorts standardized rows descending by `pileup` and saves up to the top 5,000 rows per file to `uniform_top5000/`.
4. **Computes Pairwise Peak Overlaps & Bundles Outputs (`02_intersect_and_annotate.py`, `03_bundle_outputs.py`):**
   - Compares every pair of top-5,000 datasets on matching chromosomes (`min(start, end)` to `max(start, end)`), counting how many peaks in `df1` overlap at least one peak in `df2` and adding columns of comma-separated matching `peak` IDs (`0` if none).
   - Writes annotated tables to `annotated_top5000/`, saves ordered and unique pair counts to `peak_intersections.txt` and `peak_intersections_unique.txt`, and archives outputs in `esr_pipeline_outputs.zip` when `03_bundle_outputs.py` is run.

## Running in Thonny

1. Install the required libraries into Thonny's Python environment (`Tools -> Manage packages...` or `pip install pandas openpyxl calamine xlrd`):
   - `pandas`
   - `openpyxl` / `calamine` / `xlrd` (as needed for `.xls`/`.xlsx` support)
2. Save `pipeline_config.py`, `01_ingest_and_standardize.py`, `02_intersect_and_annotate.py`, and `03_bundle_outputs.py` in your project folder and create an `ESR_Files/` subfolder beside them containing your active peak files (decompress any `.gz` files such as `GSM1858653` first if not already extracted).
3. Run `01_ingest_and_standardize.py` first, then run `02_intersect_and_annotate.py` (and `03_bundle_outputs.py` when you want `esr_pipeline_outputs.zip`). When only tweaking intersection or annotation logic, you can re-run `02_intersect_and_annotate.py` directly using `uniform_top5000/`.