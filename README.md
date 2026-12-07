# ER Analysis

Python scripts in Google Colab for comparing genomic binding peak intervals across Estrogen Receptor (ERα) and Glucocorticoid Receptor (GR) datasets in MCF7 and MCF10A cells.

## Research Goal

This analysis investigates whether there is high genomic overlap between Estrogen Receptor (ER) binding sites in breast cancer cells (**MCF7**) and Glucocorticoid Receptor (GR) binding sites in non-tumorigenic mammary epithelial cells (**MCF10A**). Strong overlap supports the hypothesis that during cancer development, ER occupies genomic binding positions normally bound by GR, preventing GR from attaching at those loci.

## Overview

The repository evolves from a baseline chromosome-level interval comparison and 3-way Venn diagram analysis into a full end-to-end Google Colab pipeline that extracts `.zip` archives, standardizes heterogeneous peak files (`.bed`, `.txt`, `.bedgraph`, `.bdg`, `.xls`) with `int64` numeric coordinates to avoid spreadsheet numeric parsing and 15-digit rounding limits, filters top-5,000 peaks by score, annotates pairwise peak overlaps via `funA`, writes summary reports, and bundles outputs into `esr_pipeline_outputs.zip`.

## Data Sources

Input peak datasets are sourced from NCBI GEO (see `sources.txt` for full links):

- **ER MCF7 (`ERMCF7.txt`):** [GSM2736193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2736193)
- **GR MCF10A (`GRMCF10A.txt`):** [GSM2735378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2735378)
- **GR MCF7 (`GRMCF7.txt`):** [GSM1858619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1858619)

## What This Code Does

### 1. Archive Extraction & File Discovery
- Clears and recreates working output folders (`extracted_esr_data/`, `csv_output/`, `standardized_raw_data/`, `uniform_top5000/`, `annotated_top5000/`) and waits for `.zip` file stability before extraction.
- Locates `.zip` archives in the working directory and under `ESR_data/`, extracts them into `extracted_esr_data/`, and skips `__MACOSX` folders, `._` metadata files, and duplicate filenames.

### 2. Schema Standardization & Numeric Precision (`int64`)
- Reads `.bed`, `.txt`, `.bedgraph`, `.bdg`, and `.xls` files (with a text-parser fallback for `.xls`), strips blank lines and `#` / `track` / `browser` header lines, and saves raw CSVs to `csv_output/`.
- Auto-detects headered files (`start` and `end` columns plus a `pileup` or `freq` column) vs. headerless positional files (`[0, 1, 2, 4]` or `[0, 1, 2, 3]`).
- Normalizes chromosome labels by stripping leading `chr` prefixes, keeps integer chromosomes, casts coordinates and peak IDs to `int64` to avoid spreadsheet numeric parsing and 15-digit precision limits, assigns 1-based `peak` numbers, and writes `standardized_raw_data/` plus top-5,000 `pileup` tables to `uniform_top5000/`.

### 3. Pairwise Peak Intersection & Annotation (`funA`)
- Compares every pair of top-5,000 files on matching chromosomes (`min(start, end)` to `max(start, end)`), counting how many peaks in `df1` overlap at least one peak in `df2` and recording semicolon-delimited matching peak IDs (`0` if none).
- Saves annotated tables to `annotated_top5000/`, writes full and unique pair counts to `peak_intersections.txt` and `peak_intersections_unique.txt`, and packages all outputs into `esr_pipeline_outputs.zip`.

### 4. Earlier Exploratory Scripts (Baseline & 3-Way Venn)
- **Baseline MCF7 vs. Top-5,000 MCF10A Overlap:** Counts overlapping intervals across naturally ordered chromosomes (`chr1`–`chr22`, `chrX`).
- **3-Way GR & ERα Venn Analysis:** Computes exclusive and shared peak counts across **GR MCF7**, **top-5,000 GR MCF10A**, and **ERα** and plots an unweighted 3-way Venn diagram via `matplotlib-venn`.

## Running in Google Colab

1. Open your notebook in [Google Colab](https://colab.research.google.com/).
2. In the left **Files** sidebar, upload your `.zip` archive or peak files (`ESR_data/` folder or standalone files) into `/content` and wait for upload spinners to finish.
3. Run the pipeline cell (`pandas` is pre-installed in Colab; `matplotlib-venn` is only needed if running the earlier 3-way Venn script) and download `esr_pipeline_outputs.zip` from `/content` when finished.