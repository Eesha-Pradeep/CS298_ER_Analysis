# ER Analysis

Python scripts in Google Colab for comparing genomic binding peak intervals across Estrogen Receptor (ERα) and Glucocorticoid Receptor (GR) datasets in MCF7 and MCF10A cells.

## Research Goal

This analysis investigates whether there is high genomic overlap between Estrogen Receptor (ER) binding sites in breast cancer cells (**MCF7**) and Glucocorticoid Receptor (GR) binding sites in non-tumorigenic mammary epithelial cells (**MCF10A**). Strong overlap supports the hypothesis that during cancer development, ER occupies genomic binding positions normally bound by GR, preventing GR from attaching at those loci.

## Overview

The repository evolves from a baseline chromosome-level interval comparison and 3-way Venn diagram analysis into a full end-to-end Google Colab pipeline that extracts `.zip` archives, standardizes heterogeneous peak files (`.bed`, `.txt`, `.bedgraph`, `.bdg`, `.xls`) with `int64` numeric coordinates to avoid spreadsheet numeric parsing and 15-digit rounding limits, filters top-5,000 peaks by score, annotates pairwise peak overlaps via `funA`, writes summary reports, and bundles outputs into `esr_pipeline_outputs.zip`.

## Data Sources

Input `ESR1` peak and signal datasets are sourced from NCBI GEO (see `sources.txt` for full details):

| # | Dataset Name | GEO Accession | Original File Name |
|---|---|---|---|
| 1 | `ESR1_MCF7_EpitheliumBreast` | [GSM2736193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2736193) | `GSM2736193_Chunyan_ERa_etoh_vs_Input_peaks` |
| 2 | `ESR1_SUM44_Breast` | [GSM2670868](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2670868) | `GSM2670868_SUM44_WT_repl1_MACS` |
| 3 | `ESR1_T4FD_EpitheliumMammaryGland` | [GSM1967549](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1967549) | `GSE75779_16_c_t_ER_ACCTCCAA_L004_R1_001.intersect` |
| 4 | `ESR1_LTED_Breast` | [GSM2061658](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2061658) | `GSM2061658_ERa_LTED_Darbre_peaks` |
| 5 | `ESR1_T47D_EmrbyonicStemCell_Breast` | [GSM1858653](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1858653) | `GSM1858653_GH993_T47D_ER_E2_ChIP_hg19.bedgraph.gz` |
| 6 | `ESR1_LY2_Breast` | [GSM1556929](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1556929) | `GSM1556929_ER_LY2_Veh_02_treat_pileup.bedgraph.gz` |
| 7 | `ESR1_endometrioid_adenocarcinoma` | [GSM2144760](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2144760) | `GSM2144760_wz152_ATCACGA_L003-s.filtered.intersect.peak` |
| 8 | `ESR1_ZR751_EmbryonicStemCell` | [GSM1858638](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1858638) | `GSM1858638_GH1010_ZR751_ER_E2_ChIP_hg19.bedgraph` |
| 9 | `ESR1_U2OS_Bone` | [GSM641426](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM641426) | `GSM641426_ER_E2_sorted.txt` |
| 10 | `ESR1_T47D_Breast` | [GSM2305316](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2305316) | `GSM2305316_LTED_noE2_peaks` |

## What This Code Does

### 1. Archive Extraction & File Discovery
- Clears and recreates working output folders (`extracted_esr_data/`, `csv_output/`, `standardized_raw_data/`, `uniform_top5000/`, `annotated_top5000/`) and waits for `.zip` file stability before extraction.
- Locates `.zip` archives in the working directory and under `ESR_data/`, extracts them into `extracted_esr_data/`, and skips `__MACOSX` folders, `._` metadata files, and duplicate filenames.

### 2. Schema Standardization & Numeric Precision (`int64`)
- Reads `.bed`, `.txt`, `.bedgraph`, `.bdg`, and `.xls` files (with a text-parser fallback for `.xls`), strips blank lines and lines starting with `#`, `track`, or `browser`, and saves raw CSVs to `csv_output/`.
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