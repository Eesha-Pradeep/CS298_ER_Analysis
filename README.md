# ER Analysis

Python scripts in Google Colab for comparing genomic binding peak intervals across Estrogen Receptor (ERα) and Glucocorticoid Receptor (GR) datasets in MCF7 and MCF10A cells.

## Research Goal

This analysis investigates whether there is high genomic overlap between Estrogen Receptor (ER) binding sites in breast cancer cells (**MCF7**) and Glucocorticoid Receptor (GR) binding sites in non-tumorigenic mammary epithelial cells (**MCF10A**). Strong overlap supports the hypothesis that during cancer development, ER occupies genomic binding positions normally bound by GR, preventing GR from attaching at those loci.

## Overview

The repository starts with a baseline chromosome-level interval comparison between MCF7 and top-5,000 MCF10A peaks, expands to a 3-way peak overlap and Venn diagram analysis across **GR MCF7**, **top-5,000 GR MCF10A**, and **ERα**, adds per-peak overlap count annotations (`*_modified.txt`), and scales to batch-standardizing multi-format peak files (`ESR_data`) into uniform top-5,000 CSV tables.

## Data Sources

Input peak datasets are sourced from NCBI GEO (see `sources.txt` for full links):

- **ER MCF7 (`ERMCF7.txt`):** [GSM2736193](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2736193)
- **GR MCF10A (`GRMCF10A.txt`):** [GSM2735378](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2735378)
- **GR MCF7 (`GRMCF7.txt`):** [GSM1858619](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM1858619)

## What This Code Does

### 1. Baseline MCF7 vs. Top-5,000 MCF10A Overlap
1. **Loads Peak Datasets:** Reads headerless, tab-separated peak files into `pandas` DataFrames with columns: `chr`, `start`, `end`, `peak`, and `freq`.
2. **Filters Top Peaks:** Sorts MCF10A peaks in descending order by `freq` and selects the top 5,000 peaks.
3. **Finds Overlapping Intervals:** Matches intervals on the same chromosome (`chr`) that overlap by at least one base position:
   $$\text{start}_1 \le \text{end}_2 \quad \text{and} \quad \text{start}_2 \le \text{end}_1$$
4. **Counts Overlaps per Chromosome:** Deduplicates overlapping MCF7 peaks (`peak_7`), orders chromosomes naturally (`chr1`, `chr2`, ..., `chrX`), and prints per-chromosome counts, total overlapping MCF7 peaks, and total overlapping pairs.

### 2. 3-Way GR & ERα Peak Overlap (`venn3` Analysis)
1. **Loads & Filters Datasets:** Reads `GRMCF7.txt` and `GRMCF10A.txt` (filtered to the top 5,000 peaks by `freq`), plus `ERMCF7.txt` (`chr`, `start`, `end`, skipping `#` comment lines).
2. **Computes Interval Overlaps (`has_overlap`):** Flags whether each peak in a reference dataset overlaps at least one peak in a comparison dataset on the same chromosome.
3. **Partitions Regions & Plots Venn Diagram:** Calculates exclusive and shared peak counts across **GR MCF7**, **GR MCF10A (top 5,000)**, and **ERα**, prints the region counts dictionary, and plots an unweighted 3-way Venn diagram using `matplotlib-venn`.

### 3. Per-Peak Overlap Count Annotation (`*_modified.txt`)
1. **Standardizes Input Filenames:** Renames raw GEO/peak filenames (`cis_GR_CS_MCF7_s1_peaks.txt`, `cis_GR_CS_MCF10A_s1_peaks.txt`, and `GSM2736193_Chunyan_ERa_etoh_vs_Input_peaks.txt`) to `GRMCF7.txt`, `GRMCF10A.txt`, and `ERMCF7.txt`.
2. **Flags Top-5,000 `GRMCF10A` Peaks:** Adds an `in_top5000` boolean column to `GRMCF10A` while keeping the full dataset intact for annotation.
3. **Counts Overlaps & Exports Modified Files:** Computes per-row overlap counts (`n_overlap_<dataset>`) against each of the other two datasets, adds a `1`/`0` `overlap_both` flag, and exports `GRMCF7_modified.txt`, `GRMCF10A_modified.txt`, and `ERMCF7_modified.txt`.

### 4. Batch Peak Standardization & Top-5,000 Filtering (`ESR_data`)
1. **Walks Input Directory:** Traverses `ESR_data` for `.bed`, `.txt`, and `.xls` files (with an Excel-to-tab-delimited fallback) and saves intermediate raw CSVs to `csv_output/`.
2. **Auto-Detects Schemas:** Checks whether files contain `start`/`end` headers or use headerless positional columns (`[0, 1, 2, 4]`), mapping score columns (`pileup` or `freq`) to a unified `pileup` column.
3. **Filters & Exports Top 5,000 Peaks:** Preserves clean string chromosome labels (`chr1`, `chrX`, etc.), filters numeric `pileup` scores, sorts descending, and saves the top 5,000 peaks per file to `uniform_top5000/`.

## Running in Google Colab

1. Open a new notebook in [Google Colab](https://colab.research.google.com/).
2. In the left sidebar, click the **Files** (folder) icon and upload your input files (`GRMCF7.txt`, `GRMCF10A.txt`, and `ERMCF7.txt`,