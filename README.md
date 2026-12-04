# ER Analysis

Python scripts in Google Colab for comparing genomic binding peak intervals across Estrogen Receptor (ERα) and Glucocorticoid Receptor (GR) datasets in MCF7 and MCF10A cells.

## Research Goal

This analysis investigates whether there is high genomic overlap between Estrogen Receptor (ER) binding sites in breast cancer cells (**MCF7**) and Glucocorticoid Receptor (GR) binding sites in non-tumorigenic mammary epithelial cells (**MCF10A**). Strong overlap supports the hypothesis that during cancer development, ER occupies genomic binding positions normally bound by GR, preventing GR from attaching at those loci.

## Overview

The repository starts with a baseline chromosome-level interval comparison between MCF7 and top-5,000 MCF10A peaks (`cis_GR_CS_MCF7_s1_peaks.txt` and `cis_GR_CS_MCF10A_s1_peaks.txt`) and expands to a 3-way peak overlap and Venn diagram analysis across **GR MCF7** (`GRMCF7.txt`), **top-5,000 GR MCF10A** (`GRMCF10A.txt`), and **ERα** (`ERMCF7.txt`).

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

## Running in Google Colab

1. Open a new notebook in [Google Colab](https://colab.research.google.com/).
2. In the left sidebar, click the **Files** (folder) icon and upload your input files (`GRMCF7.txt`, `GRMCF10A.txt`, and `ERMCF7.txt` for the 3-way analysis) into `/content`. *(Wait until the upload spinners finish completely before running cells.)*
3. Ensure required packages are available (`pandas` and `matplotlib` are pre-installed in Colab; the 3-way script installs `matplotlib-venn` via `!pip install -q matplotlib-venn`), then run the cell.
