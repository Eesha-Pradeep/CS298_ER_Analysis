# ER Analysis

A Python script for comparing genomic binding peak intervals between MCF7 and MCF10A datasets and counting overlapping peaks per chromosome in Google Colab.

## Research Goal

This analysis investigates whether there is high genomic overlap between Estrogen Receptor (ER) binding sites in breast cancer cells (**MCF7**) and Glucocorticoid Receptor (GR) binding sites in non-tumorigenic mammary epithelial cells (**MCF10A**). Strong overlap supports the hypothesis that during cancer development, ER occupies genomic binding positions normally bound by GR, preventing GR from attaching at those loci.

## Overview

This initial version loads tab-delimited peak interval files for MCF7 (`cis_GR_CS_MCF7_s1_peaks.txt`) and MCF10A (`cis_GR_CS_MCF10A_s1_peaks.txt`), filters the top 5,000 MCF10A peaks by frequency score (`freq`), and identifies overlapping intervals between the two datasets across naturally ordered chromosomes (`chr1`–`chr22`, `chrX`, etc.).

## What This Script Does

1. **Loads Peak Datasets:** Reads headerless, tab-separated peak files into `pandas` DataFrames with standardized columns: `chr`, `start`, `end`, `peak`, and `freq`.
2. **Filters Top Peaks:** Sorts the MCF10A dataset in descending order by `freq` and selects the top 5,000 peaks (`mcf10a_top`).
3. **Finds Overlapping Intervals:** Merges MCF7 and top-5,000 MCF10A peaks on matching chromosomes (`chr`) and filters for intervals that share at least one base position:
   $$\text{start}_1 \le \text{end}_2 \quad \text{and} \quad \text{start}_2 \le \text{end}_1$$
4. **Counts Overlaps per Chromosome:**
   * Deduplicates overlapping MCF7 peak IDs (`peak_7`) to count how many unique MCF7 peaks overlap at least one top-5,000 MCF10A peak per chromosome.
   * Sorts chromosomes in natural order (`chr1`, `chr2`, ..., `chrX`) and prints per-chromosome counts, total overlapping MCF7 peaks, and total overlapping peak pairs.

## Running in Google Colab

1. Open a new notebook in [Google Colab](https://colab.research.google.com/).
2. In the left sidebar, click the **Files** (folder) icon and upload `cis_GR_CS_MCF7_s1_peaks.txt` and `cis_GR_CS_MCF10A_s1_peaks.txt` into the default `/content` session directory. *(Wait until the upload spinners finish completely before running the cell.)*
3. Paste the script into a code cell (`pandas` is pre-installed in Colab) and click **Run**.
