# ER Analysis

Python pipeline in Thonny for standardizing heterogeneous genomic peak datasets, lifting coordinates from `hg19` to `hg38`, computing pairwise interval overlaps across `ESR1` ChIP-seq / peak files, and splitting full GRCh38 reference `.fna` assemblies into per-chromosome FASTA files for downstream sequence/motif (`minseq`) checks[cite: 1, 2]. In this version, the pipeline is split into multiple focused Python files so stages can be run and iterated on independently without re-running everything every time[cite: 1, 2].

## Research Goal

This project investigates Estrogen Receptor (`ESR1`) genomic binding patterns across breast and endometrial datasets and supports broader nuclear receptor crosstalk comparisons (such as whether Estrogen Receptors occupy or compete with Glucocorticoid Receptor binding positions during cancer development).

## Overview

Earlier iterations of this project ran in **Google Colab**, where files lived under `/content`, archives were uploaded directly into the notebook session, and core data packages came pre-installed. Moving to a local **Thonny** workflow changes how paths, input folders, and dependencies behave:

- **Relative Local Paths vs. Colab `/content`:** The scripts resolve paths relative to the `.py` file's location (`__file__`, falling back to `os.getcwd()` if unsaved) and read directly from `ESR_Files/` (or a single `.fna` file placed in the project/script folder) rather than `/content/ESR_data` or auto-extracting `.zip` uploads[cite: 1, 2]. Make sure `ESR_Files/` sits beside the scripts and any `.gz` archives (such as `GSM1858653`) are decompressed before running[cite: 1, 2].
- **Modular Multi-File Pipeline:** Rather than keeping everything in a single script, the workflow is split into separate modules (`pipeline_config.py`, `01_ingest_and_standardize.py`, `02_intersect_and_annotate.py`, and `03_bundle_outputs.py`) alongside a `.fna` chromosome-splitting script so you can re-run specific stages—such as pairwise overlap, annotation, or chromosome FASTA extraction—without re-ingesting raw files[cite: 1, 2].
- **Local Package Management:** Unlike Google Colab, Thonny's local Python environment does not ship with every scientific, liftover, sequence, or spreadsheet reader library pre-configured, so dependencies (`certifi`, `liftover`, `calamine`, and the other required packages) must be installed explicitly into Thonny's interpreter[cite: 2].
- **Large File Runtime:** ChIP-seq peak, bedgraph, and multi-FASTA GRCh38 `.fna` files (~3 GB each) can be very large, so lifting coordinates, parsing raw files, merging contiguous intervals, sorting scores, running pairwise interval comparisons, or streaming `.fna` assemblies may take noticeable time to complete[cite: 1, 2].

The pipeline cleans comment, header, and track lines, standardizes coordinates and signal scores (`chr`, `start`, `end`, `peak`, `pileup`) using `int64` types, lifts coordinates from `hg19` to `hg38` via `liftover` (dropping unmapped or cross-chromosome intervals), detects and merges adjacent/contiguous genomic intervals where one row's `end` matches the next row's `start` on the same chromosome, filters each dataset to its top 5,000 peaks by `pileup`, runs pairwise genomic interval intersection checks via `funA`, writes annotated tables and intersection summaries, and bundles outputs into `esr_pipeline_outputs.zip`[cite: 1, 2].

A companion FASTA-splitting script discovers whichever single `.fna` file is placed in the script directory—using the **GCF NCBI RefSeq assembly file** (`GCF_000001405.40_GRCh38.p14_genomic.fna`) from [NCBI Datasets `GCF_000001405.40`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/) rather than the `GCA_` GenBank assembly file—filters for primary assembly chromosomes and mitochondrial DNA (`"primary assembly"` excluding `"unlocalized"`/`"unplaced"`, plus `"mitochondrion, complete genome"`), and writes individual per-chromosome `.fna` files into `chromosomes_fna/` for peak sequence slicing and `minseq` matching.

## Project Structure & File Placement

```text
<project_folder>/
├── pipeline_config.py                    # Shared config constants (TOP_N_PEAKS, hg19->hg38, paths) & text/chr helpers
├── 01_ingest_and_standardize.py          # Ingests ESR_Files/, lifts hg19->hg38, merges contiguous bins, exports top 5,000
├── 02_intersect_and_annotate.py          # Computes pairwise same-chr overlaps via funA & writes intersection summaries
├── 03_bundle_outputs.py                  # Bundles output folders and summary .txt files into esr_pipeline_outputs.zip
├── parser.py                               # Finds the single .fna file in this folder & splits primary chrs into chromosomes_fna/
├── GCF_000001405.40_GRCh38.p14_genomic.fna  # Place the GCF NCBI RefSeq .fna file directly in the script folder (do not place GCA_ here)
├── ESR_Files/                            # Place raw input peak/signal files (.bed, .txt, .bedgraph, .bdg, .xls) here
├── csv_output/                           # Generated intermediate CSVs from raw input files
├── standardized_raw_data/                # Generated hg38-standardized tables (int64 chr/start/end/pileup + peak ID)
├── uniform_top5000/                      # Generated top 5,000 peaks per dataset sorted descending by pileup
├── annotated_top5000/                    # Generated top-5,000 tables annotated with pairwise overlap counts & peak IDs
├── chromosomes_fna/                      # Generated per-chromosome FASTA files (chr1.fna..chr22.fna, chrX.fna, chrY.fna, chrM.fna)
├── peak_intersections.txt                # Generated ordered pairwise intersection counts
├── peak_intersections_unique.txt           # Generated unique pair intersection counts
└── esr_pipeline_outputs.zip              # Generated archive created by 03_bundle_outputs.py
```

Where to store each file:
- **Python scripts (`pipeline_config.py`, `01_ingest_and_standardize.py`, `02_intersect_and_annotate.py`, `03_bundle_outputs.py`, and the chromosome-splitting script):** Store all `.py` files together in the same main project folder[cite: 1, 2].
- **Raw peak/signal files (`GSM*`, `.bed`, `.txt`, `.bedgraph`, `.bdg`, `.xls`):** Store inside `ESR_Files/` in the main project folder (decompress any `.gz` files first)[cite: 1, 2].
- **Reference genome `.fna` file (`GCF_000001405.40_GRCh38.p14_genomic.fna`):** Download from [NCBI Datasets `GCF_000001405.40`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/), select the **GCF NCBI RefSeq assembly** file (not the `GCA_` GenBank file), and place that single `.fna` file directly in the main project folder alongside the scripts so the splitter can auto-detect it without a hardcoded filename.
- **Generated folders & files (`csv_output/`, `standardized_raw_data/`, `uniform_top5000/`, `annotated_top5000/`, `chromosomes_fna/`, `peak_intersections*.txt`, `esr_pipeline_outputs.zip`):** Created automatically in the main project folder when you run the scripts[cite: 1, 2].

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

Reference chromosome/assembly sequences come from [NCBI Datasets `GCF_000001405.40`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/), using the **GCF NCBI RefSeq assembly** `.fna` file (`GCF_000001405.40_GRCh38.p14_genomic.fna`) to provide `GRCh38` / `hg38` sequences for slicing lifted peak intervals and checking `minseq` matches.

## Notes & Dataset Curation

- **Removed `ESR1_U2OS_Bone` (`GSM641426`):** Excluded from `ESR_Files/` because the file is formatted as raw sequencing/read records rather than standard chromosome peak intervals compatible with the peak-standardization schema.
- **Removed `ESR1_LY2_Breast` (`GSM1556929`):** Excluded from `ESR_Files/` because after merging contiguous touching intervals (`prev end == curr start`), only 22 merged peaks remained.

## What This Code Does

1. **Discovers & Reads Input Files (`pipeline_config.py`, `01_ingest_and_standardize.py`):**
   - Walks `ESR_Files/` (next to the scripts) while skipping `__MACOSX` folders and `._` metadata files[cite: 2].
   - Supports `.bed`, `.txt`, `.bedgraph`, `.bdg`, and `.xls` (`calamine` engine with fallback and text-parser fallback for `.xls`), stripping blank lines and lines starting with `#`, `track`, or `browser`[cite: 1, 2].
2. **Standardizes Schema, Lifts `hg19` -> `hg38`, Merges Contiguous Peaks & Preserves Numeric Precision (`01_ingest_and_standardize.py`):**
   - Auto-detects headered files (`start`, `end`, and a `pileup` or `freq` column) vs. headerless positional files (`[0, 1, 2, 4]` or `[0, 1, 2, 3]`)[cite: 1, 2].
   - Strips leading `chr` prefixes (case-insensitive), keeps valid integer chromosomes, coerces `start`, `end`, and `pileup` to numeric values (`int64` for coordinates and chromosome numbers), lifts intervals from `hg19` to `hg38` (dropping unmapped intervals or intervals spanning different chromosomes), detects and merges adjacent touching intervals on the same chromosome where `prev end == curr start`, assigns 1-based `peak` IDs, and saves intermediate tables to `csv_output/` and `standardized_raw_data/`[cite: 1, 2].
3. **Filters Top 5,000 Peaks per Dataset (`01_ingest_and_standardize.py`):**
   - Sorts standardized rows descending by `pileup` and saves up to the top 5,000 rows per file to `uniform_top5000/`[cite: 2].
4. **Computes Pairwise Peak Overlaps & Bundles Outputs (`02_intersect_and_annotate.py`, `03_bundle_outputs.py`):**
   - Compares every pair of top-5,000 datasets on matching chromosomes (`min(start, end)` to `max(start, end)`), counting how many peaks in `df1` overlap at least one peak in `df2` and adding columns of comma-separated matching `peak` IDs (`0` if none).
   - Writes annotated tables to `annotated_top5000/`, saves ordered and unique pair counts to `peak_intersections.txt` and `peak_intersections_unique.txt`, and archives outputs in `esr_pipeline_outputs.zip` when `03_bundle_outputs.py` is run.
5. **Splits the GCF RefSeq `.fna` Assembly into Per-Chromosome Files (`chromosomes_fna/`):**
   - Automatically detects the single `.fna` file in the script directory (the **GCF NCBI RefSeq assembly** file from `https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/`) without hardcoding its filename.
   - Matches primary assembly chromosomes (`"primary assembly"` excluding `"unlocalized"` and `"unplaced"`) and mitochondrial sequence (`"mitochondrion, complete genome"`), writing individual `chr<label>.fna` files into `chromosomes_fna/` for peak sequence slicing and `minseq` matching.

## Running in Thonny

1. Install the required libraries into Thonny's Python environment (`Tools -> Manage packages...` or `pip install pandas openpyxl calamine xlrd certifi liftover biopython`):
   - `pandas`
   - `openpyxl`
   - `calamine`
   - `xlrd`
   - `certifi`
   - `liftover`
   - `biopython`[cite: 2]
   - `openpyxl`
2. Set up your project folder:
   - Save `pipeline_config.py`, `01_ingest_and_standardize.py`, `02_intersect_and_annotate.py`, `03_bundle_outputs.py`, and the chromosome-splitting script in your project folder[cite: 1, 2].
   - Create `ESR_Files/` beside the scripts and put your active peak files inside (decompressing any `.gz` files such as `GSM1858653` first)[cite: 1, 2].
   - Download from [NCBI Datasets `GCF_000001405.40`](https://www.ncbi.nlm.nih.gov/datasets/genome/GCF_000001405.40/), select the **GCF NCBI RefSeq assembly** file (`GCF_000001405.40_GRCh38.p14_genomic.fna`), and place that single `.fna` file directly in the project folder next to the scripts.
3. Run `01_ingest_and_standardize.py` first, then run `02_intersect_and_annotate.py` (and `03_bundle_outputs.py` when you want `esr_pipeline_outputs.zip`, or the chromosome-splitting script when generating `chromosomes_fna/`)[cite: 2]. When only tweaking intersection or annotation logic, you can re-run `02_intersect_and_annotate.py` directly using `uniform_top5000/`.