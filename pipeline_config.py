'''
Holds paths, constants, and shared parsing/normalization helpers used across the pipeline.
'''

import io
import os
import pandas as pd

# Resolve script directory so Thonny works regardless of current working directory
try:
    SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
except NameError:
    SCRIPT_DIR = os.getcwd()

TOP_N_PEAKS = 5000
SUPPORTED_TEXT_EXTS = (".bed", ".txt", ".bedgraph", ".bdg")

# Input and output paths relative to the script location
DATA_DIR = os.path.join(SCRIPT_DIR, "ESR_Files")
CSV_OUT_DIR = os.path.join(SCRIPT_DIR, "csv_output")
STD_RAW_DIR = os.path.join(SCRIPT_DIR, "standardized_raw_data")
UNIFORM_DIR = os.path.join(SCRIPT_DIR, "uniform_top5000")
ANNOTATED_DIR = os.path.join(SCRIPT_DIR, "annotated_top5000")

SUMMARY_TXT_PATH = os.path.join(SCRIPT_DIR, "peak_intersections.txt")
UNIQUE_TXT_PATH = os.path.join(SCRIPT_DIR, "peak_intersections_unique.txt")
OUTPUT_ZIP_PATH = os.path.join(SCRIPT_DIR, "esr_pipeline_outputs.zip")


def read_genomic_text(file_path):
    """Strip blank lines and comment/track/browser headers, then parse delimited rows."""
    kept_lines = []
    with open(file_path, "r", encoding="utf-8", errors="replace") as f:
        for line in f:
            stripped = line.strip()
            if not stripped or stripped.startswith(("#", "track", "browser")):
                continue
            kept_lines.append(line)

    cleaned_text = "".join(kept_lines)
    if not cleaned_text.strip():
        return pd.DataFrame()

    # Default to tab-delimited; fall back to whitespace if parsed into one column
    df = pd.read_csv(io.StringIO(cleaned_text), sep="\t")
    if df.shape[1] == 1 and " " in kept_lines[0].strip():
        df = pd.read_csv(io.StringIO(cleaned_text), sep=r"\s+")
    return df


def find_pileup_column(columns):
    """Return the first column whose name indicates pileup or frequency."""
    for col in columns:
        col_clean = str(col).strip().lower()
        if "pileup" in col_clean or "freq" in col_clean:
            return col
    raise ValueError(f"Could not find a pileup/frequency column in: {list(columns)}")


def normalize_chr_series(series):
    """Remove leading 'chr' prefixes (case-insensitive) and outer whitespace."""
    cleaned = series.astype(str).str.strip()
    return cleaned.str.replace(r"^chr", "", regex=True, case=False).str.strip()