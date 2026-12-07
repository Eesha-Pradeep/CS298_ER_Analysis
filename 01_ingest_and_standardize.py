import os
import shutil
import pandas as pd

from pipeline_config import (
    CSV_OUT_DIR,
    DATA_DIR,
    STD_RAW_DIR,
    SUPPORTED_TEXT_EXTS,
    TOP_N_PEAKS,
    UNIFORM_DIR,
    find_pileup_column,
    normalize_chr_series,
    read_genomic_text,
)


def reset_dirs(folders):
    """Recreate stage output folders so stale files do not linger."""
    for folder in folders:
        if os.path.exists(folder):
            shutil.rmtree(folder)
        os.makedirs(folder, exist_ok=True)


def load_raw_file(full_path, ext):
    """Load supported genomic text or Excel/text-disguised .xls files into a DataFrame."""
    if ext in SUPPORTED_TEXT_EXTS:
        return read_genomic_text(full_path)
    if ext == ".xls":
        try:
            return pd.read_excel(full_path, engine="calamine")
        except ImportError:
            return pd.read_excel(full_path)
        except Exception:
            return read_genomic_text(full_path)
    return None


def is_contiguous_bin_format(df):
    """Check whether consecutive rows on the same chromosome touch (prev end == curr start)."""
    if df.empty or len(df) < 2:
        return False
    ordered = df.sort_values(["chr", "start", "end"], kind="mergesort")
    same_chr = ordered["chr"].eq(ordered["chr"].shift(1))
    touches_prev = ordered["start"].eq(ordered["end"].shift(1))
    return bool((same_chr & touches_prev).any())


def merge_contiguous_peaks(df):
    """Merge adjacent intervals on the same chromosome where prev end == curr start."""
    ordered = df.sort_values(["chr", "start", "end"], kind="mergesort").reset_index(drop=True)
    same_chr = ordered["chr"].eq(ordered["chr"].shift(1))
    touches_prev = ordered["start"].eq(ordered["end"].shift(1))

    # Start a new peak group whenever chromosome changes or interval does not touch previous end
    new_group = ~(same_chr & touches_prev)
    ordered["peak_group"] = new_group.cumsum()

    merged = (
        ordered.groupby(["chr", "peak_group"], as_index=False)
        .agg(
            start=("start", "min"),
            end=("end", "max"),
            pileup=("pileup", "max"),  # Change "max" to "mean" or "sum" if preferred
        )
        .sort_values(["chr", "start", "end"], kind="mergesort")
        .reset_index(drop=True)
    )
    return merged[["chr", "start", "end", "pileup"]]


def standardize_dataframe(raw_csv_path):
    """Map columns, optionally merge contiguous bins into peaks, and assign peak IDs 1..N."""
    preview = pd.read_csv(raw_csv_path, nrows=1, low_memory=False)
    lower_cols = [str(c).strip().lower() for c in preview.columns]
    has_header = ("start" in lower_cols) and ("end" in lower_cols)

    if has_header:
        csv_df = pd.read_csv(raw_csv_path, low_memory=False)
        chr_col = next(
            (c for c in csv_df.columns if str(c).strip().lower() in ["chr", "chrom", "chromosome"]),
            csv_df.columns[0],
        )
        start_col = next(c for c in csv_df.columns if str(c).strip().lower() == "start")
        end_col = next(c for c in csv_df.columns if str(c).strip().lower() == "end")
        pileup_col = find_pileup_column(csv_df.columns)
        std_df = csv_df[[chr_col, start_col, end_col, pileup_col]].copy()
    else:
        csv_df = pd.read_csv(raw_csv_path, header=None, low_memory=False)
        score_idx = 4 if csv_df.shape[1] >= 5 else 3
        std_df = csv_df[[0, 1, 2, score_idx]].copy()

    std_df.columns = ["chr", "start", "end", "pileup"]

    # Keep only integer chromosomes (e.g., chr1 -> 1); drop X, Y, M, and non-numeric values
    chr_num = pd.to_numeric(normalize_chr_series(std_df["chr"]), errors="coerce")
    valid_chr_mask = chr_num.notna() & (chr_num % 1 == 0)
    std_df = std_df[valid_chr_mask].copy()
    std_df["chr"] = chr_num[valid_chr_mask].astype("int64")

    std_df["start"] = pd.to_numeric(std_df["start"], errors="coerce")
    std_df["end"] = pd.to_numeric(std_df["end"], errors="coerce")
    std_df["pileup"] = pd.to_numeric(std_df["pileup"], errors="coerce")
    std_df = std_df.dropna(subset=["start", "end", "pileup"]).copy()

    std_df["start"] = std_df["start"].astype("int64")
    std_df["end"] = std_df["end"].astype("int64")

    # Merge contiguous bins if the file uses chained coordinates (prev end == curr start)
    merged_flag = False
    if is_contiguous_bin_format(std_df):
        std_df = merge_contiguous_peaks(std_df)
        merged_flag = True

    # Assign sequential peak IDs 1..N after any peak merging
    std_df = std_df.reset_index(drop=True)
    std_df["peak"] = (std_df.index + 1).astype("int64")
    return std_df[["chr", "start", "end", "peak", "pileup"]], merged_flag


def run_ingestion():
    reset_dirs([CSV_OUT_DIR, STD_RAW_DIR, UNIFORM_DIR])
    processed_count = 0

    if not os.path.exists(DATA_DIR):
        print(f"Folder not found: {DATA_DIR}")
        return processed_count

    for current_folder, subfolders, filenames in os.walk(DATA_DIR):
        subfolders[:] = [d for d in subfolders if d != "__MACOSX"]
        for filename in sorted(filenames):
            if filename.startswith("._"):
                continue

            full_path = os.path.join(current_folder, filename)
            base_name, ext = os.path.splitext(filename)
            ext = ext.lower()

            if ext not in SUPPORTED_TEXT_EXTS and ext != ".xls":
                print(f"Skipping unsupported extension: {filename}")
                continue

            raw_csv_path = os.path.join(CSV_OUT_DIR, f"{base_name}.csv")
            std_raw_path = os.path.join(STD_RAW_DIR, f"{base_name}.csv")
            uniform_csv_path = os.path.join(UNIFORM_DIR, f"{base_name}.csv")

            try:
                df = load_raw_file(full_path, ext)
                df.to_csv(raw_csv_path, index=False)

                std_df, merged_flag = standardize_dataframe(raw_csv_path)
                std_df.to_csv(std_raw_path, index=False)

                top_df = std_df.sort_values(by="pileup", ascending=False).head(TOP_N_PEAKS)
                top_df.to_csv(uniform_csv_path, index=False)

                processed_count += 1
                mode_label = "merged contiguous peaks" if merged_flag else "standard rows"
                print(
                    f"Processed {filename} ({mode_label}) -> std raw: {len(std_df)} rows | "
                    f"top {TOP_N_PEAKS}: {len(top_df)} rows"
                )
            except Exception as e:
                print(f"Could not process {filename}: {e}")

    return processed_count


if __name__ == "__main__":
    run_ingestion()
