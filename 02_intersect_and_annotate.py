'''
Computes pairwise same-chromosome interval overlaps across uniform_top5000/*.csv, saves annotated CSVs
(annotated_top5000/), and writes peak_intersections.txt and peak_intersections_unique.txt.
'''

import os
import shutil
import pandas as pd

from pipeline_config import (
    ANNOTATED_DIR,
    SUMMARY_TXT_PATH,
    UNIFORM_DIR,
    UNIQUE_TXT_PATH,
)


def funA(df1: pd.DataFrame, df2: pd.DataFrame) -> tuple[int, list[str]]:
    """Count peaks in df1 overlapping >=1 peak in df2 on the same chromosome, plus IDs."""
    intersecting_count = 0
    row_matches = ["0"] * len(df1)

    # Pre-index df2 intervals by chromosome for faster pairwise checks
    df2_by_chr = {}
    for chrom, group in df2.groupby("chr"):
        s2 = pd.concat([group["start"], group["end"]], axis=1).min(axis=1).to_numpy()
        e2 = pd.concat([group["start"], group["end"]], axis=1).max(axis=1).to_numpy()
        peaks2 = (
            group["peak"].tolist()
            if "peak" in group.columns
            else (group.index + 1).tolist()
        )
        df2_by_chr[chrom] = (s2, e2, peaks2)

    for chrom, group1 in df1.groupby("chr"):
        if chrom not in df2_by_chr:
            continue

        s2, e2, peaks2 = df2_by_chr[chrom]
        s1_arr = pd.concat([group1["start"], group1["end"]], axis=1).min(axis=1).to_numpy()
        e1_arr = pd.concat([group1["start"], group1["end"]], axis=1).max(axis=1).to_numpy()

        for idx, s1, e1 in zip(group1.index, s1_arr, e1_arr):
            overlaps = (s2 <= e1) & (e2 >= s1)
            if overlaps.any():
                intersecting_count += 1
                matched_peaks = [str(peaks2[k]) for k, is_ov in enumerate(overlaps) if is_ov]
                row_matches[idx] = ",".join(matched_peaks)

    return intersecting_count, row_matches


def run_intersections():
    if not os.path.exists(UNIFORM_DIR):
        print(f"Folder not found: {UNIFORM_DIR}. Run 01_ingest_and_standardize.py first.")
        return

    if os.path.exists(ANNOTATED_DIR):
        shutil.rmtree(ANNOTATED_DIR)
    os.makedirs(ANNOTATED_DIR, exist_ok=True)

    uniform_files = sorted(f for f in os.listdir(UNIFORM_DIR) if f.endswith(".csv"))
    loaded_dfs = {
        fname: pd.read_csv(os.path.join(UNIFORM_DIR, fname)).reset_index(drop=True)
        for fname in uniform_files
    }
    annotated_dfs = {fname: df.copy() for fname, df in loaded_dfs.items()}

    all_pair_results = []
    unique_pair_results = []
    seen_unique_pairs = set()

    for i in uniform_files:
        for j in uniform_files:
            if i == j:
                continue

            count, matches_i_in_j = funA(loaded_dfs[i], loaded_dfs[j])
            all_pair_results.append((i, j, count))

            j_col_name = os.path.splitext(j)[0]
            annotated_dfs[i][j_col_name] = matches_i_in_j

            pair_key = tuple(sorted([i, j]))
            if pair_key not in seen_unique_pairs:
                seen_unique_pairs.add(pair_key)
                unique_pair_results.append((i, j, count))

    for fname, ann_df in annotated_dfs.items():
        ann_df.to_csv(os.path.join(ANNOTATED_DIR, fname), index=False)

    with open(SUMMARY_TXT_PATH, "w") as out_txt:
        out_txt.write("file1 file2 how_many_peaks_intersect\n")
        for file1, file2, count in all_pair_results:
            out_txt.write(f"{file1} {file2} {count}\n")

    with open(UNIQUE_TXT_PATH, "w") as uniq_txt:
        uniq_txt.write("file1 file2 how_many_peaks_intersect\n")
        for file1, file2, count in unique_pair_results:
            uniq_txt.write(f"{file1} {file2} {count}\n")

    print(f"Wrote {len(all_pair_results)} pair comparisons to {SUMMARY_TXT_PATH}")
    print(f"Wrote {len(unique_pair_results)} unique pair comparisons to {UNIQUE_TXT_PATH}")


if __name__ == "__main__":
    run_intersections()
