from itertools import combinations
import io
import os
import shutil
import zipfile
import pandas as pd

# Use the folder where this .py file is saved (fallback to cwd if unsaved)
try:
  script_dir = os.path.dirname(os.path.abspath(__file__))
except NameError:
  script_dir = os.getcwd()

data_dir = os.path.join(script_dir, "ESR_Files")

csv_dir = os.path.join(script_dir, "csv_output")
standardized_raw_dir = os.path.join(script_dir, "standardized_raw_data")
uniform_dir = os.path.join(script_dir, "uniform_top5000")
annotated_dir = os.path.join(script_dir, "annotated_top5000")
summary_txt_path = os.path.join(script_dir, "peak_intersections.txt")
unique_txt_path = os.path.join(script_dir, "peak_intersections_unique.txt")
output_zip_path = os.path.join(script_dir, "esr_pipeline_outputs.zip")

for folder in [
    csv_dir,
    standardized_raw_dir,
    uniform_dir,
    annotated_dir,
]:
  if os.path.exists(folder):
    shutil.rmtree(folder)
  os.makedirs(folder, exist_ok=True)


def read_genomic_text(file_path):
  kept_lines = []
  with open(file_path, "r", encoding="utf-8", errors="replace") as f:
    for line in f:
      stripped = line.strip()
      if not stripped:
        continue
      if stripped.startswith(("#", "track", "browser")):
        continue
      kept_lines.append(line)

  cleaned_text = "".join(kept_lines)
  if not cleaned_text.strip():
    return pd.DataFrame()

  df = pd.read_csv(io.StringIO(cleaned_text), sep="\t")
  if df.shape[1] == 1 and " " in kept_lines[0].strip():
    df = pd.read_csv(io.StringIO(cleaned_text), sep=r"\s+")
  return df


def find_pileup_column(columns):
  for col in columns:
    col_clean = str(col).strip().lower()
    if "pileup" in col_clean or "freq" in col_clean:
      return col
  raise ValueError(f"Could not find a pileup/frequency column in: {list(columns)}")


def normalize_chr_series(series):
  # Strip leading "chr" (e.g., "chr1" -> "1", "chrX" -> "X") and whitespace
  cleaned = series.astype(str).str.strip()
  cleaned = cleaned.str.replace(r"^chr", "", regex=True, case=False).str.strip()
  return cleaned


processed_count = 0

if not os.path.exists(data_dir):
  print(f"Folder not found: {data_dir}")
else:
  for current_folder, subfolders, filenames in os.walk(data_dir):
    subfolders[:] = [d for d in subfolders if d != "__MACOSX"]

    for filename in sorted(filenames):
      if filename.startswith("._"):
        continue

      full_path = os.path.join(current_folder, filename)
      base_name, ext = os.path.splitext(filename)
      ext = ext.lower()

      raw_csv_path = os.path.join(csv_dir, f"{base_name}.csv")
      std_raw_path = os.path.join(standardized_raw_dir, f"{base_name}.csv")
      uniform_csv_path = os.path.join(uniform_dir, f"{base_name}.csv")

      try:
        if ext in [".bed", ".txt", ".bedgraph", ".bdg"]:
          df = read_genomic_text(full_path)
        elif ext == ".xls":
          try:
            df = pd.read_excel(full_path)
          except Exception:
            df = read_genomic_text(full_path)
        else:
          print(f"Skipping unsupported extension: {filename}")
          continue

        df.to_csv(raw_csv_path, index=False)

        preview = pd.read_csv(raw_csv_path, nrows=1)
        lower_cols = [str(c).strip().lower() for c in preview.columns]
        has_header = ("start" in lower_cols) and ("end" in lower_cols)

        if has_header:
          csv_df = pd.read_csv(raw_csv_path)

          chr_col = None
          for col in csv_df.columns:
            if str(col).strip().lower() in ["chr", "chrom", "chromosome"]:
              chr_col = col
              break
          if chr_col is None:
            chr_col = csv_df.columns[0]

          start_col = next(
              c for c in csv_df.columns if str(c).strip().lower() == "start"
          )
          end_col = next(
              c for c in csv_df.columns if str(c).strip().lower() == "end"
          )
          pileup_col = find_pileup_column(csv_df.columns)

          std_df = csv_df[[chr_col, start_col, end_col, pileup_col]].copy()
          std_df.columns = ["chr", "start", "end", "pileup"]
        else:
          csv_df = pd.read_csv(raw_csv_path, header=None)
          if csv_df.shape[1] >= 5:
            std_df = csv_df[[0, 1, 2, 4]].copy()
          else:
            std_df = csv_df[[0, 1, 2, 3]].copy()
          std_df.columns = ["chr", "start", "end", "pileup"]

        # Keep only valid integer chromosomes ("chr1" -> 1, "chrX"/non-ints dropped)
        chr_clean = normalize_chr_series(std_df["chr"])
        chr_num = pd.to_numeric(chr_clean, errors="coerce")
        valid_chr_mask = chr_num.notna() & (chr_num % 1 == 0)

        std_df = std_df[valid_chr_mask].copy()
        std_df["chr"] = chr_num[valid_chr_mask].astype("int64")

        std_df["start"] = pd.to_numeric(std_df["start"], errors="coerce")
        std_df["end"] = pd.to_numeric(std_df["end"], errors="coerce")
        std_df["pileup"] = pd.to_numeric(std_df["pileup"], errors="coerce")
        std_df = std_df.dropna(subset=["start", "end", "pileup"]).copy()

        std_df["start"] = std_df["start"].astype("int64")
        std_df["end"] = std_df["end"].astype("int64")

        # Add sequential peak column (1, 2, 3...) and save standardized raw data
        std_df = std_df.reset_index(drop=True)
        std_df["peak"] = (std_df.index + 1).astype("int64")
        std_df = std_df[["chr", "start", "end", "peak", "pileup"]]
        std_df.to_csv(std_raw_path, index=False)

        # Sort descending by pileup and save top 5,000
        top_df = std_df.sort_values(by="pileup", ascending=False).head(5000)
        top_df.to_csv(uniform_csv_path, index=False)

        processed_count += 1
        print(
            f"Processed {filename} -> std raw: {len(std_df)} rows | top 5000:"
            f" {len(top_df)} rows"
        )

      except Exception as e:
        print(f"Could not process {filename}: {e}")


# --- Pairwise Peak Intersection (funA) & Per-Peak Overlap Matches ---
def funA(df1: pd.DataFrame, df2: pd.DataFrame) -> tuple[int, list[str]]:
  intersecting_count = 0
  row_matches = ["0"] * len(df1)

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
    s1_arr = (
        pd.concat([group1["start"], group1["end"]], axis=1).min(axis=1).to_numpy()
    )
    e1_arr = (
        pd.concat([group1["start"], group1["end"]], axis=1).max(axis=1).to_numpy()
    )

    for idx, s1, e1 in zip(group1.index, s1_arr, e1_arr):
      overlaps = (s2 <= e1) & (e2 >= s1)
      if overlaps.any():
        intersecting_count += 1
        matched_peaks = [
            str(peaks2[k]) for k, is_ov in enumerate(overlaps) if is_ov
        ]
        row_matches[idx] = ",".join(matched_peaks)

  return intersecting_count, row_matches


uniform_files = sorted(
    [f for f in os.listdir(uniform_dir) if f.endswith(".csv")]
)
loaded_dfs = {
    fname: pd.read_csv(os.path.join(uniform_dir, fname)).reset_index(drop=True)
    for fname in uniform_files
}

annotated_dfs = {fname: df.copy() for fname, df in loaded_dfs.items()}

all_pair_results = []
unique_pair_results = []
seen_unique_pairs = set()

for i in uniform_files:
  for j in uniform_files:
    if i != j:
      count, matches_i_in_j = funA(loaded_dfs[i], loaded_dfs[j])
      all_pair_results.append((i, j, count))

      j_col_name = os.path.splitext(j)[0]
      annotated_dfs[i][j_col_name] = matches_i_in_j

      pair_key = tuple(sorted([i, j]))
      if pair_key not in seen_unique_pairs:
        seen_unique_pairs.add(pair_key)
        unique_pair_results.append((i, j, count))

for fname, ann_df in annotated_dfs.items():
  ann_df.to_csv(os.path.join(annotated_dir, fname), index=False)

with open(summary_txt_path, "w") as out_txt:
  out_txt.write("file1 file2 how_many_peaks_intersect\n")
  for file1, file2, count in all_pair_results:
    out_txt.write(f"{file1} {file2} {count}\n")

with open(unique_txt_path, "w") as uniq_txt:
  uniq_txt.write("file1 file2 how_many_peaks_intersect\n")
  for file1, file2, count in unique_pair_results:
    uniq_txt.write(f"{file1} {file2} {count}\n")

print(f"Wrote {len(all_pair_results)} pair comparisons to {summary_txt_path}")
print(
    f"Wrote {len(unique_pair_results)} unique pair comparisons to"
    f" {unique_txt_path}"
)

if processed_count > 0:
  output_folders = [
      csv_dir,
      standardized_raw_dir,
      uniform_dir,
      annotated_dir,
  ]
  with zipfile.ZipFile(output_zip_path, "w", zipfile.ZIP_DEFLATED) as out_zip:
    for folder in output_folders:
      folder_name = os.path.basename(folder)
      for root, _, files in os.walk(folder):
        for fname in sorted(files):
          fpath = os.path.join(root, fname)
          arcname = os.path.join(folder_name, os.path.relpath(fpath, folder))
          out_zip.write(fpath, arcname)

    for txt_path in [summary_txt_path, unique_txt_path]:
      if os.path.exists(txt_path):
        out_zip.write(txt_path, os.path.basename(txt_path))

  print(f"Created output zip archive: {output_zip_path}")
else:
  print("No files were processed, so output zip was not created.")
