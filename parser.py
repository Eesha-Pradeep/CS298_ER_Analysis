import os
import re
from Bio import SeqIO

try:
    SCRIPT_DIR = os.path.dirname(os.path.abspath(__file__))
except NameError:
    SCRIPT_DIR = os.getcwd()

OUT_DIR = os.path.join(SCRIPT_DIR, "chromosomes_fna")


def find_fna_in_script_dir(folder):
    fna_files = sorted(
        f for f in os.listdir(folder)
        if os.path.isfile(os.path.join(folder, f)) and f.lower().endswith(".fna")
    )
    if not fna_files:
        raise FileNotFoundError(f"No .fna file found in {folder}")
    if len(fna_files) > 1:
        raise RuntimeError(f"Multiple .fna files found in {folder}: {fna_files}")
    return os.path.join(folder, fna_files[0])


def extract_chr_label(description):
    desc_lower = description.lower()
    if "mitochondrion, complete genome" in desc_lower:
        return "chrM"
    match = re.search(r"\bchromosome\s+([0-9]+|x|y)\b", description, flags=re.IGNORECASE)
    if match:
        val = match.group(1)
        return f"chr{val.upper() if val.lower() in ('x', 'y') else val}"
    return None


def main():
    fna_file = find_fna_in_script_dir(SCRIPT_DIR)
    print(f"Using FASTA file: {fna_file}")
    os.makedirs(OUT_DIR, exist_ok=True)

    main_chromosomes = []
    for record in SeqIO.parse(fna_file, "fasta"):
        desc = record.description
        desc_lower = desc.lower()

        is_primary_chr = (
            "primary assembly" in desc_lower
            and "unlocalized" not in desc_lower
            and "unplaced" not in desc_lower
        )
        is_mito = "mitochondrion, complete genome" in desc_lower

        if is_primary_chr or is_mito:
            chr_label = extract_chr_label(desc)
            if not chr_label:
                continue

            main_chromosomes.append(record)
            out_path = os.path.join(OUT_DIR, f"{chr_label}.fna")
            SeqIO.write(record, out_path, "fasta")
            print(f"Wrote {chr_label}.fna | ID: {record.id} | Length: {len(record.seq)} bp | {desc}")

    print(f"Done. Wrote {len(main_chromosomes)} chromosome files to: {OUT_DIR}")


if __name__ == "__main__":
    main()
