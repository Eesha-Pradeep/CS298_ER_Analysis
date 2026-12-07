'''
Bundles all output folders and summary text files into esr_pipeline_outputs.zip when you want a single archive.
'''

import os
import zipfile

from pipeline_config import (
    ANNOTATED_DIR,
    CSV_OUT_DIR,
    OUTPUT_ZIP_PATH,
    STD_RAW_DIR,
    SUMMARY_TXT_PATH,
    UNIFORM_DIR,
    UNIQUE_TXT_PATH,
)


def bundle_outputs():
    output_folders = [CSV_OUT_DIR, STD_RAW_DIR, UNIFORM_DIR, ANNOTATED_DIR]
    existing_folders = [folder for folder in output_folders if os.path.exists(folder)]

    if not existing_folders:
        print("No output folders found; zip archive was not created.")
        return

    with zipfile.ZipFile(OUTPUT_ZIP_PATH, "w", zipfile.ZIP_DEFLATED) as out_zip:
        for folder in existing_folders:
            folder_name = os.path.basename(folder)
            for root, _, files in os.walk(folder):
                for fname in sorted(files):
                    fpath = os.path.join(root, fname)
                    arcname = os.path.join(folder_name, os.path.relpath(fpath, folder))
                    out_zip.write(fpath, arcname)

        for txt_path in [SUMMARY_TXT_PATH, UNIQUE_TXT_PATH]:
            if os.path.exists(txt_path):
                out_zip.write(txt_path, os.path.basename(txt_path))

    print(f"Created output zip archive: {OUTPUT_ZIP_PATH}")


if __name__ == "__main__":
    bundle_outputs()
