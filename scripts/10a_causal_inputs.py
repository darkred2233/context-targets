"""Retrieve additional public input files and verify content before using it."""

import hashlib
import shutil
import tempfile
import urllib.request
import zipfile
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
RAW = ROOT / "data_raw"
SOURCES = [
    (
        "crispr_depmap/Model_24Q4_full.csv",
        "https://ndownloader.figshare.com/files/51065297",
        "b7a0c1385e6cef30132b56aff61f1261d11e3f490490b355c430d32ee0dbdcfa",
    ),
    (
        "crispr_depmap/OmicsSomaticMutationsMatrixDamaging_24Q4.csv",
        "https://ndownloader.figshare.com/files/51065747",
        "1b33be5c3bebf30f52421384e268016afbd5e2257b75d65cfe2c09e21daba0f9",
    ),
    (
        "clinical_icb/JAVELIN_101/Motzer_2020_S1-S21.xlsx",
        "https://static-content.springer.com/esm/art%3A10.1038%2Fs41591-020-1044-8/MediaObjects/41591_2020_1044_MOESM3_ESM.xlsx",
        "673c5fd66813e3267b3a514074ac22d090a258b1094b45119d592405d5f663ed",
    ),
    (
        "causal_models/causalpfn_v0.pt",
        "https://huggingface.co/vdblm/causalpfn/resolve/main/causalpfn_v0.pt",
        "4f0f53717f1c62426fe98faa0459d33bc8f9862a87e8484ca3869ca899e7841d",
    ),
]
LAWSON_URL = "https://static-content.springer.com/esm/art%3A10.1038%2Fs41586-020-2746-2/MediaObjects/41586_2020_2746_MOESM6_ESM.zip"
LAWSON = {
    "Table_S12_mVal_normreadcounts.xlsx": "9ef0eb8ec2294f96847a593f07445cc5a84a6e2536935a10780a0102950d8b2e",
    "Table_S23_In vivo screen results.xlsx": "4ac814dee7c22b5e42a7d0c5ecddc6ad60fdb4f8ce7a2954623c05e128cf246d",
}


def matches(file, digest):
    if not file.is_file():
        return False
    with file.open("rb") as h:
        return hashlib.file_digest(h, "sha256").hexdigest() == digest


def save_checked(source, file, digest):
    file.parent.mkdir(parents=True, exist_ok=True)
    with tempfile.NamedTemporaryFile(dir=file.parent, delete=False) as tmp:
        path = Path(tmp.name)
        try:
            shutil.copyfileobj(source, tmp)
        except BaseException:
            tmp.close()
            path.unlink(missing_ok=True)
            raise
    try:
        if not matches(path, digest):
            raise ValueError(f"Source checksum differs for {file.name}")
        path.replace(file)
    finally:
        path.unlink(missing_ok=True)


def main():
    for rel, url, digest in SOURCES:
        file = RAW / rel
        if not matches(file, digest):
            with urllib.request.urlopen(url, timeout=120) as src:
                save_checked(src, file, digest)
    folder = RAW / "crispr_immune/loso_expansion/Lawson_panel"
    if any(not matches(folder / name, h) for name, h in LAWSON.items()):
        with tempfile.TemporaryFile() as tmp:
            with urllib.request.urlopen(LAWSON_URL, timeout=120) as src:
                shutil.copyfileobj(src, tmp)
            with zipfile.ZipFile(tmp) as z:
                for name, h in LAWSON.items():
                    with z.open(name) as src:
                        save_checked(src, folder / name, h)


if __name__ == "__main__":
    main()
