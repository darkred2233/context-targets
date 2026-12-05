"""Verify the saved source files. Optionally restore absent metadata from pinned URLs."""
import argparse
import csv
import hashlib
import sys
import tempfile
import time
from pathlib import Path

import requests

BASE = Path(__file__).resolve().parent


def sha256(path):
    with path.open("rb") as handle:
        return hashlib.file_digest(handle, "sha256").hexdigest()


def restore(row, target):
    target.parent.mkdir(parents=True, exist_ok=True)
    for attempt in range(3):
        temp = None
        try:
            with requests.get(row["url"], timeout=(15, 90), stream=True) as response:
                response.raise_for_status()
                with tempfile.NamedTemporaryFile(dir=target.parent, delete=False) as output:
                    temp = Path(output.name)
                    for block in response.iter_content(chunk_size=1024 * 1024):
                        output.write(block)
            if sha256(temp) != row["sha256"]:
                raise ValueError(f"Remote version changed for {row['local_file']}. See sources.csv.")
            temp.replace(target)
            return
        except requests.RequestException:
            if attempt == 2:
                raise
            time.sleep(2 ** attempt)
        finally:
            if temp is not None:
                temp.unlink(missing_ok=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch-missing", action="store_true", help="restore missing source files")
    args = parser.parse_args()
    with (BASE / "sources.csv").open(encoding="utf-8-sig", newline="") as handle:
        rows = list(csv.DictReader(handle))
    for row in rows:
        if not row["local_file"] or not row["sha256"]:
            continue
        target = BASE / row["local_file"]
        if not target.exists() and args.fetch_missing:
            restore(row, target)
        if not target.is_file() or sha256(target) != row["sha256"]:
            sys.exit(f"Missing or different file: {target}")
        print(f"OK {row['source_id']}: {row['local_file']}")


if __name__ == "__main__":
    main()
