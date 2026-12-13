"""Cache historical DepMap and public TCGA expression matrices outside git."""

import hashlib
from concurrent.futures import ThreadPoolExecutor
from pathlib import Path
import requests

root = Path(__file__).resolve().parents[1] / "data_raw/r4"
root.mkdir(exist_ok=True)
items = {
    "DepMap22Q4.csv": [
        "https://ndownloader.figshare.com/files/38357390",
        "https://figshare.com/ndownloader/files/38357390",
    ]
}
for cancer in ["SKCM", "COADREAD"]:
    items[cancer + ".gz"] = [
        s + f"TCGA.{cancer}.sampleMap/HiSeqV2.gz"
        for s in (
            "https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/",
            "https://tcga.xenahubs.net/download/",
            "https://tcga-xena-hub.s3.us-east-1.amazonaws.com/download/".replace(
                "us-east-1", "us-west-2"
            ),
        )
    ]


def get(pair):
    name, urls = pair
    dest = root / name
    for u in urls:
        try:
            if not dest.exists():
                tmp = dest.with_suffix(".part")
                with requests.get(u, stream=True, timeout=90) as r:
                    r.raise_for_status()
                    with tmp.open("wb") as file:
                        for chunk in r.iter_content(1 << 20):
                            file.write(chunk)
                if name.endswith(".csv"):
                    assert (
                        hashlib.md5(tmp.read_bytes()).hexdigest()
                        == "41c32e0472edbb7da35aa127a0c1f759"
                    )
                else:
                    assert (
                        tmp.stat().st_size > 1000000
                        and tmp.open("rb").read(2) == b"\x1f\x8b"
                    )
                tmp.rename(dest)
                (root / (name + ".url")).write_text(u)
            print(
                name,
                dest.stat().st_size,
                hashlib.sha256(dest.read_bytes()).hexdigest(),
                flush=True,
            )
            return
        except Exception as e:
            print(u, str(e)[:85], flush=True)
    raise RuntimeError(name)


if __name__ == "__main__":
    with ThreadPoolExecutor(3) as ex:
        list(ex.map(get, items.items()))
