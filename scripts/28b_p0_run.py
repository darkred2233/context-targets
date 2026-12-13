"""Preserve the 'gene' index name during pandas intersection with frozen T1b scores.

The first run stopped at a KeyError before any arm summaries were exported.
The original source and its seal remain unchanged. Only the returned index name
is standardized, without changing keys, effect values or group membership.
"""

import argparse
from importlib import import_module
from pathlib import Path
from unittest.mock import patch

analysis = import_module("28_p0_external")
SHA = "258b32ca832622b543903067893bbbd721fe6961beed7311d3c9f5d23374713f"
original = analysis.read_effect


def read_with_gene_axis(*args):
    return original(*args).rename_axis("gene")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--adapter-sha256", required=True)
    args = parser.parse_args()
    if analysis.audit.digest(Path(__file__)) != args.adapter_sha256:
        raise ValueError("Unexpected adapter version")
    with patch.object(analysis, "read_effect", read_with_gene_axis):
        analysis.evaluate(SHA)
