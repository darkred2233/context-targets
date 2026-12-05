"""Rebuild the four primary results and both IFN label audits from the pinned sources."""
import argparse
import hashlib
import json
import os
import shutil
import subprocess
import sys
from pathlib import Path

import numpy as np
import pandas as pd

HERE = Path(__file__).resolve().parent
PROJECT = HERE.parents[1]

def run(*args):
    subprocess.run(args, cwd=HERE, check=True)

def verify_inputs(base, entries):
    for name, expected in entries.items():
        path = base / name
        if not path.exists():
            raise FileNotFoundError(f"Missing {name}. See 运行说明.md for the --prepared and --skip-discovery modes.")
        if path.suffix in {".csv", ".md"}:
            # Pinned text may have had either newline style before Git checked it out.
            data = path.read_bytes().replace(b"\r\n", b"\n")
            hashes = {hashlib.sha256(data).hexdigest(), hashlib.sha256(data.replace(b"\n", b"\r\n")).hexdigest()}
        else:
            with path.open("rb") as source:
                hashes = {hashlib.file_digest(source, "sha256").hexdigest()}
        if expected not in hashes:
            raise ValueError(f"Changed analysis input: {name}")


def check_audits():
    samples = pd.read_csv(HERE / "samples.csv")
    archive = pd.read_csv(HERE / "ifn_control_label_audit.csv")
    for row in archive[archive.run.eq("pooled")].itertuples():
        label = row.closest_S7_column
        assert row.ena_sample == samples.set_index("sample").at[label, "ena_sample_title"]
        assert getattr(row, "identical_guide_counts_to_S7_" + label[-1]) == row.unique_nontargetgene_guides_compared
    author_pairs = pd.read_csv(HERE / "ifn_author_pairing_audit.csv").pivot(
        index="published_treatment", columns="S7_control_assignment", values="median_abs_error_log2")
    assert (author_pairs.as_labeled_in_S7 < author_pairs.swap_S7_controls).all()
    print("Verified both sample-identity audits.")


def check_outputs():
    eff = pd.read_csv(HERE / "effects.csv").set_index(["gene", "environment"])
    assert set(eff.index) == {("CCNF","IFN"),("CCNF","TNF"),("MRPS9","Tcell"),("MRPS9","TNF")}
    assert (eff.testable & (eff.ci_low < eff.log2FC) & (eff.log2FC < eff.ci_high)).all()
    author = pd.read_csv(HERE/"author_crosscheck.csv")
    author = author.loc[author.replicate.eq("A_B") & author["round"].eq(1)].set_index(["gene", "environment"])
    np.testing.assert_allclose(eff.author_mageck_lfc, author.loc[eff.index,"author_lfc"])
    p = eff.p_two_sided.where(eff.log2FC * eff.expected_sign > 0, 1)
    verdicts = pd.read_csv(HERE / "verdicts.csv").set_index("gene")
    joint = p.groupby("gene").max().sort_values()
    holm = np.maximum.accumulate(joint.to_numpy() * [2,1]).clip(0,1)
    np.testing.assert_allclose(eff.p_direction_conservative, p)
    np.testing.assert_allclose(verdicts.loc[joint.index, "joint_p"], joint)
    np.testing.assert_allclose(verdicts.loc[joint.index, "holm_p"], holm)
    assert (HERE/"effects.png").stat().st_size > 1024
    print("Verified four effect rows, author comparisons and two joint/Holm tests.")

def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--fetch-missing",action="store_true",help="restore missing original files before verification")
    parser.add_argument("--rscript",help="path to Rscript with edgeR installed")
    mode = parser.add_mutually_exclusive_group()
    mode.add_argument("--prepared", action="store_true", help="rerun the model and plot offline from the published analysis inputs")
    mode.add_argument("--skip-discovery", action="store_true", help="rebuild the external screen and identity audits without the mouse discovery matrix")
    args = parser.parse_args()
    if args.prepared and args.fetch_missing:
        parser.error("--prepared uses only files distributed in Git; use --fetch-missing with --skip-discovery or the full run")
    default_r = Path("D:/tool/context-causal-R/app/bin/Rscript.exe")
    r = args.rscript or os.getenv("RSCRIPT") or shutil.which("Rscript") or str(default_r)
    lock = json.loads((HERE/"run_lock.json").read_text(encoding="utf-8"))
    py = [sys.executable, "-X", "utf8"]
    if args.prepared:
        verify_inputs(HERE, lock["prepared_files"])
    else:
        discovery = lock["discovery_files"]
        if args.skip_discovery:
            plan = next(k for k in discovery if k.endswith(".md"))
            verify_inputs(PROJECT, {plan: discovery[plan]})
        else:
            verify_inputs(PROJECT, discovery)
        restore = ["--fetch-missing"] if args.fetch_missing else []
        run(*py, "verify_sources.py", *restore)
        if not args.skip_discovery:
            run(*py, "audit_discovery.py")
        run(*py, "prepare.py", "all")
        run(*py, "audit_ifn_control_labels.py")
        run(*py, "audit_ifn_author_pairs.py")
        check_audits()
    run(r, "analyze.R")
    run(*py, "plot_effects.py")
    check_outputs()

if __name__ == "__main__":
    main()

