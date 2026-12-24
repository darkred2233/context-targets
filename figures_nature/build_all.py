"""Master build & pre-submission audit runner for all six 1:1 Nature figures."""

from __future__ import annotations
from pathlib import Path
import sys

HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))

from nature_style import palette_report  # noqa: E402
from theme_ct import CT, CYTOKINE_FILLS, CYTOKINE_MARKS  # noqa: E402
from fig1 import make_fig1  # noqa: E402
from fig2 import make_fig2  # noqa: E402
from fig3 import make_fig3  # noqa: E402
from fig4 import make_fig4  # noqa: E402
from fig5 import make_fig5  # noqa: E402
from fig6 import make_fig6  # noqa: E402


def main():
    print("=== 1. Semantic & Region Palette CIE L* Audit ===")
    palette_report(CT, name="CT_SEMANTIC")
    print()
    palette_report(CYTOKINE_FILLS, labels=list(CYTOKINE_MARKS.keys()), name="CYTOKINE_REGION_FILLS")
    print()
    palette_report(CYTOKINE_MARKS, name="CYTOKINE_REGION_MARKS")
    print()

    for idx, fn in enumerate([make_fig1, make_fig2, make_fig3, make_fig4, make_fig5, make_fig6], start=1):
        print(f"=== 2.{idx} Building & Auditing Fig{idx} ===")
        fn()
        print()

    print("All 6 figures built from scratch and audited under:", HERE)


if __name__ == "__main__":
    main()
