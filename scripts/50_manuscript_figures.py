"""Entrypoint wrapper delegating 1:1 Nature-style figure production to figures_nature/build_all.py."""
from pathlib import Path
import sys

FIG_DIR = Path(__file__).resolve().parents[1] / "figures_nature"
sys.path.insert(0, str(FIG_DIR))

from build_all import main  # noqa: E402


if __name__ == "__main__":
    main()
