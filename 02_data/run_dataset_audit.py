"""Run the dataset audit from the repository root."""

import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "02_data"))

from brca_audit.audit import main

if __name__ == "__main__":
    main()
