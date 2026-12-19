"""Run the sample virtual-screening pipeline.

Usage: python examples/screen_compounds.py
Uses --model auto behaviour: scikit-learn if installed, otherwise the
labelled rule-based fallback.
"""

import sys
from pathlib import Path

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))

from drug_discovery_toolkit import format_report, read_compounds_csv, screen_compounds


def main():
    csv_path = Path(__file__).with_name("compounds.csv")
    results = screen_compounds(read_compounds_csv(csv_path), scorer="auto")
    print(format_report(results, top=4))


if __name__ == "__main__":
    main()
