"""Command-line interface for batch molecule screening.

Example:
    python -m drug_discovery_toolkit.cli examples/compounds.csv --top 4 --model rule
"""

import argparse

from .screening import format_report, read_compounds_csv, screen_compounds, write_results_csv


def main(argv=None):
    parser = argparse.ArgumentParser(
        description="Rank small molecules by demo drug-likeness score.")
    parser.add_argument("input", help="CSV with name, formula/molecular_weight, logp, hbd, hba; smiles optional")
    parser.add_argument("--top", type=int, default=3, help="number of top candidates to highlight")
    parser.add_argument("--model", choices=("auto", "sklearn", "rule"), default="auto",
                        help="auto uses scikit-learn if installed, else rule-based fallback")
    parser.add_argument("--output", help="optional path for ranked results CSV")
    args = parser.parse_args(argv)
    results = screen_compounds(read_compounds_csv(args.input), scorer=args.model)
    print(format_report(results, top=args.top))
    if args.output:
        write_results_csv(results, args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
