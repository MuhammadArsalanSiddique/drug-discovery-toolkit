# Contributing

Thanks for helping build Molecule Screening ML, an open-source drug discovery and cheminformatics toolkit. Contributions from students, researchers, and industry engineers are welcome.

## Good first contributions

- Pick an issue labelled `good first issue`.
- Comment on the issue before starting so work is not duplicated.
- Keep changes small, tested, and honestly documented. Never claim clinical validation, RDKit/QSAR/docking support, or real ADMET accuracy unless it is implemented and tested.

## Development

```bash
git clone https://github.com/MuhammadArsalanSiddique/drug-discovery-toolkit.git
cd drug-discovery-toolkit
pip install -r requirements.txt   # optional, enables scikit-learn ML scorer
python -m unittest discover -s tests -v
python -m drug_discovery_toolkit.cli examples/compounds.csv --top 4 --model rule
```

## Pull requests

1. Fork the repo and create a feature branch.
2. Add or update tests in `tests/` for behaviour changes.
3. Update `README.md` or `docs/usage.md` when usage changes.
4. Describe what changed, how you tested it, and any data sources or licences.

By contributing, you agree your contributions are licensed under the MIT License.
