# Molecule Screening ML — Drug Discovery Toolkit

Open-source Python toolkit for **drug discovery**, **cheminformatics**, and **virtual screening**: rank small molecules from CSV/SMILES input with a demo machine-learning drug-likeness model, Lipinski rule of five checks, molecular weight calculation, and ADMET-basics reject reasons.

> **Honest scope:** the bundled ML model is trained on small synthetic demo data (`data/sample_training.csv`). It demonstrates a company-ready screening pipeline; it is **not clinically validated** and must not be used for medical, regulatory, or safety decisions. Retrain on curated, licensed data before real use.

## Project idea / vision

Drug discovery teams often need to triage long lists of small-molecule candidates before expensive ADMET testing, docking, or synthesis. This project presents that idea openly as a practical, inspectable starting point for students, researchers, and companies:

1. **Input** a CSV of compounds (name, SMILES, formula, logP, HBD, HBA).
2. **Score** each molecule for drug-likeness with a scikit-learn logistic-regression model, or a clearly labelled rule-based fallback when scikit-learn is not installed.
3. **Rank** candidates and explain rejections with Lipinski / ADMET-basics reasons.
4. **Export** a ranked CSV report for downstream review.

The long-term vision is a transparent, well-tested screening pipeline that teams can extend with their own data, descriptors, and models — without hiding limitations behind black-box claims.

## Features

- **ML drug-likeness scoring** with scikit-learn (optional dependency in `requirements.txt`)
- **Rule-based fallback scorer**, always labelled in reports
- **Batch ranking** with top candidates and reject reasons
- **CSV + SMILES input**, ranked CSV output, CLI and Python API
- **Molecular formula parser** and **molecular weight** calculator
- **SMILES explicit atom counter** for cheminformatics basics
- **Lipinski rule of five** checker (MW, logP, HBD, HBA)
- Sample compounds, demo training data, examples, docs, and unit tests

## Quick start

```bash
git clone https://github.com/MuhammadArsalanSiddique/drug-discovery-toolkit.git
cd drug-discovery-toolkit

# Deterministic rule-based run (no dependencies)
python -m drug_discovery_toolkit.cli examples/compounds.csv --top 4 --model rule

# ML run (installs scikit-learn; auto falls back if unavailable)
pip install -r requirements.txt
python -m drug_discovery_toolkit.cli examples/compounds.csv --top 4 --model auto --output ranked.csv

# Tests
python -m unittest discover -s tests -v
```

Verified output of the rule-based command above:

```text
Molecule screening report (demo model; not clinically validated)
Scoring method: rule-based-fallback
Top candidates:
1. Aspirin - score=1.000, MW=180.159, reject_reasons=none
2. Caffeine - score=1.000, MW=194.194, reject_reasons=none
3. Glucose - score=1.000, MW=180.156, reject_reasons=none
4. Ibuprofen - score=1.000, MW=206.285, reject_reasons=none
Rejected / lower-ranked:
5. DemoGreasy - score=0.750, MW=408.626, reject_reasons=logp > 5
6. DemoLargeMolecule - score=0.000, MW=732.808, reject_reasons=molecular_weight > 500; logp > 5; hydrogen_bond_donors > 5; hydrogen_bond_acceptors > 10
```

Python API:

```python
from drug_discovery_toolkit import count_atoms_in_smiles, molecular_weight, screen_compounds

print(molecular_weight("C9H8O4"))  # 180.159
print(count_atoms_in_smiles("CC(=O)Oc1ccccc1C(=O)O"))  # {'C': 9, 'O': 4}
results = screen_compounds(
    [{"name": "Aspirin", "formula": "C9H8O4", "logp": 1.19, "hbd": 1, "hba": 4}],
    scorer="rule",
)
print(results[0]["score"], results[0]["reject_reasons"])  # 1.0 []
```

## Repository structure

```text
drug_discovery_toolkit/   formula, smiles, lipinski, model, screening, cli modules
data/                     synthetic demo training data (labelled, not clinical)
examples/                 sample compounds CSV + runnable example
docs/                     usage guide
tests/                    unittest suite
```

## Roadmap

- **Phase 1 (current):** CSV/SMILES screening pipeline, demo ML model, rule fallback, ranking, reports, CLI/API, tests.
- **Phase 2:** richer descriptors (TPSA estimator, rotatable-bond counter), model training from a user-supplied CSV, cross-validation report.
- **Phase 3:** optional RDKit integration for real descriptor calculation, QED-like scoring, larger public-dataset benchmarks with clear licences.
- **Phase 4:** web/API service and dashboard for company teams, only with validated data and documented limitations.

RDKit, QSAR, and docking are roadmap ideas only — they are **not** implemented today.

## Contributing

Contributions are welcome. Start with a `good first issue`, read [CONTRIBUTING.md](CONTRIBUTING.md), and keep claims true and tested. See [docs/usage.md](docs/usage.md) for the full usage guide.

## License

MIT — see [LICENSE](LICENSE). Keywords: drug discovery, cheminformatics, bioinformatics, virtual screening, machine learning, SMILES, Lipinski rule of five, molecular weight, ADMET, small molecule, computational chemistry.
