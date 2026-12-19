# Usage guide

Molecule Screening ML is an open-source virtual-screening helper for drug discovery and cheminformatics teams. It ranks small molecules from a CSV file so researchers can triage candidates before more expensive ADMET, docking, or laboratory work.

> Important: the bundled model is trained on small synthetic demo data in `data/sample_training.csv`. It is not clinically validated and must not be used for medical, regulatory, or safety decisions. Retrain on curated, licensed company data before real use.

## Input CSV format

Required columns: `name`, `logp`, `hbd`, `hba`, and either `formula` or `molecular_weight`. `smiles` is optional and is used for explicit atom counting.

```csv
name,smiles,formula,logp,hbd,hba
Aspirin,CC(=O)Oc1ccccc1C(=O)O,C9H8O4,1.19,1,4
```

## CLI

```bash
# Rule-based fallback (no dependencies, deterministic)
python -m drug_discovery_toolkit.cli examples/compounds.csv --top 4 --model rule

# ML model if scikit-learn is installed, otherwise labelled fallback
pip install -r requirements.txt
python -m drug_discovery_toolkit.cli examples/compounds.csv --top 4 --model auto --output ranked.csv
```

## Python API

```python
from drug_discovery_toolkit import format_report, read_compounds_csv, screen_compounds

results = screen_compounds(read_compounds_csv("examples/compounds.csv"), scorer="auto")
print(format_report(results, top=4))
```

Each result includes `rank`, `score`, `scoring_method`, `passes_lipinski`, and human-readable `reject_reasons` based on the Lipinski rule of five.

## How scoring works

- **ML scorer (`sklearn` / `auto` with scikit-learn):** logistic regression trained at runtime on the bundled demo data, using molecular weight, logP, hydrogen-bond donors, and hydrogen-bond acceptors.
- **Rule-based fallback (`rule`, or `auto` without scikit-learn):** 1.0 minus 0.25 per Lipinski violation. Reports always label which method was used.

## Limitations

- Descriptors (logP, HBD, HBA) are supplied by the caller; they are not computed from structure.
- The SMILES helper counts explicit atoms only; it is not RDKit and does not do QSAR, docking, or 3D modelling.
- Demo training data is synthetic and tiny; treat scores as a pipeline demonstration.
