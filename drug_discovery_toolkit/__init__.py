"""Molecule Screening ML: drug discovery and cheminformatics helpers.

Open-source toolkit for small-molecule virtual screening with a demo
machine-learning drug-likeness model, SMILES atom counting, molecular
weight from formula, and Lipinski rule of five / ADMET basics.
"""

from .formula import molecular_weight, parse_formula
from .lipinski import lipinski_check
from .model import ml_score, rule_based_score, train_demo_model
from .screening import format_report, read_compounds_csv, screen_compounds
from .smiles import count_atoms_in_smiles, heavy_atom_count

__all__ = [
    "count_atoms_in_smiles", "format_report", "heavy_atom_count",
    "lipinski_check", "ml_score", "molecular_weight", "parse_formula",
    "read_compounds_csv", "rule_based_score", "screen_compounds",
    "train_demo_model",
]
__version__ = "0.1.0"
