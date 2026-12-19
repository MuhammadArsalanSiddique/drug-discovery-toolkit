"""Batch virtual screening: CSV/SMILES input, scoring, ranking, reports."""

import csv

from .formula import molecular_weight as _mw_from_formula
from .lipinski import lipinski_check
from .model import ml_score, rule_based_score, train_demo_model
from .smiles import count_atoms_in_smiles

_REJECT_REASONS = {
    "molecular_weight": "molecular_weight > 500",
    "logp": "logp > 5",
    "hydrogen_bond_donors": "hydrogen_bond_donors > 5",
    "hydrogen_bond_acceptors": "hydrogen_bond_acceptors > 10",
}


def read_compounds_csv(path):
    """Read compounds from a CSV file into a list of dicts."""
    with open(path, newline="", encoding="utf-8") as handle:
        return list(csv.DictReader(handle))


def _number(row, *names, required=True):
    for name in names:
        value = row.get(name)
        if value is not None and str(value).strip() != "":
            return float(value)
    if required:
        raise ValueError("missing required field: " + " or ".join(names))
    return None


def screen_compounds(compounds, scorer="auto"):
    """Score and rank compounds, best drug-likeness score first.

    Each compound is a dict with name, logp, hbd, hba, and either formula
    or molecular_weight; smiles is optional and used for atom counts.
    scorer is "auto" (ML if scikit-learn is installed, else the labelled
    rule-based fallback), "sklearn", or "rule".
    """
    if scorer not in ("auto", "sklearn", "rule"):
        raise ValueError("scorer must be 'auto', 'sklearn', or 'rule'")
    model = None
    method = "rule-based-fallback"
    if scorer in ("auto", "sklearn"):
        try:
            model = train_demo_model()
            method = "scikit-learn-logistic-regression (demo training data)"
        except ImportError:
            if scorer == "sklearn":
                raise
    results = []
    for row in compounds:
        name = str(row.get("name") or "unnamed").strip()
        mw = _number(row, "molecular_weight", "mw", required=False)
        if mw is None:
            formula = str(row.get("formula") or "").strip()
            if not formula:
                raise ValueError(name + ": provide formula or molecular_weight")
            mw = _mw_from_formula(formula)
        logp = _number(row, "logp")
        hbd = int(_number(row, "hbd", "hydrogen_bond_donors"))
        hba = int(_number(row, "hba", "hydrogen_bond_acceptors"))
        smiles = str(row.get("smiles") or "").strip()
        atoms = count_atoms_in_smiles(smiles) if smiles else {}
        check = lipinski_check(mw, logp, hbd, hba)
        if model is not None:
            score = ml_score(model, mw, logp, hbd, hba)
        else:
            score = rule_based_score(mw, logp, hbd, hba)
        results.append({
            "name": name,
            "smiles": smiles,
            "molecular_weight": mw,
            "logp": logp,
            "hydrogen_bond_donors": hbd,
            "hydrogen_bond_acceptors": hba,
            "explicit_atoms": atoms,
            "score": round(score, 6),
            "scoring_method": method,
            "passes_lipinski": check["passes"],
            "reject_reasons": [_REJECT_REASONS[v] for v in check["violations"]],
        })
    results.sort(key=lambda item: (-item["score"], item["name"]))
    for index, item in enumerate(results, start=1):
        item["rank"] = index
    return results


def _report_line(item):
    reasons = "; ".join(item["reject_reasons"]) or "none"
    return ("{rank}. {name} - score={score:.3f}, MW={mw}, "
            "reject_reasons={reasons}").format(
                rank=item["rank"], name=item["name"], score=item["score"],
                mw=item["molecular_weight"], reasons=reasons)


def format_report(results, top=3):
    """Format a ranked report with top candidates and reject reasons."""
    if top < 0:
        raise ValueError("top cannot be negative")
    method = results[0]["scoring_method"] if results else "rule-based-fallback"
    lines = [
        "Molecule screening report (demo model; not clinically validated)",
        "Scoring method: " + method,
        "Top candidates:",
    ]
    lines.extend(_report_line(item) for item in results[:top])
    lines.append("Rejected / lower-ranked:")
    lines.extend(_report_line(item) for item in results[top:])
    return "\n".join(lines)


def write_results_csv(results, path):
    """Write ranked screening results to a CSV file."""
    fields = ["rank", "name", "smiles", "molecular_weight", "logp",
              "hydrogen_bond_donors", "hydrogen_bond_acceptors", "score",
              "scoring_method", "passes_lipinski", "reject_reasons"]
    with open(path, "w", newline="", encoding="utf-8") as handle:
        writer = csv.DictWriter(handle, fieldnames=fields)
        writer.writeheader()
        for item in results:
            row = {field: item[field] for field in fields}
            row["reject_reasons"] = "; ".join(item["reject_reasons"])
            writer.writerow(row)
