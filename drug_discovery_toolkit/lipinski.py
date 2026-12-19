"""Lipinski rule of five checker for ADMET basics.

The descriptors (logP, hydrogen-bond donors/acceptors) are supplied by the
caller. This module does not compute them from structure and is not a
replacement for RDKit or experimental ADMET data.
"""


def lipinski_check(molecular_weight, logp, hydrogen_bond_donors, hydrogen_bond_acceptors):
    """Check Lipinski rule of five thresholds.

    A compound passes when molecular weight <= 500, logP <= 5,
    hydrogen-bond donors <= 5, and hydrogen-bond acceptors <= 10.

    Returns a dict with "passes", "violations", and per-rule "checks".
    Example: lipinski_check(180.159, 1.19, 1, 4) passes with no violations.
    """
    if molecular_weight <= 0:
        raise ValueError("molecular_weight must be positive")
    if hydrogen_bond_donors < 0 or hydrogen_bond_acceptors < 0:
        raise ValueError("donor/acceptor counts cannot be negative")
    checks = {
        "molecular_weight": molecular_weight <= 500,
        "logp": logp <= 5,
        "hydrogen_bond_donors": hydrogen_bond_donors <= 5,
        "hydrogen_bond_acceptors": hydrogen_bond_acceptors <= 10,
    }
    violations = [name for name, ok in checks.items() if not ok]
    return {"passes": not violations, "violations": violations, "checks": checks}
