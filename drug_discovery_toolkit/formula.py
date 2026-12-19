"""Molecular formula parsing and molecular weight calculation."""

ATOMIC_WEIGHTS = {
    "H": 1.008, "B": 10.81, "C": 12.011, "N": 14.007, "O": 15.999,
    "F": 18.998, "Na": 22.990, "Mg": 24.305, "Si": 28.085, "P": 30.974,
    "S": 32.06, "Cl": 35.45, "K": 39.098, "Ca": 40.078, "Fe": 55.845,
    "Zn": 65.38, "Br": 79.904, "Se": 78.971, "I": 126.90,
}


def parse_formula(formula):
    """Parse a molecular formula into element counts.

    Supports parentheses: Ca(OH)2 -> {"Ca": 1, "O": 2, "H": 2}.
    Raises ValueError for empty, unknown, or malformed formulas.
    """
    if not isinstance(formula, str) or not formula.strip():
        raise ValueError("formula must be a non-empty string")
    formula = formula.strip()
    stack = [{}]
    i = 0
    while i < len(formula):
        char = formula[i]
        if char == "(":
            stack.append({})
            i += 1
        elif char == ")":
            if len(stack) == 1:
                raise ValueError("unbalanced parenthesis in formula")
            group = stack.pop()
            if not group:
                raise ValueError("empty group in formula")
            i += 1
            multiplier, i = _read_number(formula, i)
            for element, count in group.items():
                stack[-1][element] = stack[-1].get(element, 0) + count * multiplier
        elif char.isupper():
            element = char
            i += 1
            if i < len(formula) and formula[i].islower():
                element += formula[i]
                i += 1
            if element not in ATOMIC_WEIGHTS:
                raise ValueError("unknown element: " + element)
            count, i = _read_number(formula, i)
            stack[-1][element] = stack[-1].get(element, 0) + count
        else:
            raise ValueError("unexpected character in formula: " + char)
    if len(stack) != 1:
        raise ValueError("unbalanced parenthesis in formula")
    if not stack[0]:
        raise ValueError("formula contains no elements")
    return stack[0]


def _read_number(text, index):
    start = index
    while index < len(text) and text[index].isdigit():
        index += 1
    if start == index:
        return 1, index
    value = int(text[start:index])
    if value == 0:
        raise ValueError("element count cannot be zero")
    return value, index


def molecular_weight(formula):
    """Return molecular weight in g/mol, rounded to 3 decimal places.

    Example: molecular_weight("C9H8O4") returns 180.159.
    """
    counts = parse_formula(formula)
    total = sum(ATOMIC_WEIGHTS[e] * c for e, c in counts.items())
    return round(total, 3)
