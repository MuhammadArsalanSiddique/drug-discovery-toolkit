"""Simple SMILES basics: explicit atom counting.

This is a teaching helper, not a full cheminformatics parser. It counts
explicit atoms only; implicit hydrogens are not counted. Bond symbols,
branch parentheses, ring-closure digits, and charges are ignored.
"""

_AROMATIC = {"c": "C", "n": "N", "o": "O", "s": "S", "p": "P"}
_TWO_LETTER = {"Cl", "Br"}
_SINGLE = set("BCNOPSFI")
_IGNORED = set("-=#:/\\().0123456789")


def count_atoms_in_smiles(smiles):
    """Count explicit atoms in a SMILES string.

    Examples:
        "CCO" (ethanol) -> {"C": 2, "O": 1}
        "c1ccccc1" (benzene) -> {"C": 6}
        "CC(=O)Oc1ccccc1C(=O)O" (aspirin) -> {"C": 9, "O": 4}

    Bracket atoms such as [NH4+] count as their element (N). Aromatic
    lower-case c/n/o/s/p count as C/N/O/S/P. Raises ValueError for empty
    or unsupported input.
    """
    if not isinstance(smiles, str) or not smiles.strip():
        raise ValueError("smiles must be a non-empty string")
    smiles = smiles.strip()
    counts = {}
    i = 0
    while i < len(smiles):
        char = smiles[i]
        if char in _IGNORED:
            i += 1
            continue
        if char == "[":
            end = smiles.find("]", i)
            if end == -1:
                raise ValueError("unclosed bracket atom in SMILES")
            element = _bracket_element(smiles[i + 1:end])
            counts[element] = counts.get(element, 0) + 1
            i = end + 1
            continue
        two = smiles[i:i + 2]
        if two in _TWO_LETTER:
            counts[two] = counts.get(two, 0) + 1
            i += 2
            continue
        if char in _AROMATIC:
            element = _AROMATIC[char]
            counts[element] = counts.get(element, 0) + 1
            i += 1
            continue
        if char in _SINGLE:
            counts[char] = counts.get(char, 0) + 1
            i += 1
            continue
        raise ValueError("unsupported character in SMILES: " + char)
    if not counts:
        raise ValueError("no atoms found in SMILES")
    return counts


def _bracket_element(content):
    """Extract the element symbol from bracket-atom content like 13CH3."""
    j = 0
    while j < len(content) and content[j].isdigit():
        j += 1
    if j >= len(content):
        raise ValueError("bracket atom has no element")
    if content[j] in _AROMATIC:
        return _AROMATIC[content[j]]
    if content[j].isupper():
        if j + 1 < len(content) and content[j + 1].islower():
            return content[j:j + 2]
        return content[j]
    raise ValueError("unsupported bracket atom: [" + content + "]")


def heavy_atom_count(smiles):
    """Return the number of explicit non-hydrogen atoms in a SMILES string."""
    return sum(c for e, c in count_atoms_in_smiles(smiles).items() if e != "H")
