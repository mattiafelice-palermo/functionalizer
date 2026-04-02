"""Built-in substituent libraries."""

from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re


@dataclass(frozen=True)
class SubstituentDefinition:
    smiles: str
    charge_delta: int = 0
    multiplicity_delta: int = 0


def load_functional_groups_file(path: Path) -> dict[str, SubstituentDefinition]:
    """Load tab-separated RDKit functional groups file (Label, SMARTS, Notes)."""
    if not path.exists():
        raise ValueError(f"Functional group file does not exist: {path}")
    try:
        from rdkit import Chem  # type: ignore
    except Exception:
        Chem = None
    out: dict[str, SubstituentDefinition] = {}
    for raw in path.read_text(encoding="utf-8", errors="ignore").splitlines():
        line = raw.strip()
        if not line or line.startswith("//"):
            continue
        if line.startswith("-") and set(line) == {"-"}:
            continue
        label = ""
        smarts = ""

        # First try canonical tab-separated parse.
        tab_fields = [p.strip() for p in raw.split("\t") if p.strip()]
        if len(tab_fields) >= 2 and "*" in tab_fields[1]:
            label = tab_fields[0]
            smarts = tab_fields[1]
        else:
            # Fallback for mixed-space formatting:
            # capture label (possibly with spaces) + SMARTS token starting with '*'.
            match = re.match(r"^\s*(?P<label>.+?)\s+(?P<smarts>\*[^ \t]+)(?:\s+.*)?$", raw)
            if match:
                label = match.group("label").strip()
                smarts = match.group("smarts").strip()

        if not label or not smarts:
            continue
        charge_delta = _infer_charge_delta_from_pattern(smarts, Chem)
        out[label] = SubstituentDefinition(smiles=smarts, charge_delta=charge_delta)
    if not out:
        raise ValueError(f"No functional groups parsed from file: {path}")
    return out


def _infer_charge_delta_from_pattern(pattern: str, Chem) -> int:
    """Infer net substituent charge from SMARTS/SMILES pattern.

    The dummy attachment atom ([*] / *) is ignored in the net-charge sum.
    Falls back to 0 when RDKit is unavailable or parsing fails.
    """
    textual = _infer_charge_delta_textual(pattern)

    if Chem is None:
        return textual

    rdkit_total: int | None = None
    mol = Chem.MolFromSmarts(pattern)
    if mol is None:
        mol = Chem.MolFromSmiles(pattern)
    if mol is not None:
        total = 0
        for atom in mol.GetAtoms():
            if atom.GetAtomicNum() == 0:
                continue
            total += atom.GetFormalCharge()
        rdkit_total = int(total)

    if rdkit_total is None:
        return textual
    if rdkit_total != 0:
        return rdkit_total
    return textual


def _infer_charge_delta_textual(pattern: str) -> int:
    """Infer net formal charge directly from bracket atom SMARTS tokens."""
    total = 0
    for match in re.finditer(r"\[([^\]]+)\]", pattern):
        token = match.group(1).strip()
        if not token or token == "*":
            continue
        for charge_match in re.finditer(r"([+-]+)(\d*)", token):
            signs = charge_match.group(1)
            digits = charge_match.group(2)
            magnitude = int(digits) if digits else len(signs)
            sign = 1 if signs[0] == "+" else -1
            total += sign * magnitude
    return total


def is_attachable_pattern(pattern: str) -> bool:
    """Return True when pattern can be converted to a concrete attachable fragment."""
    try:
        from rdkit import Chem
    except Exception:
        # If RDKit isn't available, defer validation.
        return True

    frag = _fragment_from_pattern(pattern, Chem)
    if frag is None:
        return False

    dummy_atoms = [a for a in frag.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummy_atoms) != 1:
        return False
    if dummy_atoms[0].GetDegree() != 1:
        return False
    return True


def attachment_bond_order(pattern: str) -> int:
    """Return attachment bond order implied by the dummy bond in pattern.

    Returns:
      1 for single/unspecified/aromatic
      2 for double
      3 for triple
    """
    try:
        from rdkit import Chem
    except Exception:
        return 1

    frag = _fragment_from_pattern(pattern, Chem)
    if frag is None:
        raise ValueError(f"Pattern could not be parsed as attachable SMARTS/SMILES: {pattern}")

    dummy_atoms = [a for a in frag.GetAtoms() if a.GetAtomicNum() == 0]
    if len(dummy_atoms) != 1:
        raise ValueError(
            "Substituent pattern must contain exactly one dummy attachment atom "
            f"('*' or '[*]'): {pattern}"
        )
    dummy = dummy_atoms[0]
    if dummy.GetDegree() != 1:
        raise ValueError(
            "Substituent attachment dummy atom must have exactly one neighbor: "
            f"{pattern}"
        )
    neigh = dummy.GetNeighbors()[0]
    bond = frag.GetBondBetweenAtoms(dummy.GetIdx(), neigh.GetIdx())
    if bond is None:
        return 1
    bt = bond.GetBondType()
    if bt == Chem.BondType.DOUBLE:
        return 2
    if bt == Chem.BondType.TRIPLE:
        return 3
    return 1


def _fragment_from_pattern(pattern: str, Chem):
    looks_like_smarts = any(ch in pattern for ch in (";", ",", "$", "!", "&"))
    if looks_like_smarts:
        query = Chem.MolFromSmarts(pattern)
        if query is None:
            return None
        return _query_mol_to_fragment(query, Chem)

    frag = Chem.MolFromSmiles(pattern)
    if frag is not None:
        return frag

    query = Chem.MolFromSmarts(pattern)
    if query is None:
        return None
    return _query_mol_to_fragment(query, Chem)


def _query_mol_to_fragment(query, Chem):
    rw = Chem.RWMol()
    idx_map: dict[int, int] = {}
    for atom in query.GetAtoms():
        q_idx = atom.GetIdx()
        anum = atom.GetAtomicNum()
        if anum == 0:
            new_atom = Chem.Atom(0)
        else:
            new_atom = Chem.Atom(anum)
            new_atom.SetFormalCharge(atom.GetFormalCharge())
            if atom.GetIsAromatic():
                new_atom.SetIsAromatic(True)
        idx_map[q_idx] = rw.AddAtom(new_atom)

    for bond in query.GetBonds():
        b0 = idx_map[bond.GetBeginAtomIdx()]
        b1 = idx_map[bond.GetEndAtomIdx()]
        bt = bond.GetBondType()
        if bt == Chem.BondType.UNSPECIFIED:
            bt = Chem.BondType.SINGLE
        rw.AddBond(b0, b1, bt)
        if bond.GetIsAromatic():
            rw.GetBondBetweenAtoms(b0, b1).SetIsAromatic(True)

    mol = rw.GetMol()
    try:
        Chem.SanitizeMol(mol)
    except Exception:
        return None
    return mol
