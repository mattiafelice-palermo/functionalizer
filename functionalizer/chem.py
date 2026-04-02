"""RDKit-backed chemistry helpers."""

from __future__ import annotations

from pathlib import Path

from .config import ScaffoldSource


def load_rdkit_mol(scaffold: ScaffoldSource):
    """Load scaffold into an RDKit molecule."""
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for this operation. Install it, then rerun.") from exc

    if scaffold.mode == "smiles":
        return Chem.MolFromSmiles(scaffold.value)
    if scaffold.mode == "inchi":
        return Chem.MolFromInchi(scaffold.value)

    path = Path(scaffold.value)
    file_format = scaffold.format

    if file_format == "mol":
        return Chem.MolFromMolFile(str(path), sanitize=True, removeHs=False)
    if file_format == "sdf":
        supplier = Chem.SDMolSupplier(str(path), sanitize=True, removeHs=False)
        return next((mol for mol in supplier if mol is not None), None)
    if file_format == "pdb":
        return Chem.MolFromPDBFile(str(path), sanitize=True, removeHs=False)
    if file_format == "xyz":
        mol = Chem.MolFromXYZFile(str(path))
        if mol is None:
            return None
        try:
            from rdkit.Chem import rdDetermineBonds

            rdDetermineBonds.DetermineBonds(mol)
        except Exception:
            # Keep best-effort behavior for XYZ inputs without bond inference.
            pass
        return mol

    raise ValueError(f"Unsupported scaffold file format: {file_format}")


def aromatic_c_h_site_indices(scaffold: ScaffoldSource) -> tuple[int, ...]:
    """Return atom indices for aromatic carbons currently bonded to H."""
    mol = normalized_scaffold_mol(scaffold)
    if mol is None:
        raise ValueError("Could not parse scaffold into an RDKit molecule")

    indices: list[int] = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        if not atom.GetIsAromatic():
            continue
        # Includes both explicit and implicit hydrogens.
        if atom.GetTotalNumHs() < 1:
            continue
        indices.append(atom.GetIdx())

    return tuple(indices)


def all_c_h_site_indices(scaffold: ScaffoldSource) -> tuple[int, ...]:
    """Return atom indices for all carbons currently bonded to H."""
    mol = normalized_scaffold_mol(scaffold)
    if mol is None:
        raise ValueError("Could not parse scaffold into an RDKit molecule")

    indices: list[int] = []
    for atom in mol.GetAtoms():
        if atom.GetAtomicNum() != 6:
            continue
        if atom.GetTotalNumHs() < 1:
            continue
        indices.append(atom.GetIdx())

    return tuple(indices)


def normalized_scaffold_mol(scaffold: ScaffoldSource):
    """Load scaffold and normalize to heavy-atom form with implicit H counts."""
    try:
        from rdkit import Chem
    except ImportError as exc:
        raise ValueError("RDKit is required for this operation. Install it, then rerun.") from exc

    mol = load_rdkit_mol(scaffold)
    if mol is None:
        return None
    work = Chem.Mol(mol)
    work = Chem.RemoveHs(work, sanitize=True)
    Chem.SanitizeMol(work)
    return work


def site_h_capacities(scaffold: ScaffoldSource, site_atom_indices: tuple[int, ...]) -> dict[int, int]:
    """Return max replaceable hydrogens for each selected site atom index."""
    mol = normalized_scaffold_mol(scaffold)
    if mol is None:
        raise ValueError("Could not parse scaffold into an RDKit molecule")

    capacities: dict[int, int] = {}
    for idx in site_atom_indices:
        atom = mol.GetAtomWithIdx(idx)
        capacities[idx] = int(atom.GetTotalNumHs())
    return capacities
