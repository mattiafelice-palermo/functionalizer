"""Molecule depiction helpers for attachment-site picking."""

from __future__ import annotations

from pathlib import Path

from .config import ScaffoldSource
from .chem import load_rdkit_mol


def write_numbered_scaffold_svg(
    scaffold: ScaffoldSource,
    output_path: Path,
    width: int = 900,
    height: int = 700,
) -> Path:
    """Render scaffold as SVG with atom indices visible."""
    mol = load_rdkit_mol(scaffold)
    if mol is None:
        raise ValueError("Could not parse scaffold into an RDKit molecule")

    try:
        from rdkit.Chem import rdDepictor
        from rdkit.Chem.Draw import rdMolDraw2D
    except ImportError as exc:
        raise ValueError(
            "RDKit is required for pick-sites. Install it, then rerun."
        ) from exc

    rdDepictor.Compute2DCoords(mol)
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.addAtomIndices = True
    opts.addStereoAnnotation = True
    drawer.DrawMolecule(mol)
    drawer.FinishDrawing()
    svg = drawer.GetDrawingText()

    output_path.parent.mkdir(parents=True, exist_ok=True)
    output_path.write_text(svg, encoding="utf-8")
    return output_path
