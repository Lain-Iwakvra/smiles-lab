"""Tests du moteur chimique (sans interface graphique)."""

from __future__ import annotations

import pytest
from rdkit import Chem

from smiles_lab import chemistry


@pytest.mark.parametrize(
    "smiles",
    [
        "CCO",
        "c1ccccc1",
        "CC(=O)Oc1ccccc1C(=O)O",
        "Cn1cnc2c1c(=O)n(C)c(=O)n2C",
        "[Na+].[Cl-]",
    ],
)
def test_parse_smiles_valides(smiles: str) -> None:
    mol = chemistry.parse_smiles(smiles)
    assert isinstance(mol, Chem.Mol)


@pytest.mark.parametrize("smiles", ["", "   ", "ceci n'est pas un smiles", "C((("])
def test_parse_smiles_invalides(smiles: str) -> None:
    with pytest.raises(chemistry.SmilesError):
        chemistry.parse_smiles(smiles)


def test_infos_ethanol() -> None:
    info = chemistry.compute_info(chemistry.parse_smiles("CCO"))
    assert info.formula == "C2H6O"
    assert info.num_heavy_atoms == 3
    assert info.num_atoms == 3
    assert info.mol_weight == pytest.approx(46.07, abs=0.1)


def test_infos_benzene() -> None:
    info = chemistry.compute_info(chemistry.parse_smiles("c1ccccc1"))
    assert info.formula == "C6H6"
    assert info.num_rings == 1


def test_render_2d_png_et_svg() -> None:
    mol = chemistry.parse_smiles("CC(=O)Oc1ccccc1C(=O)O")
    png = chemistry.generate_2d_png(mol, 300, 300)
    svg = chemistry.generate_2d_svg(mol, 300, 300)

    assert isinstance(png, bytes) and len(png) > 1000
    assert png[:8] == b"\x89PNG\r\n\x1a\n"
    assert svg.lstrip().startswith("<?xml") or "<svg" in svg


def test_compute_3d_molblock() -> None:
    mol = chemistry.parse_smiles("CCO")
    block = chemistry.compute_3d(mol)

    assert "V2000" in block or "V3000" in block
    # Les hydrogènes sont ajoutés : éthanol = 9 atomes au total.
    assert block.count("\n") > 9

    # Le bloc doit être relisible par RDKit.
    mol3d = Chem.MolFromMolBlock(block, removeHs=False)
    assert mol3d is not None
    assert mol3d.GetNumConformers() == 1
    assert mol3d.GetConformer().Is3D()


def test_exports_3d() -> None:
    block = chemistry.compute_3d(chemistry.parse_smiles("c1ccccc1"))

    sdf = chemistry.molblock_to_sdf(block)
    pdb = chemistry.molblock_to_pdb(block)
    xyz = chemistry.molblock_to_xyz(block)

    assert "$$$$" in sdf
    assert pdb.startswith("COMPND") or "ATOM" in pdb or "HETATM" in pdb
    first_line = xyz.splitlines()[0].strip()
    assert first_line.isdigit()


def test_molecule_sans_hydrogene_geree() -> None:
    """Un atome isolé n'a pas de géométrie 3D : on attend un repli sans erreur."""
    block = chemistry.compute_3d(chemistry.parse_smiles("[Na+]"))
    assert "V2000" in block or "V3000" in block
