"""Moteur chimique : lecture SMILES, rendu 2D et génération 3D.

Toutes les fonctions de ce module sont indépendantes de l'interface graphique
et peuvent donc être testées en mode « headless ».
"""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import AllChem, Descriptors, rdDepictor, rdMolDescriptors
from rdkit.Chem.Draw import rdMolDraw2D

# CoordGen produit des schémas 2D plus propres que l'algorithme historique.
rdDepictor.SetPreferCoordGen(True)


class SmilesError(ValueError):
    """SMILES vide ou impossible à interpréter."""


@dataclass(frozen=True)
class MoleculeInfo:
    """Quelques propriétés calculées affichées sous la structure."""

    formula: str
    mol_weight: float
    num_atoms: int
    num_heavy_atoms: int
    num_rings: int
    num_stereocenters: int
    charge: int

    def summary(self) -> str:
        charge = "" if self.charge == 0 else f"  ·  Charge : {self.charge:+d}"
        return (
            f"Formule : {self.formula}   ·   "
            f"Masse molaire : {self.mol_weight:.2f} g/mol   ·   "
            f"Atomes : {self.num_atoms} (dont {self.num_heavy_atoms} lourds)   ·   "
            f"Cyles : {self.num_rings}   ·   "
            f"Stéréocentres : {self.num_stereocenters}"
            f"{charge}"
        )


def parse_smiles(smiles: str) -> Chem.Mol:
    """Convertit un SMILES en molécule RDKit.

    Lève :class:`SmilesError` si la chaîne est vide ou invalide.
    """
    text = (smiles or "").strip()
    if not text:
        raise SmilesError("Veuillez saisir une notation SMILES.")
    mol = Chem.MolFromSmiles(text)
    if mol is None:
        raise SmilesError(
            "SMILES invalide : la chaîne n'a pas pu être interprétée. "
            "Vérifiez la syntaxe (parenthèses, cycles, charges…)."
        )
    return mol


def compute_info(mol: Chem.Mol) -> MoleculeInfo:
    """Calcule les propriétés affichées dans la barre d'information."""
    stereocenters = Chem.FindMolChiralCenters(
        mol,
        includeUnassigned=True,
        useLegacyImplementation=False,
    )
    return MoleculeInfo(
        formula=rdMolDescriptors.CalcMolFormula(mol),
        mol_weight=Descriptors.MolWt(mol),
        num_atoms=mol.GetNumAtoms(),
        num_heavy_atoms=mol.GetNumHeavyAtoms(),
        num_rings=rdMolDescriptors.CalcNumRings(mol),
        num_stereocenters=len(stereocenters),
        charge=Chem.GetFormalCharge(mol),
    )


def _prepare_2d(mol: Chem.Mol) -> Chem.Mol:
    """Retourne une copie de la molécule disposant de coordonnées 2D."""
    mol2d = Chem.Mol(mol)
    if mol2d.GetNumConformers() == 0:
        rdDepictor.Compute2DCoords(mol2d)
    return mol2d


def generate_2d_png(mol: Chem.Mol, width: int = 640, height: int = 640) -> bytes:
    """Rend la structure 2D en PNG (octets)."""
    drawer = rdMolDraw2D.MolDraw2DCairo(width, height)
    opts = drawer.drawOptions()
    opts.addStereoAnnotation = True
    opts.bondLineWidth = 2
    opts.padding = 0.08
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, _prepare_2d(mol))
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def generate_2d_svg(mol: Chem.Mol, width: int = 640, height: int = 640) -> str:
    """Rend la structure 2D en SVG (chaîne XML)."""
    drawer = rdMolDraw2D.MolDraw2DSVG(width, height)
    opts = drawer.drawOptions()
    opts.addStereoAnnotation = True
    opts.bondLineWidth = 2
    opts.padding = 0.08
    rdMolDraw2D.PrepareAndDrawMolecule(drawer, _prepare_2d(mol))
    drawer.FinishDrawing()
    return drawer.GetDrawingText()


def compute_3d(mol: Chem.Mol, max_iters: int = 500) -> str:
    """Génère un conformère 3D et renvoie un bloc MOL (V2000).

    Stratégie : ajout des hydrogènes, plongement ETKDGv3, puis optimisation
    MMFF94. Si le plongement échoue (petites molécules, atomes isolés), on
    retombe proprement sur des coordonnées 2D (plan z = 0).
    """
    mol3d = Chem.AddHs(Chem.Mol(mol))

    params = AllChem.ETKDGv3()
    params.randomSeed = 0xF00D
    params.maxIterations = max_iters
    params.useSmallRingTorsions = True

    status = AllChem.EmbedMolecule(mol3d, params)
    if status != 0:
        params.useRandomCoords = True
        status = AllChem.EmbedMolecule(mol3d, params)

    if status != 0:
        # Repli : coordonnées planaires, toujours affichables en 3D.
        rdDepictor.Compute2DCoords(mol3d)
        return Chem.MolToMolBlock(mol3d, confId=0)

    try:
        AllChem.MMFFOptimizeMolecule(mol3d, maxIters=max_iters)
    except Exception:  # pragma: no cover - optimisation best-effort
        pass

    return Chem.MolToMolBlock(mol3d, confId=0)


def molblock_to_sdf(molblock: str) -> str:
    """Transforme un bloc MOL en fichier SDF."""
    body = molblock.rstrip()
    if body.endswith("$$$$"):
        return body + "\n"
    return body + "\n$$$$\n"


def _mol_from_block(molblock: str) -> Chem.Mol:
    mol = Chem.MolFromMolBlock(molblock, removeHs=False)
    if mol is None:  # pragma: no cover - ne devrait pas arriver
        raise SmilesError("Impossible d'interpréter la structure 3D générée.")
    return mol


def molblock_to_pdb(molblock: str) -> str:
    """Transforme un bloc MOL en fichier PDB."""
    return Chem.MolToPDBBlock(_mol_from_block(molblock))


def molblock_to_xyz(molblock: str) -> str:
    """Transforme un bloc MOL en fichier XYZ."""
    return Chem.MolToXYZBlock(_mol_from_block(molblock))
