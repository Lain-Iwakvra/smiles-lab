"""Tests de la nomenclature UICPA : normalisation, OPSIN, openclatura."""

from __future__ import annotations

import pytest
from rdkit import Chem

from smiles_lab import nomenclature

requires_opsin = pytest.mark.skipif(
    not nomenclature.opsin_available(),
    reason="OPSIN ou Java 11+ indisponible",
)


def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return mol


def _canonical(smiles: str) -> str:
    return Chem.MolToSmiles(_mol(smiles))


# ---------------------------------------------------------------------------
# Normalisation et dictionnaire français
# ---------------------------------------------------------------------------


def test_normalize_name_accents_espaces_et_ponctuation() -> None:
    assert nomenclature.normalize_name("  Acide  Éthanoïque  ") == "Acide Ethanoique"
    assert nomenclature.normalize_name("benzène.") == "benzene"
    assert nomenclature.normalize_name("chlorure d’ammonium") == "chlorure d'ammonium"
    assert nomenclature.normalize_name("acide – benzoïque") == "acide - benzoique"


def test_normalize_name_stereo_descriptors_en_majuscules() -> None:
    assert (
        nomenclature.normalize_name("acide (2r)-2-hydroxypropanoique")
        == "acide (2R)-2-hydroxypropanoique"
    )


# ---------------------------------------------------------------------------
# Nom → structure (OPSIN)
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("name", "expected_smiles"),
    [
        ("acide acetique", "CC(=O)O"),
        ("acide benzoique", "O=C(O)c1ccccc1"),
        ("benzene", "c1ccccc1"),
        ("ethanol", "CCO"),
        ("uree", "NC(N)=O"),
        ("aspirine", "CC(=O)Oc1ccccc1C(=O)O"),
        ("cafeine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
        ("paracetamol", "CC(=O)Nc1ccc(O)cc1"),
        ("ibuprofene", "CC(C)Cc1ccc(C(C)C(=O)O)cc1"),
        ("acide 2-acetyloxybenzoique", "CC(=O)Oc1ccccc1C(=O)O"),
        ("chlorure de sodium", "[Na+].[Cl-]"),
        ("acetate d'ethyle", "CCOC(C)=O"),
        ("naphtalene", "c1ccc2ccccc2c1"),
        ("chloroforme", "ClC(Cl)Cl"),
    ],
)
@requires_opsin
def test_name_to_mol_francais(name: str, expected_smiles: str) -> None:
    assert _canonical(Chem.MolToSmiles(nomenclature.name_to_mol(name))) == _canonical(
        expected_smiles
    )


@requires_opsin
def test_name_to_mol_stereochimie() -> None:
    mol = nomenclature.name_to_mol("acide (2R)-2-hydroxypropanoique")
    centers = Chem.FindMolChiralCenters(
        mol, includeUnassigned=False, useLegacyImplementation=False
    )
    assert len(centers) == 1


@requires_opsin
def test_name_to_mol_nom_invalide() -> None:
    with pytest.raises(nomenclature.NomenclatureError):
        nomenclature.name_to_mol("xyzzy molécule imaginaire")


def test_name_to_mol_vide() -> None:
    with pytest.raises(nomenclature.NomenclatureError):
        nomenclature.name_to_mol("   ")


def test_opsin_available_est_un_booleen() -> None:
    assert isinstance(nomenclature.opsin_available(), bool)


# ---------------------------------------------------------------------------
# Structure → nom (openclatura + vérification OPSIN)
# ---------------------------------------------------------------------------


@requires_opsin
@pytest.mark.parametrize(
    ("smiles", "english", "french"),
    [
        ("CCO", "ethanol", "éthanol"),
        ("CC(=O)O", "acetic acid", "acide acétique"),
        ("c1ccccc1", "benzene", "benzène"),
        ("[Na+].[Cl-]", "sodium chloride", "chlorure de sodium"),
    ],
)
def test_mol_to_iupac_simple(smiles: str, english: str, french: str) -> None:
    result = nomenclature.mol_to_iupac(_mol(smiles))
    assert result is not None
    assert result.english == english
    assert result.french == french
    assert result.verified is True


@requires_opsin
def test_mol_to_iupac_aspirine() -> None:
    result = nomenclature.mol_to_iupac(
        _mol("CC(=O)Oc1ccccc1C(=O)O")
    )
    assert result is not None
    assert "benzoic acid" in result.english
    assert "acétyloxy" in result.french
    assert "benzoïque" in result.french
    assert result.verified is True


@requires_opsin
def test_mol_to_iupac_paracetamol() -> None:
    result = nomenclature.mol_to_iupac(_mol("CC(=O)Nc1ccc(O)cc1"))
    assert result is not None
    assert "acetamide" in result.english
    assert "acétamide" in result.french
    assert result.verified is True


@requires_opsin
def test_mol_to_iupac_cafeine() -> None:
    result = nomenclature.mol_to_iupac(
        _mol("Cn1cnc2c1c(=O)n(C)c(=O)n2C")
    )
    assert result is not None
    assert "trimethyl" in result.english
    assert "triméthyl" in result.french
    assert result.verified is True


@requires_opsin
def test_mol_to_iupac_sel() -> None:
    result = nomenclature.mol_to_iupac(_mol("[Na+].[Cl-]"))
    assert result is not None
    assert result.english == "sodium chloride"
    assert result.french == "chlorure de sodium"
    assert result.verified is True


def test_mol_to_iupac_sans_verification() -> None:
    result = nomenclature.mol_to_iupac(_mol("CCO"), require_verified=False)
    assert result is not None
    assert result.english == "ethanol"


# ---------------------------------------------------------------------------
# Vérification aller-retour
# ---------------------------------------------------------------------------


@requires_opsin
def test_verify_name_correct() -> None:
    assert nomenclature.verify_name("ethanol", _mol("CCO")) is True


@requires_opsin
def test_verify_name_incorrect() -> None:
    assert nomenclature.verify_name("benzene", _mol("CCO")) is False
    assert nomenclature.verify_name("xyzzy", _mol("CCO")) is False


# ---------------------------------------------------------------------------
# Traduction française
# ---------------------------------------------------------------------------


@pytest.mark.parametrize(
    ("english", "french"),
    [
        ("acetic acid", "acide acétique"),
        ("benzoic acid", "acide benzoïque"),
        ("acetylsalicylic acid", "acide acétylsalicylique"),
        ("ascorbic acid", "acide ascorbique"),
        ("sodium chloride", "chlorure de sodium"),
        ("sodium bicarbonate", "hydrogénocarbonate de sodium"),
        ("potassium permanganate", "permanganate de potassium"),
        ("iron(III) chloride", "chlorure de fer(III)"),
        ("copper(II) sulfate", "sulfate de cuivre(II)"),
        ("ethyl acetate", "acétate d'éthyle"),
        ("methyl benzoate", "benzoate de méthyle"),
        ("propan-2-one", "propan-2-one"),
        ("methanesulfonic acid", "acide méthanesulfonique"),
        ("ethanol", "éthanol"),
        ("benzene", "benzène"),
        ("phenol", "phénol"),
        ("water", "eau"),
        ("ammonia", "ammoniac"),
        ("hydrogen peroxide", "peroxyde d'hydrogène"),
        ("bicyclo[2.2.1]heptane", "bicyclo[2.2.1]heptane"),
    ],
)
def test_iupac_to_french(english: str, french: str) -> None:
    assert nomenclature.iupac_to_french(english) == french


def test_iupac_to_french_noms_complexes() -> None:
    assert (
        nomenclature.iupac_to_french(
            "2-(4-(2-methylpropyl)phenyl)propanoic acid"
        )
        == "acide 2-(4-(2-méthylpropyl)phényl)propanoïque"
    )
    assert (
        nomenclature.iupac_to_french("N-(4-hydroxyphenyl)acetamide")
        == "N-(4-hydroxyphényl)acétamide"
    )
    assert (
        nomenclature.iupac_to_french(
            "1,3,7-trimethyl-3,7-dihydro-1H-purine-2,6-dione"
        )
        == "1,3,7-triméthyl-3,7-dihydro-1H-purine-2,6-dione"
    )


def test_iupac_to_french_vide() -> None:
    assert nomenclature.iupac_to_french("") == ""


def test_iupac_to_french_inconnu_reste_inchange() -> None:
    assert nomenclature.iupac_to_french("unknown compound") == "unknown compound"


# ---------------------------------------------------------------------------
# Résolution d'une saisie
# ---------------------------------------------------------------------------


def test_resolve_input_smiles() -> None:
    resolved = nomenclature.resolve_input("CCO")
    assert resolved.kind == "smiles"
    assert _canonical(Chem.MolToSmiles(resolved.mol)) == "CCO"


def test_resolve_input_smiles_mode_strict() -> None:
    with pytest.raises(Exception):
        nomenclature.resolve_input("éthanol", mode="smiles")


@requires_opsin
def test_resolve_input_nom_auto() -> None:
    resolved = nomenclature.resolve_input("éthanol")
    assert resolved.kind == "iupac"
    assert _canonical(Chem.MolToSmiles(resolved.mol)) == "CCO"


@requires_opsin
def test_resolve_input_nom_mode_strict() -> None:
    resolved = nomenclature.resolve_input("acide acétique", mode="iupac")
    assert resolved.kind == "iupac"
    assert _canonical(Chem.MolToSmiles(resolved.mol)) == "CC(=O)O"


def test_resolve_input_mode_inconnu() -> None:
    with pytest.raises(ValueError):
        nomenclature.resolve_input("CCO", mode="formule")
