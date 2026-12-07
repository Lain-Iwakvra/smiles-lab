"""Tests du moteur d'estimation de propriétés (sans interface graphique)."""

from __future__ import annotations

import pytest
from rdkit import Chem

from smiles_lab import properties


def _mol(smiles: str) -> Chem.Mol:
    mol = Chem.MolFromSmiles(smiles)
    assert mol is not None
    return mol


# --------------------------------------------------------------------------
# Solubilité — ESOL
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "smiles, low, high",
    [
        ("CCO", -1.0, 1.0),          # miscible, logS proche de 0
        ("c1ccccc1", -3.5, -1.0),    # peu soluble
        ("CC(=O)Oc1ccccc1C(=O)O", -4.0, -0.5),
    ],
)
def test_esol_ordres_de_grandeur(smiles: str, low: float, high: float) -> None:
    estimate = properties.estimate_solubility(_mol(smiles))
    assert low <= estimate.log_s <= high
    assert estimate.molar > 0
    assert estimate.g_per_l > 0


# --------------------------------------------------------------------------
# Masse volumique — Girolami
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "smiles, expected",
    [
        ("c1ccccc1", 0.876),      # benzène
        ("C1CCCCC1", 0.779),      # cyclohexane
        ("CCO", 0.789),           # éthanol
    ],
)
def test_girolami_densite(smiles: str, expected: float) -> None:
    density = properties.estimate_density(_mol(smiles))
    assert density is not None
    # Tolérance large : la méthode est une estimation (±15 %).
    assert density == pytest.approx(expected, rel=0.15)


def test_girolami_rejette_ions_et_inorganiques() -> None:
    assert properties.estimate_density(_mol("[Na+]")) is None
    assert properties.estimate_density(_mol("[Na+].[Cl-]")) is None


# --------------------------------------------------------------------------
# pKa — règles empiriques
# --------------------------------------------------------------------------


@pytest.mark.parametrize(
    "smiles, low, high",
    [
        ("CC(=O)O", 4.0, 5.2),      # acide acétique (réel 4,76)
        ("Nc1ccccc1", 4.0, 5.2),    # aniline (réel 4,6)
        ("c1ccncc1", 4.8, 5.6),     # pyridine (réel 5,2)
        ("Oc1ccccc1", 9.0, 11.0),   # phénol (réel 10)
        ("CCN", 9.5, 11.5),         # éthylamine (réel 10,7)
    ],
)
def test_pka_sites_courants(smiles: str, low: float, high: float) -> None:
    sites = properties.estimate_pka(_mol(smiles))
    assert sites, f"aucun site détecté pour {smiles}"
    assert any(low <= site.pka <= high for site in sites)


def test_pka_amide_non_detecte() -> None:
    # L'azote d'un amide n'est pas basique : aucun site ne doit être proposé.
    assert properties.estimate_pka(_mol("CC(=O)N")) == []


def test_pka_paracetamol_detecte_le_phenol() -> None:
    sites = properties.estimate_pka(_mol("CC(=O)Nc1ccc(O)cc1"))
    assert [site.label for site in sites] == ["Phénol"]


# --------------------------------------------------------------------------
# Point de fusion — Joback & Reid
# --------------------------------------------------------------------------


def test_joback_acetone() -> None:
    estimate = properties.estimate_melting_point(_mol("CC(=O)C"))
    assert estimate is not None
    assert estimate.kelvin == pytest.approx(173.5, abs=0.5)
    assert estimate.celsius == pytest.approx(-99.65, abs=0.5)


def test_joback_ions_non_couverts() -> None:
    assert properties.estimate_melting_point(_mol("[Na+]")) is None


# --------------------------------------------------------------------------
# Tableau synthétique
# --------------------------------------------------------------------------


def test_table_structure_et_types() -> None:
    entries = properties.build_property_table(_mol("CC(=O)Oc1ccccc1C(=O)O"))

    kinds = {entry.kind for entry in entries}
    assert kinds <= {"exact", "estimate", "unavailable"}
    assert "exact" in kinds and "estimate" in kinds

    names = [entry.name for entry in entries]
    assert "Masse molaire" in names
    assert any(name.startswith("pKa") for name in names)
    assert "Point de fusion" in names
    assert "Masse volumique" in names
    assert "SMILES canonique" in names
    assert "InChIKey" in names

    # Toutes les lignes sont affichables et étiquetées.
    for entry in entries:
        assert entry.name
        assert entry.value
        assert entry.method
        assert entry.kind in {"exact", "estimate", "unavailable"}


def test_table_sans_site_ionisable() -> None:
    entries = properties.build_property_table(_mol("c1ccccc1"))
    pka = [entry for entry in entries if entry.name == "pKa"]
    assert len(pka) == 1
    assert pka[0].kind == "unavailable"


def test_table_sel_gere_sans_exception() -> None:
    entries = properties.build_property_table(_mol("[Na+].[Cl-]"))
    density = [entry for entry in entries if entry.name == "Masse volumique"]
    assert density and density[0].kind == "unavailable"


def test_table_identifiants_structure() -> None:
    entries = {entry.name: entry for entry in properties.build_property_table(_mol("CCO"))}

    assert entries["SMILES canonique"].value == "CCO"
    assert entries["SMILES canonique"].kind == "exact"
    assert entries["InChIKey"].value == "LFQSCWFLJHTTHZ-UHFFFAOYSA-N"
    assert entries["InChIKey"].kind == "exact"
