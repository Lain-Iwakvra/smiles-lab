"""Estimation de propriétés physico-chimiques à partir de la structure.

Choix méthodologiques (toutes les estimations sont réalisées hors-ligne) :

* **Descripteurs topologiques** : RDKit, fiables et déterministes.
* **Solubilité aqueuse** : modèle ESOL de Delaney (2004), erreur ~0,7–1 log.
* **Masse volumique** : méthode de Girolami (1994) pour liquides à ~20 °C,
  avec les corrections de groupes (cycles, alcools, acides, amines, amides,
  sulfoxydes/sulfones). Erreur ~0,05 g/cm³.
* **pKa** : règles empiriques par groupes fonctionnels (SMARTS / analyse
  locale). Erreur ~1–2 unités ; pertinent pour comparer des molécules d'une
  même famille chimique.
* **Point de fusion** : contributions de groupes de Joback & Reid (1987).
  Fiabilité faible (erreur typique ±40–60 °C, pire pour les arômes).

Ces valeurs sont des **estimations** : elles ne remplacent pas des mesures
expérimentales et sont étiquetées comme telles dans l'interface.
"""

from __future__ import annotations

from dataclasses import dataclass

from rdkit import Chem
from rdkit.Chem import Descriptors, rdMolDescriptors

# --------------------------------------------------------------------------
# Structures de données
# --------------------------------------------------------------------------


@dataclass(frozen=True)
class PkaSite:
    """Un site ionisable identifié dans la molécule."""

    kind: str  # "acide" ou "base"
    label: str
    pka: float
    uncertainty: float
    atom_idx: int


@dataclass(frozen=True)
class SolubilityEstimate:
    log_s: float
    molar: float
    g_per_l: float


@dataclass(frozen=True)
class MeltingEstimate:
    kelvin: float
    celsius: float


@dataclass(frozen=True)
class PropertyEntry:
    """Une ligne du tableau de propriétés."""

    name: str
    value: str
    unit: str
    kind: str  # "exact", "estimate", "unavailable"
    method: str
    note: str = ""


# --------------------------------------------------------------------------
# Solubilité aqueuse — modèle ESOL (Delaney, 2004)
# --------------------------------------------------------------------------


def estimate_solubility(mol: Chem.Mol) -> SolubilityEstimate:
    """Estime la solubilité aqueuse (logS en mol/L) via le modèle ESOL.

    ``logS = 0,16 - 0,63·logP - 0,0062·MW + 0,066·NRot - 0,74·AP``
    """
    logp = Descriptors.MolLogP(mol)
    mw = Descriptors.MolWt(mol)
    rot = Descriptors.NumRotatableBonds(mol)

    num_atoms = mol.GetNumAtoms()
    aromatic = sum(1 for atom in mol.GetAtoms() if atom.GetIsAromatic())
    aromatic_proportion = aromatic / num_atoms if num_atoms else 0.0

    log_s = (
        0.16
        - 0.63 * logp
        - 0.0062 * mw
        + 0.066 * rot
        - 0.74 * aromatic_proportion
    )
    molar = 10.0**log_s
    return SolubilityEstimate(
        log_s=log_s,
        molar=molar,
        g_per_l=molar * mw,
    )


# --------------------------------------------------------------------------
# Masse volumique — méthode de Girolami (1994)
# --------------------------------------------------------------------------

# Volumes relatifs par plage de numéro atomique (Girolami, J. Chem. Educ. 1994).
_VOLUME_RANGES: tuple[tuple[int, int, float], ...] = (
    (1, 1, 1.0),      # H
    (3, 9, 2.0),      # Li → F
    (11, 17, 4.0),    # Na → Cl
    (19, 35, 5.0),    # K → Br
    (37, 53, 7.5),    # Rb → I
    (55, 83, 9.0),    # Cs → Bi
)


def _atomic_volume(atomic_num: int) -> float | None:
    for low, high, volume in _VOLUME_RANGES:
        if low <= atomic_num <= high:
            return volume
    return None


def _is_carbonyl_carbon(atom: Chem.Atom) -> bool:
    if atom.GetSymbol() != "C":
        return False
    return any(
        bond.GetBondType() == Chem.BondType.DOUBLE
        and bond.GetOtherAtom(atom).GetSymbol() == "O"
        for bond in atom.GetBonds()
    )


def _ring_systems(mol: Chem.Mol) -> list[tuple[list[tuple[int, ...]], set[int]]]:
    """Regroupe les cycles fusionnés en systèmes de cycles."""
    rings = [tuple(r) for r in mol.GetRingInfo().AtomRings()]
    if not rings:
        return []

    parent = list(range(len(rings)))

    def find(i: int) -> int:
        while parent[i] != i:
            parent[i] = parent[parent[i]]
            i = parent[i]
        return i

    def union(i: int, j: int) -> None:
        ri, rj = find(i), find(j)
        if ri != rj:
            parent[rj] = ri

    ring_sets = [set(r) for r in rings]
    for i in range(len(rings)):
        for j in range(i + 1, len(rings)):
            if ring_sets[i] & ring_sets[j]:
                union(i, j)

    groups: dict[int, list[int]] = {}
    for i in range(len(rings)):
        groups.setdefault(find(i), []).append(i)

    systems = []
    for indices in groups.values():
        atom_union: set[int] = set()
        for i in indices:
            atom_union |= ring_sets[i]
        systems.append(([rings[i] for i in indices], atom_union))
    return systems


def _girolami_correction(mol: Chem.Mol) -> float:
    """Corrections de groupes de Girolami (facteur additif, plafonné à 30 %)."""
    correction = 0.0

    # Acides carboxyliques.
    acid_oxygens: set[int] = set()
    acid_count = 0
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "O" or atom.GetTotalNumHs() == 0:
            continue
        neighbours = list(atom.GetNeighbors())
        if len(neighbours) == 1 and _is_carbonyl_carbon(neighbours[0]):
            acid_oxygens.add(atom.GetIdx())
            acid_count += 1
    correction += 0.10 * acid_count

    # Fonctions hydroxyles (alcools et phénols, hors acides carboxyliques).
    hydroxyl_count = sum(
        1
        for atom in mol.GetAtoms()
        if atom.GetSymbol() == "O"
        and atom.GetTotalNumHs() > 0
        and atom.GetIdx() not in acid_oxygens
    )
    correction += 0.10 * hydroxyl_count

    # Amines primaires/secondaires aliphatiques.
    amine_count = 0
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "N" or atom.GetFormalCharge() != 0 or atom.GetIsAromatic():
            continue
        if any(_is_carbonyl_carbon(n) for n in atom.GetNeighbors()):
            continue
        if any(n.GetSymbol() == "S" for n in atom.GetNeighbors()):
            continue
        if atom.GetTotalNumHs() in (1, 2):
            amine_count += 1
    correction += 0.10 * amine_count

    # Amides (une correction par carbonyle porteur d'un azote).
    amide_count = 0
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "C" and _is_carbonyl_carbon(atom):
            if any(n.GetSymbol() == "N" for n in atom.GetNeighbors()):
                amide_count += 1
    correction += 0.10 * amide_count

    # Sulfoxydes / sulfones.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "S":
            continue
        double_oxygen = sum(
            1
            for bond in atom.GetBonds()
            if bond.GetBondType() == Chem.BondType.DOUBLE
            and bond.GetOtherAtom(atom).GetSymbol() == "O"
        )
        if double_oxygen >= 2:
            correction += 0.20
        elif double_oxygen == 1:
            correction += 0.10

    # Cycles : +10 % pour un cycle isolé, +7,5 % par cycle condensé.
    for rings, _atoms in _ring_systems(mol):
        if len(rings) == 1:
            correction += 0.10
        else:
            correction += 0.075 * len(rings)

    return min(correction, 0.30)


def estimate_density(mol: Chem.Mol) -> float | None:
    """Estime la masse volumique d'un liquide à ~20 °C (g/cm³).

    Retourne ``None`` si un élément sort du domaine de validité de Girolami.
    """
    # Méthode prévue pour des liquides organiques neutres : on écarte les
    # ions, sels et espèces inorganiques pour ne pas produire de valeur absurde.
    if Chem.GetFormalCharge(mol) != 0:
        return None
    if not any(atom.GetAtomicNum() == 6 for atom in mol.GetAtoms()):
        return None

    mol_h = Chem.AddHs(mol)
    scaled_volume = 0.0
    for atom in mol_h.GetAtoms():
        volume = _atomic_volume(atom.GetAtomicNum())
        if volume is None:
            return None
        scaled_volume += volume
    if scaled_volume <= 0.0:
        return None

    mw = Descriptors.MolWt(mol)
    base_density = mw / (5.0 * scaled_volume)
    return base_density * (1.0 + _girolami_correction(mol))


# --------------------------------------------------------------------------
# pKa — règles empiriques par groupes fonctionnels
# --------------------------------------------------------------------------


def estimate_pka(mol: Chem.Mol) -> list[PkaSite]:
    """Identifie les sites ionisables et estime leur pKa.

    Les valeurs sont des ordres de grandeur (acides carboxyliques ~4,8,
    phénols ~10, amines aliphatiques ~10,5, anilines ~4,6, pyridines ~5,2).
    Utile pour comparer des molécules d'une même famille.
    """
    sites: list[PkaSite] = []
    acid_oxygens: set[int] = set()

    # Acides carboxyliques.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "O" or atom.GetTotalNumHs() == 0:
            continue
        neighbours = list(atom.GetNeighbors())
        if len(neighbours) == 1 and _is_carbonyl_carbon(neighbours[0]):
            carbon = neighbours[0]
            aromatic_attached = any(
                n.GetIsAromatic() for n in carbon.GetNeighbors() if n.GetSymbol() == "C"
            )
            sites.append(
                PkaSite(
                    kind="acide",
                    label="Acide carboxylique",
                    pka=4.2 if aromatic_attached else 4.8,
                    uncertainty=0.8,
                    atom_idx=atom.GetIdx(),
                )
            )
            acid_oxygens.add(atom.GetIdx())

    # Phénols et alcools.
    for atom in mol.GetAtoms():
        if (
            atom.GetSymbol() != "O"
            or atom.GetTotalNumHs() == 0
            or atom.GetIdx() in acid_oxygens
        ):
            continue
        neighbours = list(atom.GetNeighbors())
        if len(neighbours) != 1:
            continue
        neighbour = neighbours[0]
        if neighbour.GetIsAromatic():
            sites.append(
                PkaSite("acide", "Phénol", 10.0, 1.0, atom.GetIdx())
            )
        elif neighbour.GetSymbol() == "C" and not neighbour.GetIsAromatic():
            sites.append(PkaSite("acide", "Alcool", 16.0, 1.5, atom.GetIdx()))

    # Thiols.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() == "S" and atom.GetTotalNumHs() > 0:
            sites.append(PkaSite("acide", "Thiol", 10.5, 1.0, atom.GetIdx()))

    # Azotes.
    for atom in mol.GetAtoms():
        if atom.GetSymbol() != "N" or atom.GetFormalCharge() != 0:
            continue

        if atom.GetIsAromatic():
            if atom.GetTotalNumHs() > 0:  # type pyrrole : non basique
                continue
            if any(_is_carbonyl_carbon(n) for n in atom.GetNeighbors()):
                continue
            ring_systems = [
                (rings, atoms)
                for rings, atoms in _ring_systems(mol)
                if atom.GetIdx() in atoms
            ]
            # Évite les faux positifs des purines/pyrimidinones fusionnées.
            if ring_systems and len(ring_systems[0][0]) > 1:
                if any(
                    mol.GetAtomWithIdx(i).GetSymbol() == "C"
                    and _is_carbonyl_carbon(mol.GetAtomWithIdx(i))
                    for i in ring_systems[0][1]
                ):
                    continue
            sizes = {
                len(ring)
                for ring in mol.GetRingInfo().AtomRings()
                if atom.GetIdx() in ring
            }
            if 6 in sizes:
                sites.append(PkaSite("base", "Pyridine", 5.2, 0.6, atom.GetIdx()))
            elif 5 in sizes:
                sites.append(
                    PkaSite("base", "Imidazole / pyrazole", 7.0, 1.0, atom.GetIdx())
                )
            continue

        if any(b.GetBondType() == Chem.BondType.TRIPLE for b in atom.GetBonds()):
            continue  # nitrile, alcyne azoté…
        if any(_is_carbonyl_carbon(n) for n in atom.GetNeighbors()):
            continue  # amide
        if any(n.GetSymbol() == "S" for n in atom.GetNeighbors()):
            continue  # sulfonamide
        if any(n.GetSymbol() in ("N", "O") for n in atom.GetNeighbors()):
            continue  # hydrazine, hydroxylamine…

        if any(n.GetIsAromatic() for n in atom.GetNeighbors()):
            sites.append(PkaSite("base", "Aniline", 4.6, 0.8, atom.GetIdx()))
            continue

        num_h = atom.GetTotalNumHs()
        if num_h >= 2:
            label, pka = "Amine aliphatique primaire", 10.6
        elif num_h == 1:
            label, pka = "Amine aliphatique secondaire", 10.8
        else:
            label, pka = "Amine aliphatique tertiaire", 10.3
        sites.append(PkaSite("base", label, pka, 1.0, atom.GetIdx()))

    sites.sort(key=lambda site: site.pka)
    return sites


# --------------------------------------------------------------------------
# Point de fusion — contributions de groupes de Joback & Reid (1987)
# --------------------------------------------------------------------------

# (nom, SMARTS, contribution Tm en K, priorité = nb d'atomes avec H)
_JOBACK_GROUPS: tuple[tuple[str, str, float | None, int], ...] = (
    ("CH3", r"[CX4H3]", -5.10, 4),
    ("CH2", r"[!R;CX4H2]", 11.27, 3),
    ("CH", r"[!R;CX4H]", 12.64, 2),
    ("C", r"[!R;CX4H0]", 46.43, 1),
    ("=CH2", r"[CX3H2]", -4.32, 3),
    ("=CH-", r"[!R;CX3H1;!$([CX3H1](=O))]", 8.73, 2),
    ("=C<", r"[$([!R;#6X3H0]);!$([!R;#6X3H0]=[#8])]", 11.14, 1),
    ("=C=", r"[$([CX2H0](=*)=*)]", 17.78, 1),
    ("CH (alcyne)", r"[$([CX2H1]#[!#7])]", -11.18, 2),
    ("C (alcyne)", r"[$([CX2H0]#[!#7])]", 64.32, 1),
    ("CH2 (cycle)", r"[R;CX4H2]", 7.75, 3),
    ("CH (cycle)", r"[R;CX4H]", 19.88, 2),
    ("C (cycle)", r"[R;CX4H0]", 60.15, 1),
    ("=CH- (cycle)", r"[R;CX3H1,cX3H1]", 8.13, 2),
    ("=C< (cycle)", r"[$([R;#6X3H0]);!$([R;#6X3H0]=[#8])]", 37.02, 1),
    ("F", r"[F]", -15.78, 1),
    ("Cl", r"[Cl]", 13.55, 1),
    ("Br", r"[Br]", 43.43, 1),
    ("I", r"[I]", 41.69, 1),
    ("OH (alcool)", r"[OX2H;!$([OX2H]-[#6]=[O]);!$([OX2H]-a)]", 44.45, 2),
    ("OH (phénol)", r"[OX2H;$([OX2H]-a)]", 82.83, 2),
    ("O (éther)", r"[OX2H0;!R;!$([OX2H0]-[#6]=[#8])]", 22.23, 1),
    ("O (cycle)", r"[#8X2H0;R;!$([#8X2H0]~[#6]=[#8])]", 23.05, 1),
    ("C=O", r"[$([CX3H0](=[OX1]));!$([CX3](=[OX1])-[OX2]);!R]=O", 61.20, 2),
    ("C=O (cycle)", r"[$([#6X3H0](=[OX1]));!$([#6X3](=[#8X1])~[#8X2]);R]=O", 75.97, 2),
    ("Aldéhyde", r"[CH;D2;$(C-!@C)](=O)", 36.90, 3),
    ("COOH", r"[OX2H]-[C]=O", 155.50, 4),
    ("Ester", r"[#6X3H0;!$([#6X3H0](~O)(~O)(~O))](=[#8X1])[#8X2H0]", 53.60, 3),
    ("=O (autre)", r"[OX1H0;!$([OX1H0]~[#6X3]);!$([OX1H0]~[#7X3]~[#8])]", 2.08, 1),
    ("NH2", r"[NX3H2]", 66.89, 3),
    ("NH", r"[NX3H1;!R]", 52.66, 2),
    ("NH (cycle)", r"[#7X3H1;R]", 101.51, 2),
    ("N", r"[#7X3H0;!$([#7](~O)~O)]", 48.84, 1),
    ("N= (cycle)", r"[#7X2H0;R]", 68.40, 1),
    ("=NH", r"[#7X2H1]", 68.91, 2),
    ("CN", r"[#6X2]#[#7X1H0]", 59.89, 2),
    ("NO2", r"[$([#7X3,#7X3+][!#8])](=[O])~[O-]", 127.24, 3),
    ("SH", r"[SX2H]", 20.09, 2),
    ("S (éther)", r"[#16X2H0;!R]", 34.40, 1),
    ("S (cycle)", r"[#16X2H0;R]", 79.93, 1),
)

_JOBACK_COMPILED: list[tuple[str, Chem.Mol, float | None, int]] = []
for _name, _smarts, _tm, _priority in _JOBACK_GROUPS:
    _pattern = Chem.MolFromSmarts(_smarts)
    if _pattern is not None:
        _JOBACK_COMPILED.append((_name, _pattern, _tm, _priority))


def estimate_melting_point(mol: Chem.Mol) -> MeltingEstimate | None:
    """Estime le point de fusion via Joback & Reid (1987).

    Retourne ``None`` si la fragmentation échoue (groupes non couverts).
    """
    candidates: list[tuple[int, int, int, str, float | None, frozenset[int]]] = []
    for order, (name, pattern, tm, priority) in enumerate(_JOBACK_COMPILED):
        for match in mol.GetSubstructMatches(pattern, uniquify=True):
            atoms = frozenset(match)
            candidates.append((priority, len(match), order, name, tm, atoms))

    candidates.sort(key=lambda item: (-item[0], -item[1], item[2]))

    used: set[int] = set()
    total = 0.0
    complete = True
    for _priority, _size, _order, _name, tm, atoms in candidates:
        if atoms & used:
            continue
        used |= atoms
        if tm is None:
            complete = False
            continue
        total += tm

    heavy_atoms = {atom.GetIdx() for atom in mol.GetAtoms() if atom.GetAtomicNum() > 1}
    if not complete or not heavy_atoms.issubset(used):
        return None

    kelvin = 122.5 + total
    return MeltingEstimate(kelvin=kelvin, celsius=kelvin - 273.15)


# --------------------------------------------------------------------------
# Tableau synthétique pour l'interface
# --------------------------------------------------------------------------


def build_property_table(mol: Chem.Mol) -> list[PropertyEntry]:
    """Construit la liste de propriétés affichées dans l'application."""
    entries: list[PropertyEntry] = []

    # --- Descripteurs exacts / fiables -----------------------------------
    entries.extend(
        [
            PropertyEntry(
                "Formule brute",
                rdMolDescriptors.CalcMolFormula(mol),
                "",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "Masse molaire", f"{Descriptors.MolWt(mol):.2f}", "g/mol", "exact", "RDKit"
            ),
            PropertyEntry(
                "Masse exacte",
                f"{Descriptors.ExactMolWt(mol):.4f}",
                "g/mol",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "logP (Crippen)",
                f"{Descriptors.MolLogP(mol):.2f}",
                "",
                "exact",
                "RDKit — modèle de Crippen",
            ),
            PropertyEntry(
                "TPSA", f"{Descriptors.TPSA(mol):.1f}", "Å²", "exact", "RDKit"
            ),
            PropertyEntry(
                "Donneurs / accepteurs H",
                f"{Descriptors.NumHDonors(mol)} / {Descriptors.NumHAcceptors(mol)}",
                "",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "Liaisons rotatives",
                str(Descriptors.NumRotatableBonds(mol)),
                "",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "Cycles",
                f"{rdMolDescriptors.CalcNumRings(mol)} "
                f"(dont {rdMolDescriptors.CalcNumAromaticRings(mol)} aromatiques)",
                "",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "Fraction Csp3",
                f"{Descriptors.FractionCSP3(mol):.2f}",
                "",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "Réfractivité molaire",
                f"{Descriptors.MolMR(mol):.2f}",
                "cm³/mol",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "Charge globale",
                f"{Chem.GetFormalCharge(mol):+d}",
                "",
                "exact",
                "RDKit",
            ),
            PropertyEntry(
                "Stéréocentres",
                str(len(Chem.FindMolChiralCenters(
                    mol, includeUnassigned=True, useLegacyImplementation=False
                ))),
                "",
                "exact",
                "RDKit",
            ),
        ]
    )

    # --- Identifiants dérivés de la structure ---------------------------
    try:
        canonical = Chem.MolToSmiles(mol)
    except Exception:  # noqa: BLE001
        canonical = ""
    entries.append(
        PropertyEntry(
            "SMILES canonique",
            canonical or "—",
            "",
            "exact" if canonical else "unavailable",
            "RDKit",
            note="Forme canonique RDKit ; peut différer du SMILES saisi.",
        )
    )

    try:
        inchikey = Chem.MolToInchiKey(mol)
    except Exception:  # noqa: BLE001
        inchikey = ""
    entries.append(
        PropertyEntry(
            "InChIKey",
            inchikey or "—",
            "",
            "exact" if inchikey else "unavailable",
            "InChI / RDKit",
            note="Identifiant international de 27 caractères, utile pour "
            "comparer deux structures.",
        )
    )

    # --- Solubilité (ESOL) ----------------------------------------------
    solubility = estimate_solubility(mol)
    entries.append(
        PropertyEntry(
            "Solubilité (log S)",
            f"{solubility.log_s:.2f}",
            "log mol/L",
            "estimate",
            "ESOL — Delaney (2004)",
            note="Modèle ESOL ; incertitude typique ±0,7 à 1 unité log.",
        )
    )
    entries.append(
        PropertyEntry(
            "Solubilité (masse)",
            f"{solubility.g_per_l:.2f}",
            "g/L",
            "estimate",
            "ESOL — Delaney (2004)",
            note="Converti depuis log S et la masse molaire.",
        )
    )

    # --- Masse volumique (Girolami) -------------------------------------
    density = estimate_density(mol)
    if density is None:
        entries.append(
            PropertyEntry(
                "Masse volumique",
                "—",
                "g/cm³",
                "unavailable",
                "Girolami (1994)",
                note="Un élément de la molécule sort du domaine de validité.",
            )
        )
    else:
        entries.append(
            PropertyEntry(
                "Masse volumique",
                f"{density:.3f}",
                "g/cm³",
                "estimate",
                "Girolami (1994)",
                note="Estimation pour un liquide à ~20 °C ; ne s'applique pas aux gaz "
                "ni aux solides cristallins.",
            )
        )

    # --- pKa -------------------------------------------------------------
    pka_sites = estimate_pka(mol)
    if pka_sites:
        for site in pka_sites:
            entries.append(
                PropertyEntry(
                    f"pKa — {site.label}",
                    f"{site.pka:.1f} ± {site.uncertainty:.1f}",
                    "",
                    "estimate",
                    "Règles empiriques (groupes fonctionnels)",
                    note="Estimation ±1–2 unités ; {0} (atome {1}).".format(
                        site.kind, site.atom_idx
                    ),
                )
            )
    else:
        entries.append(
            PropertyEntry(
                "pKa",
                "aucun site ionisable détecté",
                "",
                "unavailable",
                "Règles empiriques (groupes fonctionnels)",
                note="Aucun groupe acido-basique courant n'a été reconnu.",
            )
        )

    # --- Point de fusion (Joback) ---------------------------------------
    melting = estimate_melting_point(mol)
    if melting is None:
        entries.append(
            PropertyEntry(
                "Point de fusion",
                "—",
                "°C",
                "unavailable",
                "Joback & Reid (1987)",
                note="Fragmentation impossible (groupes non couverts par la méthode).",
            )
        )
    else:
        entries.append(
            PropertyEntry(
                "Point de fusion",
                f"{melting.celsius:.0f} ± 60",
                "°C",
                "estimate",
                "Joback & Reid (1987)",
                note="Fiabilité faible : erreur typique ±40–60 °C, parfois bien pire "
                "pour les cycles aromatiques. À utiliser uniquement comme ordre "
                "de grandeur.",
            )
        )

    return entries
