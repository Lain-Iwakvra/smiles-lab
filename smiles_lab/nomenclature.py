"""Nomenclature UICPA/IUPAC : nom → structure et structure → nom, hors-ligne.

Deux moteurs complémentaires sont utilisés :

* **OPSIN** (jar embarqué, licence MIT) pour convertir un nom en structure.
  Il nécessite Java 11 ou plus.
* **openclatura** (licence MIT, pur Python) pour générer un nom à partir
  d'une structure.

Le nom généré par openclatura n'est affiché que s'il est **vérifié** par un
aller-retour OPSIN (même InChIKey). Si la vérification échoue ou si OPSIN
n'est pas disponible, l'interface affiche « nom indisponible » plutôt qu'un
nom douteux.
"""

from __future__ import annotations

import os
import re
import shutil
import subprocess
import unicodedata
from dataclasses import dataclass
from functools import lru_cache
from pathlib import Path

from rdkit import Chem

from . import chemistry

_ASSETS_DIR = Path(__file__).resolve().parent / "assets"
_DEFAULT_OPSIN_JAR = _ASSETS_DIR / "opsin.jar"
_OPSIN_TIMEOUT_SECONDS = 15.0


class NomenclatureError(ValueError):
    """Nom impossible à interpréter ou moteur de nomenclature indisponible."""


@dataclass(frozen=True)
class ResolvedInput:
    """Résultat de la résolution d'une saisie (SMILES ou nom)."""

    mol: Chem.Mol
    kind: str  # "smiles" ou "iupac"
    text: str


@dataclass(frozen=True)
class IupacResult:
    """Nom UICPA généré et éventuellement traduit en français."""

    english: str
    french: str
    verified: bool
    method: str
    note: str = ""


# --------------------------------------------------------------------------
# Détection des moteurs
# --------------------------------------------------------------------------


def _java_executable() -> str | None:
    """Retourne le chemin de Java, ou ``None`` s'il est absent."""
    configured = os.environ.get("SMILES_LAB_JAVA")
    if configured:
        candidate = Path(configured).expanduser()
        if candidate.is_dir():
            candidate = candidate / "bin" / "java"
        if candidate.is_file():
            return str(candidate)

    java_home = os.environ.get("JAVA_HOME")
    if java_home:
        candidate = Path(java_home).expanduser() / "bin" / "java"
        if candidate.is_file():
            return str(candidate)

    return shutil.which("java")


def _opsin_jar_path() -> Path:
    configured = os.environ.get("SMILES_LAB_OPSIN_JAR")
    if configured:
        return Path(configured).expanduser()
    return _DEFAULT_OPSIN_JAR


def opsin_available() -> bool:
    """Indique si le jar OPSIN et Java sont présents."""
    return _opsin_jar_path().is_file() and _java_executable() is not None


def _opsin_unavailable_message() -> str:
    jar = _opsin_jar_path()
    if not jar.is_file():
        return (
            "Le moteur OPSIN est introuvable "
            f"({jar}). Réinstallez l'application ou utilisez un SMILES."
        )
    return (
        "La lecture des noms UICPA nécessite Java 11 ou plus. "
        "Installez Java, ou saisissez la molécule en SMILES."
    )


# --------------------------------------------------------------------------
# Normalisation des noms (français → orthographe OPSIN)
# --------------------------------------------------------------------------

_TRIVIAL_NAMES: dict[str, str] = {
    # Noms triviaux français et anglais dont OPSIN ne connaît pas la forme
    # française, ou qui sont ambigus.
    "aspirine": "acetylsalicylic acid",
    "aspirin": "acetylsalicylic acid",
    "cafeine": "caffeine",
    "caffeine": "caffeine",
    "ibuprofene": "ibuprofen",
    "ibuprofen": "ibuprofen",
    "acetaminophene": "paracetamol",
    "acetaminophen": "paracetamol",
    "paracetamol": "paracetamol",
    "uree": "urea",
    "urea": "urea",
    "naphtalene": "naphthalene",
    "naphthalene": "naphthalene",
    "saccharose": "sucrose",
    "sucrose": "sucrose",
    "chloroforme": "trichloromethane",
    "chloroform": "trichloromethane",
    "formol": "formaldehyde",
    "formaldehyde": "formaldehyde",
    "glycerine": "glycerol",
    "glycerol": "glycerol",
    "ethylene glycol": "ethane-1,2-diol",
    "propylene glycol": "propane-1,2-diol",
    "ether diethylique": "ethoxyethane",
    "ether ethylique": "ethoxyethane",
    "ether methylique": "methoxymethane",
    "eau": "water",
    "ammoniac": "ammonia",
    "ammonia": "ammonia",
    "peroxyde d'hydrogene": "hydrogen peroxide",
    "eau oxygenee": "hydrogen peroxide",
    "soude": "sodium hydroxide",
    "potasse": "potassium hydroxide",
    "sel de table": "sodium chloride",
    "sel marin": "sodium chloride",
    "vinaigre": "acetic acid",
    "alcool ethylique": "ethanol",
    "alcool methylique": "methanol",
    "esprit de bois": "methanol",
    "vitamine c": "ascorbic acid",
    "acide acetysalicylique": "acetylsalicylic acid",
    "acide acetylsalicylique": "acetylsalicylic acid",
    "acide chlorhydrique": "hydrochloric acid",
    "acide bromhydrique": "hydrobromic acid",
    "acide iodhydrique": "hydroiodic acid",
    "acide fluorhydrique": "hydrofluoric acid",
    "acide sulfhydrique": "hydrogen sulfide",
    "acide cyanhydrique": "hydrogen cyanide",
    "anhydride acetique": "acetic anhydride",
    "anhydride ethanoique": "acetic anhydride",
    "protoxyde d'azote": "nitrous oxide",
    "monoxyde de carbone": "carbon monoxide",
    "dioxyde de carbone": "carbon dioxide",
    "dioxyde de soufre": "sulfur dioxide",
    "trioxyde de soufre": "sulfur trioxide",
}

_SPECIAL_ACIDS: dict[str, str] = {
    "chlorhydrique": "hydrochloric acid",
    "bromhydrique": "hydrobromic acid",
    "iodhydrique": "hydroiodic acid",
    "fluorhydrique": "hydrofluoric acid",
    "sulfhydrique": "hydrogen sulfide",
    "cyanhydrique": "hydrogen cyanide",
}

_FRENCH_ESTER_ANIONS: dict[str, str] = {
    "formiate": "formate",
    "methanoate": "methanoate",
    "acetate": "acetate",
    "ethanoate": "ethanoate",
    "propanoate": "propanoate",
    "butanoate": "butanoate",
    "pentanoate": "pentanoate",
    "hexanoate": "hexanoate",
    "benzoate": "benzoate",
    "lactate": "lactate",
    "oxalate": "oxalate",
    "citrate": "citrate",
    "tartrate": "tartrate",
    "salicylate": "salicylate",
}

_FRENCH_ALKYLS: dict[str, str] = {
    "methyle": "methyl",
    "ethyle": "ethyl",
    "propyle": "propyl",
    "butyle": "butyl",
    "pentyle": "pentyl",
    "hexyle": "hexyl",
    "isopropyle": "isopropyl",
    "isobutyle": "isobutyl",
    "tert-butyle": "tert-butyl",
    "phenyle": "phenyl",
    "benzyle": "benzyl",
}

_FRENCH_SALT_ANIONS: dict[str, str] = {
    "fluorure": "fluoride",
    "chlorure": "chloride",
    "bromure": "bromide",
    "iodure": "iodide",
    "hydroxyde": "hydroxide",
    "oxyde": "oxide",
    "sulfure": "sulfide",
    "nitrate": "nitrate",
    "nitrite": "nitrite",
    "sulfate": "sulfate",
    "sulfite": "sulfite",
    "carbonate": "carbonate",
    "bicarbonate": "hydrogen carbonate",
    "hydrogenocarbonate": "hydrogen carbonate",
    "phosphate": "phosphate",
    "phosphite": "phosphite",
    "acetate": "acetate",
    "formiate": "formate",
    "oxalate": "oxalate",
    "citrate": "citrate",
    "lactate": "lactate",
    "tartrate": "tartrate",
    "benzoate": "benzoate",
    "cyanure": "cyanide",
    "permanganate": "permanganate",
    "dichromate": "dichromate",
    "chromate": "chromate",
    "perchlorate": "perchlorate",
    "chlorate": "chlorate",
    "thiosulfate": "thiosulfate",
}

_FRENCH_CATIONS: dict[str, str] = {
    "sodium": "sodium",
    "potassium": "potassium",
    "lithium": "lithium",
    "calcium": "calcium",
    "magnesium": "magnesium",
    "aluminium": "aluminium",
    "ammonium": "ammonium",
    "fer": "iron",
    "cuivre": "copper",
    "zinc": "zinc",
    "argent": "silver",
    "plomb": "lead",
    "etain": "tin",
    "mercure": "mercury",
    "nickel": "nickel",
    "cobalt": "cobalt",
    "manganese": "manganese",
    "chrome": "chromium",
    "baryum": "barium",
    "strontium": "strontium",
    "cesium": "cesium",
    "rubidium": "rubidium",
    "or": "gold",
}

# Remplacements de tokens anglais → français. L'ordre est important :
# les formes longues doivent précéder les formes courtes.
_EN_TO_FR_TOKENS: tuple[tuple[str, str], ...] = (
    ("acetylsalicylic", "acétylsalicylique"),
    ("acetylsalicyl", "acétylsalicyl"),
    ("tetramethyl", "tétraméthyl"),
    ("trimethyl", "triméthyl"),
    ("dimethyl", "diméthyl"),
    ("triethyl", "triéthyl"),
    ("diethyl", "diéthyl"),
    ("methylenedioxy", "méthylènedioxy"),
    ("methylene", "méthylène"),
    ("methyl", "méthyl"),
    ("ethyl", "éthyl"),
    ("methoxy", "méthoxy"),
    ("ethoxy", "éthoxy"),
    ("propoxy", "propoxy"),
    ("butoxy", "butoxy"),
    ("methanol", "méthanol"),
    ("ethanol", "éthanol"),
    ("methane", "méthane"),
    ("ethane", "éthane"),
    ("ethene", "éthène"),
    ("ethyne", "éthyne"),
    ("methan", "méthan"),
    ("ethan", "éthan"),
    ("benzene", "benzène"),
    ("toluene", "toluène"),
    ("phenol", "phénol"),
    ("phenyl", "phényl"),
    ("benzaldehyde", "benzaldéhyde"),
    ("benzamide", "benzamide"),
    ("benzonitrile", "benzonitrile"),
    ("naphthalene", "naphtalène"),
    ("anthracene", "anthracène"),
    ("phenanthrene", "phénanthrène"),
    ("quinoline", "quinoléine"),
    ("isoquinoline", "isoquinoléine"),
    ("thiophene", "thiophène"),
    ("furan", "furane"),
    ("pyrrole", "pyrrole"),
    ("pyridine", "pyridine"),
    ("pyrimidine", "pyrimidine"),
    ("purine", "purine"),
    ("indole", "indole"),
    ("imidazole", "imidazole"),
    ("acetamide", "acétamide"),
    ("acetate", "acétate"),
    ("acetic", "acétique"),
    ("acetone", "acétone"),
    ("acetonitrile", "acétonitrile"),
    ("acetyl", "acétyl"),
    ("caffeine", "caféine"),
    ("glycerol", "glycérol"),
    ("cholesterol", "cholestérol"),
    ("sulfonic", "sulfonique"),
    ("sulfoxide", "sulfoxyde"),
    ("sulfone", "sulfone"),
    ("carboxylic", "carboxylique"),
    ("carboxamide", "carboxamide"),
    ("carbonitrile", "carbonitrile"),
    ("nitrile", "nitrile"),
    ("nitro", "nitro"),
    ("amino", "amino"),
    ("hydroxy", "hydroxy"),
    ("oxo", "oxo"),
    ("chloro", "chloro"),
    ("bromo", "bromo"),
    ("iodo", "iodo"),
    ("fluoro", "fluoro"),
    ("dihydro", "dihydro"),
    ("trihydro", "trihydro"),
    ("tetrahydro", "tétrahydro"),
)

_EN_TO_FR_FULL: dict[str, str] = {
    # Acides courants (les formes irrégulières ne se déduisent pas).
    "acetic acid": "acide acétique",
    "acetylsalicylic acid": "acide acétylsalicylique",
    "ascorbic acid": "acide ascorbique",
    "benzoic acid": "acide benzoïque",
    "butanoic acid": "acide butanoïque",
    "carbonic acid": "acide carbonique",
    "citric acid": "acide citrique",
    "ethanoic acid": "acide éthanoïque",
    "formic acid": "acide formique",
    "fumaric acid": "acide fumarique",
    "glutamic acid": "acide glutamique",
    "aspartic acid": "acide aspartique",
    "hydrobromic acid": "acide bromhydrique",
    "hydrochloric acid": "acide chlorhydrique",
    "hydrofluoric acid": "acide fluorhydrique",
    "hydroiodic acid": "acide iodhydrique",
    "lactic acid": "acide lactique",
    "maleic acid": "acide maléique",
    "malic acid": "acide malique",
    "methanoic acid": "acide méthanoïque",
    "nitric acid": "acide nitrique",
    "nitrous acid": "acide nitreux",
    "oxalic acid": "acide oxalique",
    "phosphoric acid": "acide phosphorique",
    "propanoic acid": "acide propanoïque",
    "pyruvic acid": "acide pyruvique",
    "salicylic acid": "acide salicylique",
    "sulfuric acid": "acide sulfurique",
    "sulfurous acid": "acide sulfureux",
    "tartaric acid": "acide tartarique",
    "uric acid": "acide urique",
    # Espèces simples.
    "water": "eau",
    "ammonia": "ammoniac",
    "hydrogen peroxide": "peroxyde d'hydrogène",
    "hydrogen sulfide": "sulfure d'hydrogène",
    "hydrogen cyanide": "cyanure d'hydrogène",
    "carbon dioxide": "dioxyde de carbone",
    "carbon monoxide": "monoxyde de carbone",
    "nitrogen dioxide": "dioxyde d'azote",
    "nitrous oxide": "protoxyde d'azote",
    "sulfur dioxide": "dioxyde de soufre",
    "sulfur trioxide": "trioxyde de soufre",
    "ethanol": "éthanol",
    "methanol": "méthanol",
    "propan-2-ol": "propan-2-ol",
    "propan-1-ol": "propan-1-ol",
    "benzene": "benzène",
    "toluene": "toluène",
    "phenol": "phénol",
    "aniline": "aniline",
    "pyridine": "pyridine",
    "pyrrole": "pyrrole",
    "furan": "furane",
    "thiophene": "thiophène",
    "naphthalene": "naphtalène",
    "anthracene": "anthracène",
    "phenanthrene": "phénanthrène",
    "quinoline": "quinoléine",
    "isoquinoline": "isoquinoléine",
    "imidazole": "imidazole",
    "indole": "indole",
    "purine": "purine",
    "caffeine": "caféine",
    "glycerol": "glycérol",
    "cholesterol": "cholestérol",
    "glucose": "glucose",
    "sucrose": "saccharose",
    "acetone": "acétone",
    "acetamide": "acétamide",
    "acetonitrile": "acétonitrile",
    "trichloromethane": "trichlorométhane",
    "dichloromethane": "dichlorométhane",
    "tetrachloromethane": "tétrachlorométhane",
    "chloroform": "chloroforme",
    "formaldehyde": "formaldéhyde",
    "acetaldehyde": "acétaldéhyde",
    "benzaldehyde": "benzaldéhyde",
    "acetic anhydride": "anhydride acétique",
    "ethane-1,2-diol": "éthane-1,2-diol",
    "propane-1,2-diol": "propane-1,2-diol",
    "ethoxyethane": "éthoxyéthane",
    "methoxymethane": "méthoxyméthane",
}

_EN_ESTER_ANIONS: dict[str, str] = {
    "formate": "formiate",
    "methanoate": "méthanoate",
    "acetate": "acétate",
    "ethanoate": "éthanoate",
    "propanoate": "propanoate",
    "butanoate": "butanoate",
    "pentanoate": "pentanoate",
    "hexanoate": "hexanoate",
    "benzoate": "benzoate",
    "lactate": "lactate",
    "salicylate": "salicylate",
}

_EN_ALKYLS: dict[str, str] = {
    "methyl": "méthyle",
    "ethyl": "éthyle",
    "propyl": "propyle",
    "butyl": "butyle",
    "pentyl": "pentyle",
    "hexyl": "hexyle",
    "isopropyl": "isopropyle",
    "isobutyl": "isobutyle",
    "tert-butyl": "tert-butyle",
    "phenyl": "phényle",
    "benzyl": "benzyle",
}

_EN_SALT_ANIONS: dict[str, str] = {
    "fluoride": "fluorure",
    "chloride": "chlorure",
    "bromide": "bromure",
    "iodide": "iodure",
    "hydroxide": "hydroxyde",
    "oxide": "oxyde",
    "sulfide": "sulfure",
    "nitrate": "nitrate",
    "nitrite": "nitrite",
    "sulfate": "sulfate",
    "sulfite": "sulfite",
    "carbonate": "carbonate",
    "bicarbonate": "hydrogénocarbonate",
    "hydrogen carbonate": "hydrogénocarbonate",
    "hydrogencarbonate": "hydrogénocarbonate",
    "phosphate": "phosphate",
    "phosphite": "phosphite",
    "acetate": "acétate",
    "formate": "formiate",
    "oxalate": "oxalate",
    "citrate": "citrate",
    "lactate": "lactate",
    "tartrate": "tartrate",
    "benzoate": "benzoate",
    "cyanide": "cyanure",
    "permanganate": "permanganate",
    "dichromate": "dichromate",
    "chromate": "chromate",
    "perchlorate": "perchlorate",
    "chlorate": "chlorate",
    "thiosulfate": "thiosulfate",
}

_EN_CATIONS: dict[str, str] = {
    "sodium": "sodium",
    "potassium": "potassium",
    "lithium": "lithium",
    "calcium": "calcium",
    "magnesium": "magnésium",
    "aluminium": "aluminium",
    "aluminum": "aluminium",
    "ammonium": "ammonium",
    "iron": "fer",
    "copper": "cuivre",
    "zinc": "zinc",
    "silver": "argent",
    "lead": "plomb",
    "tin": "étain",
    "mercury": "mercure",
    "nickel": "nickel",
    "cobalt": "cobalt",
    "manganese": "manganèse",
    "chromium": "chrome",
    "barium": "baryum",
    "strontium": "strontium",
    "cesium": "césium",
    "caesium": "césium",
    "rubidium": "rubidium",
    "gold": "or",
}


def normalize_name(name: str) -> str:
    """Nettoie un nom saisi : espaces, accents, apostrophes et tirets."""
    text = (name or "").strip()
    text = (
        text.replace("’", "'")
        .replace("‘", "'")
        .replace("–", "-")
        .replace("—", "-")
        .replace("œ", "oe")
        .replace("Œ", "OE")
        .replace("æ", "ae")
        .replace("Æ", "AE")
    )
    text = unicodedata.normalize("NFKD", text)
    text = "".join(char for char in text if not unicodedata.combining(char))
    text = re.sub(r"\s+", " ", text).strip()
    text = text.rstrip(".")

    # Les descripteurs stéréochimiques sont traditionnellement en majuscules.
    text = re.sub(r"(?<=\d)([rs])(?=[),])", lambda m: m.group(1).upper(), text)
    text = re.sub(r"\(([rs])(?=[),])", lambda m: "(" + m.group(1).upper(), text)
    return text


def _french_acid(name: str) -> str | None:
    if not name.casefold().startswith("acide "):
        return None

    rest = name[6:].strip()
    rest_key = rest.casefold()
    for suffix in (" glacial", " concentre", " pur"):
        if rest_key.endswith(suffix):
            rest = rest[: -len(suffix)].rstrip()
            rest_key = rest.casefold()

    if rest_key in _SPECIAL_ACIDS:
        return _SPECIAL_ACIDS[rest_key]
    if rest_key.endswith("ique"):
        return f"{rest[:-4]}ic acid"
    if rest_key.endswith("eux"):
        return f"{rest[:-3]}ous acid"
    return f"{rest} acid"


def _translate_french_cation(cation: str) -> str | None:
    match = re.fullmatch(r"([A-Za-z]+)(\([ivx]+\))?", cation)
    if not match:
        return None
    base = match.group(1).casefold()
    oxidation = match.group(2)
    english = _FRENCH_CATIONS.get(base)
    if english is None:
        return None
    return english + (oxidation.upper() if oxidation else "")


def _french_salt_or_ester(name: str) -> str | None:
    match = re.match(
        r"^(?P<anion>.+?)\s+(?:de\s+|d['’]\s*)(?P<cation>.+)$",
        name,
        flags=re.IGNORECASE,
    )
    if not match:
        return None

    anion_key = match.group("anion").strip().casefold()
    cation_key = match.group("cation").strip().casefold()

    # Esters : « éthanoate d'éthyle » → « ethyl ethanoate ».
    anion_ester = _FRENCH_ESTER_ANIONS.get(anion_key)
    alkyl = _FRENCH_ALKYLS.get(cation_key)
    if anion_ester and alkyl:
        return f"{alkyl} {anion_ester}"

    # Sels : « chlorure de sodium » → « sodium chloride ».
    anion_salt = _FRENCH_SALT_ANIONS.get(anion_key)
    cation = _translate_french_cation(cation_key)
    if anion_salt and cation:
        return f"{cation} {anion_salt}"
    return None


def _french_other(name: str) -> str | None:
    key = name.casefold()
    if key in _TRIVIAL_NAMES:
        return _TRIVIAL_NAMES[key]

    match = re.fullmatch(r"alcool\s+(.+?)ique", key)
    if match:
        alkyl = match.group(1)
        mapping = {
            "methyl": "methanol",
            "ethyl": "ethanol",
            "propyl": "propan-1-ol",
            "isopropyl": "propan-2-ol",
            "butyl": "butan-1-ol",
            "benzyl": "benzyl alcohol",
        }
        return mapping.get(alkyl)

    match = re.fullmatch(r"ether\s+di([a-z]+)ique", key)
    if match:
        mapping = {
            "methyl": "methoxymethane",
            "ethyl": "ethoxyethane",
            "propyl": "propoxypropane",
            "butyl": "butoxybutane",
        }
        return mapping.get(match.group(1))
    return None


def _candidate_names(name: str) -> list[str]:
    """Construit les orthographes à essayer dans OPSIN, sans doublon."""
    candidates: list[str] = []
    seen: set[str] = set()

    def add(value: str | None) -> None:
        if not value:
            return
        key = value.casefold()
        if key not in seen:
            seen.add(key)
            candidates.append(value)

    add(_TRIVIAL_NAMES.get(name.casefold()))
    add(_french_acid(name))
    add(_french_salt_or_ester(name))
    add(_french_other(name))
    add(name)
    return candidates


# --------------------------------------------------------------------------
# OPSIN : nom → structure
# --------------------------------------------------------------------------


@lru_cache(maxsize=256)
def _opsin_canonical_smiles(name: str) -> str | None:
    """Interroge OPSIN et retourne un SMILES canonique, ou ``None``."""
    java = _java_executable()
    jar = _opsin_jar_path()
    if java is None or not jar.is_file():
        raise NomenclatureError(_opsin_unavailable_message())

    try:
        completed = subprocess.run(
            [java, "-jar", str(jar), "-osmi"],
            input=name + "\n",
            text=True,
            capture_output=True,
            timeout=_OPSIN_TIMEOUT_SECONDS,
            check=False,
        )
    except subprocess.TimeoutExpired as exc:
        raise NomenclatureError(
            "La résolution du nom a dépassé le délai imparti. "
            "Vérifiez le nom ou utilisez un SMILES."
        ) from exc
    except OSError as exc:
        raise NomenclatureError(
            f"Impossible de lancer Java pour OPSIN : {exc}"
        ) from exc

    # OPSIN affiche un bandeau sur stdout, puis le SMILES. En cas d'échec,
    # il peut écrire un message explicatif tout en retournant le code 0.
    for line in reversed(completed.stdout.splitlines()):
        candidate = line.strip()
        if not candidate:
            continue
        if candidate.startswith("Run the jar") or candidate.startswith(
            "Enter a chemical name"
        ):
            continue
        if "unparsable" in candidate.casefold() or "not parseable" in candidate.casefold():
            continue
        if candidate.casefold().startswith("smiles:"):
            candidate = candidate.split(":", 1)[1].strip()
        mol = Chem.MolFromSmiles(candidate)
        if mol is not None:
            return Chem.MolToSmiles(mol)
    return None


def name_to_mol(name: str) -> Chem.Mol:
    """Convertit un nom UICPA (français ou anglais) en molécule RDKit.

    Lève :class:`NomenclatureError` si le nom n'est pas reconnu, si OPSIN
    est absent ou si Java n'est pas disponible.
    """
    cleaned = normalize_name(name)
    if not cleaned:
        raise NomenclatureError("Veuillez saisir un nom UICPA.")

    for candidate in _candidate_names(cleaned):
        smiles = _opsin_canonical_smiles(candidate)
        if smiles:
            mol = Chem.MolFromSmiles(smiles)
            if mol is not None:
                return mol

    raise NomenclatureError(
        f"Nom UICPA non reconnu : « {name.strip()} ». "
        "Vérifiez l'orthographe, essayez le nom anglais, ou utilisez un SMILES."
    )


# --------------------------------------------------------------------------
# Structure → nom
# --------------------------------------------------------------------------


def _same_molecule(first: Chem.Mol, second: Chem.Mol) -> bool:
    try:
        first_key = Chem.MolToInchiKey(first)
        second_key = Chem.MolToInchiKey(second)
        if first_key and second_key:
            return first_key == second_key
    except Exception:  # noqa: BLE001 - repli sur les SMILES canoniques
        pass
    try:
        return Chem.MolToSmiles(first) == Chem.MolToSmiles(second)
    except Exception:  # noqa: BLE001
        return False


def verify_name(name: str, mol: Chem.Mol) -> bool:
    """Vérifie qu'un nom redonne bien la même molécule via OPSIN."""
    try:
        roundtrip = name_to_mol(name)
    except NomenclatureError:
        return False
    return _same_molecule(mol, roundtrip)


def _de_elision(word: str) -> str:
    return "d'" if word[:1].casefold() in "aeiouéèêàâîïôûüh" else "de "


def _translate_tokens(text: str) -> str:
    result = text
    for english, french in _EN_TO_FR_TOKENS:
        result = result.replace(english, french)
    return result


def _translate_acid(name: str) -> str | None:
    key = name.casefold()
    if key in _EN_TO_FR_FULL:
        return _EN_TO_FR_FULL[key]

    special = (
        ("carboxylic acid", "carboxylique"),
        ("sulfonic acid", "sulfonique"),
        ("phosphonic acid", "phosphonique"),
        ("boronic acid", "boronique"),
    )
    for suffix, french_suffix in special:
        if key.endswith(suffix):
            stem = name[: -len(suffix)].rstrip("- ")
            return _translate_tokens(f"acide {stem}{french_suffix}")

    if key.endswith("oic acid"):
        stem = name[: -len("oic acid")].rstrip("- ")
        return _translate_tokens(f"acide {stem}oïque")
    if key.endswith("ic acid"):
        stem = name[: -len("ic acid")].rstrip("- ")
        return _translate_tokens(f"acide {stem}ique")
    if key.endswith("ous acid"):
        stem = name[: -len("ous acid")].rstrip("- ")
        return _translate_tokens(f"acide {stem}eux")
    return None


def _translate_ester(name: str) -> str | None:
    match = re.fullmatch(r"([A-Za-z-]+)\s+([A-Za-z]+oate|[A-Za-z]+ate)", name)
    if not match:
        return None
    alkyl_en, anion_en = match.group(1), match.group(2)
    alkyl_fr = _EN_ALKYLS.get(alkyl_en.casefold())
    anion_fr = _EN_ESTER_ANIONS.get(anion_en.casefold())
    if not alkyl_fr or not anion_fr:
        return None
    return f"{anion_fr} {_de_elision(alkyl_fr)}{alkyl_fr}"


def _translate_salt(name: str) -> str | None:
    match = re.fullmatch(
        r"([A-Za-z]+(?:\([IVX]+\))?)\s+(.+)",
        name,
    )
    if not match:
        return None
    cation_en, anion_en = match.group(1), match.group(2)
    cation_key = cation_en.casefold()
    cation_base = re.sub(r"\([ivx]+\)$", "", cation_key)
    oxidation = cation_en[len(cation_base) :]
    cation_fr = _EN_CATIONS.get(cation_base)
    anion_fr = _EN_SALT_ANIONS.get(anion_en.casefold())
    if not cation_fr or not anion_fr:
        return None
    cation_fr += oxidation.upper()
    return f"{anion_fr} {_de_elision(cation_fr)}{cation_fr}"


def iupac_to_french(name: str) -> str:
    """Traduit automatiquement un nom UICPA anglais vers le français.

    La traduction est volontairement partielle : elle couvre les acides, sels,
    esters, alcools et groupes fonctionnels courants. Le nom anglais reste la
    référence.
    """
    cleaned = (name or "").strip()
    if not cleaned:
        return ""

    key = cleaned.casefold()
    if key in _EN_TO_FR_FULL:
        return _EN_TO_FR_FULL[key]

    for translator in (_translate_ester, _translate_salt, _translate_acid):
        translated = translator(cleaned)
        if translated:
            return translated

    # Traduction générique des tokens (méthyl, éthyl, benzène…).
    return _translate_tokens(cleaned)


@lru_cache(maxsize=256)
def _iupac_from_smiles(canonical: str, require_verified: bool) -> IupacResult | None:
    mol = Chem.MolFromSmiles(canonical)
    if mol is None:
        return None

    try:
        import openclatura

        english = openclatura.name_rdkit_mol(mol).strip()
    except Exception:  # noqa: BLE001 - molécule non couverte par openclatura
        return None
    if not english:
        return None

    available = opsin_available()
    verified = verify_name(english, mol) if available else False
    if require_verified and not verified:
        return None

    french = iupac_to_french(english)
    if verified:
        note = (
            "Nom généré par openclatura, puis vérifié par OPSIN : "
            "le nom redonne la même structure (même InChIKey)."
        )
    elif not available:
        note = (
            "Nom généré par openclatura, mais non vérifié : "
            "OPSIN / Java 11+ n'est pas disponible."
        )
    else:
        note = (
            "Nom généré par openclatura, mais la vérification OPSIN "
            "n'a pas confirmé la structure."
        )
    return IupacResult(
        english=english,
        french=french,
        verified=verified,
        method="openclatura + vérification OPSIN",
        note=note,
    )


def mol_to_iupac(mol: Chem.Mol, *, require_verified: bool = True) -> IupacResult | None:
    """Génère un nom UICPA pour une molécule.

    Par défaut, retourne ``None`` si le nom ne peut pas être vérifié par OPSIN.
    C'est le comportement attendu par l'interface, qui n'affiche jamais un nom
    douteux.
    """
    try:
        canonical = Chem.MolToSmiles(mol)
    except Exception:  # noqa: BLE001
        return None
    return _iupac_from_smiles(canonical, require_verified)


# --------------------------------------------------------------------------
# Résolution d'une saisie
# --------------------------------------------------------------------------


def resolve_input(text: str, mode: str = "auto") -> ResolvedInput:
    """Résout une saisie en molécule selon le mode demandé.

    ``mode`` vaut ``"auto"``, ``"smiles"`` ou ``"iupac"``. En mode auto, on
    essaie d'abord SMILES (rapide et non ambigu), puis le nom UICPA.
    """
    mode = (mode or "auto").casefold()
    if mode not in {"auto", "smiles", "iupac"}:
        raise ValueError(f"Mode de saisie inconnu : {mode}")

    if mode in {"auto", "smiles"}:
        try:
            mol = chemistry.parse_smiles(text)
        except chemistry.SmilesError:
            if mode == "smiles":
                raise
        else:
            return ResolvedInput(mol=mol, kind="smiles", text=text)

    mol = name_to_mol(text)
    return ResolvedInput(mol=mol, kind="iupac", text=text)


def clear_caches() -> None:
    """Vide les caches (utile pour les tests ou après un changement d'environnement)."""
    _opsin_canonical_smiles.cache_clear()
    _iupac_from_smiles.cache_clear()
