# SMILES Lab

Application desktop (PyQt6) qui génère la **représentation 2D** et la **structure 3D interactive** d'une molécule à partir d'un **SMILES** ou d'un **nom UICPA/IUPAC**, et affiche le nom UICPA de la structure.

- **2D** : schéma de la molécule rendu par RDKit (CoordGen), export **PNG** ou **SVG**.
- **3D** : conformère généré par ETKDGv3 puis optimisé MMFF94, affiché dans un viewer **3Dmol.js** manipulable (rotation, zoom, styles), export **SDF / PDB / XYZ**.
- **Propriétés** : descripteurs fiables (masse, formule, logP, TPSA…) et **estimations hors-ligne** (solubilité, masse volumique, pKa, point de fusion), avec code couleur et export **CSV**.
- **Nomenclature** : saisie par nom français ou anglais, et nom UICPA généré puis **vérifié par OPSIN**, avec traduction française automatique.
- Fonctionne **hors-ligne** : 3Dmol.js et OPSIN sont embarqués, et aucun calcul de propriété n'appelle de service distant.

## Prérequis

- Python **3.12** (RDKit ne fournit pas encore de wheels pour 3.14)
- [`uv`](https://docs.astral.sh/uv/)
- **Java 11 ou plus** pour OPSIN (lecture des noms UICPA et vérification des noms générés).
  Sans Java, la saisie par nom et l'affichage du nom vérifié sont désactivés ; le reste de l'application continue de fonctionner.
- Sous Linux, QtWebEngine a besoin des bibliothèques système suivantes (déjà présentes sur la plupart des distributions) :
  `libnss3`, `libnspr4`, `libXcomposite`, `libXdamage`, `libasound2`, `libxkbcommon`.

## Installation

```bash
uv sync
```

## Lancement

```bash
uv run smiles-lab
# ou
uv run python -m smiles_lab
```

Choisis le mode **Détection auto**, **SMILES** ou **Nom UICPA**, saisis la molécule (ou choisis un exemple dans la liste déroulante), puis clique sur **Générer**.

## Exemples de SMILES

| Molécule | SMILES |
|---|---|
| Éthanol | `CCO` |
| Aspirine | `CC(=O)Oc1ccccc1C(=O)O` |
| Caféine | `Cn1cnc2c1c(=O)n(C)c(=O)n2C` |
| Paracétamol | `CC(=O)Nc1ccc(O)cc1` |
| Benzène | `c1ccccc1` |

## Nomenclature UICPA

Deux sens sont pris en charge, **hors-ligne** :

- **Nom → structure** : saisissez un nom français ou anglais (ex. `acide acétique`, `benzene`). Après normalisation des accents et des formes françaises (`acide …ique`, `chlorure de sodium`, esters), OPSIN interprète le nom.
- **Structure → nom** : le nom anglais est généré par **openclatura**, puis **vérifié par OPSIN** (aller-retour : le nom doit redonner la même structure, même InChIKey). La traduction française est automatique.

Le nom anglais vérifié est affiché avec le badge **✅ vérifié OPSIN** ; le nom français est précédé de `FR —` et signalé comme traduction automatique. Si le nom ne peut pas être vérifié, l'application affiche **« Nom UICPA indisponible »** plutôt qu'un nom douteux.

| Nom saisi (français) | Nom UICPA anglais généré |
|---|---|
| acide acétique | `acetic acid` |
| benzène | `benzene` |
| aspirine | `2-(acetyloxy)benzoic acid` |
| caféine | `1,3,7-trimethyl-3,7-dihydro-1H-purine-2,6-dione` |
| paracétamol | `N-(4-hydroxyphenyl)acetamide` |
| chlorure de sodium | `sodium chloride` |
| acétate d'éthyle | `ethyl acetate` |
| acide 2-acétyloxybenzoïque | `2-(acetyloxy)benzoic acid` |

### Limites de la nomenclature

- **openclatura** est encore en beta : la couverture est bonne mais pas totale.
- OPSIN ne reconnaît pas certains noms triviaux ; un petit dictionnaire interne complète (`aspirine`, `caféine`, `ibuprofène`, `paracétamol`…).
- La **traduction française est automatique et partielle** ; le nom anglais vérifié reste la référence.
- La saisie par nom et la vérification nécessitent **Java 11+**. Le premier appel OPSIN prend ~0,5–1 s, puis les résultats sont mis en cache.
- En cas de nom inconnu, essayez le nom anglais ou un SMILES.

## Propriétés estimées

Le panneau inférieur présente deux catégories clairement distinguées par la couleur
(et par la colonne **Type**) :

- **Vert — exacte / fiable** : calcul direct par RDKit (formule, masses, logP de
  Crippen, TPSA, donneurs/accepteurs H, cycles, stéréocentres, charge…).
- **Orange — estimée** : modèle empirique, avec une incertitude réelle.
- **Gris — indisponible** : la méthode ne s'applique pas à cette molécule.

| Propriété | Méthode | Précision typique |
|---|---|---|
| Solubilité aqueuse (log S, g/L) | **ESOL** — Delaney (2004) | ± 0,7 à 1 unité log (facteur 5–10) |
| Masse volumique (g/cm³) | **Girolami** (1994) + corrections de groupes | ± 0,05–0,15 g/cm³ |
| pKa des sites ionisables | **Règles empiriques** par groupes fonctionnels | ± 1 à 2 unités |
| Point de fusion (°C) | **Joback & Reid** (1987) | ± 40 à 60 °C, parfois bien pire |

> ⚠️ Ces quatre propriétés sont des **estimations**, pas des mesures. La masse
> volumique suppose un **liquide neutre vers 20 °C** (elle ne s'applique ni aux gaz,
> ni aux solides cristallins, ni aux sels). Le point de fusion est particulièrement
> peu fiable pour les cycles aromatiques ; il est affiché comme ordre de grandeur.
> Le pKa est adapté à la **comparaison de molécules d'une même famille chimique**.

Le bouton **Exporter CSV…** enregistre l'ensemble du tableau (avec la note
méthodologique de chaque ligne), par exemple pour un traitement dans un tableur.

## Tests

```bash
uv run pytest
```

Les tests couvrent la lecture des SMILES, le rendu 2D, la génération 3D, les
estimations de propriétés (ESOL, Girolami, pKa, Joback) et la nomenclature
(OPSIN, openclatura, vérification aller-retour, traduction française), sans
ouvrir de fenêtre. Les tests OPSIN sont ignorés automatiquement si Java est absent.

## Dépannage

- **Fenêtre 3D vide / erreur Chromium au lancement** : certains environnements (conteneurs, connexion SSH) n'autorisent pas le bac à sable Chromium. Lance alors :
  ```bash
  SMILES_LAB_NO_SANDBOX=1 uv run smiles-lab
  ```
- **Écran absent (serveur headless)** : l'application a besoin d'un serveur graphique. En SSH, utilise le transfert X11 (`ssh -X`) ou un serveur virtuel (`xvfb-run uv run smiles-lab`).
- **SMILES invalide** : un message d'erreur s'affiche sous la structure, sans effacer le résultat précédent ni le tableau de propriétés.
- **Nom UICPA non reconnu** : OPSIN ne couvre pas tous les noms triviaux ni toutes les formes françaises. Essayez le nom anglais ou un SMILES.
- **« Nom UICPA indisponible »** : le nom généré n'a pas pu être vérifié par OPSIN (ou Java est absent). L'application préfère ne rien afficher plutôt qu'un nom douteux ; la structure et les propriétés restent disponibles.
- **Java introuvable** : installez Java 11+ (`java -version`), ou utilisez un SMILES. Vous pouvez aussi pointer vers une installation particulière avec `SMILES_LAB_JAVA=/chemin/vers/java`, et vers un autre jar avec `SMILES_LAB_OPSIN_JAR=/chemin/vers/opsin.jar`.
- **Une propriété affiche « — »** : la molécule sort du domaine de validité de la méthode (ex. sel ou ion pour la masse volumique, groupes non couverts pour le point de fusion). C'est volontaire : aucune valeur inventée n'est affichée.

## Structure du projet

```
smiles_lab/
├── pyproject.toml
├── smiles_lab/
│   ├── chemistry.py     # SMILES → molécule, rendu 2D, génération 3D, exports
│   ├── properties.py    # ESOL, Girolami, règles pKa, Joback, tableau
│   ├── nomenclature.py  # OPSIN, openclatura, normalisation FR, traduction
│   ├── viewer3d.py      # intégration QtWebEngine + 3Dmol.js
│   ├── main_window.py   # fenêtre, disposition, signaux, exports
│   ├── __main__.py      # point d'entrée
│   └── assets/
│       ├── viewer.html  # scène 3Dmol
│       ├── 3Dmol-min.js # bibliothèque 3D embarquée (hors-ligne)
│       └── opsin.jar    # moteur OPSIN embarqué (MIT, Java 11+)
└── tests/
    ├── test_chemistry.py
    ├── test_properties.py
    └── test_nomenclature.py
```
