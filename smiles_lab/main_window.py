"""Fenêtre principale de SMILES Lab."""

from __future__ import annotations

import csv
from pathlib import Path

from PyQt6.QtCore import Qt, QThread, pyqtSignal
from PyQt6.QtGui import QColor, QGuiApplication, QPixmap
from PyQt6.QtWidgets import (
    QAbstractItemView,
    QComboBox,
    QFileDialog,
    QGroupBox,
    QHBoxLayout,
    QHeaderView,
    QLabel,
    QLineEdit,
    QMainWindow,
    QMessageBox,
    QPushButton,
    QSizePolicy,
    QSplitter,
    QTableWidget,
    QTableWidgetItem,
    QVBoxLayout,
    QWidget,
)

from rdkit import Chem

from . import chemistry, nomenclature, properties
from .viewer3d import Viewer3D

# (nom affiché, SMILES)
EXAMPLES: list[tuple[str, str]] = [
    ("Aspirine", "CC(=O)Oc1ccccc1C(=O)O"),
    ("Caféine", "Cn1cnc2c1c(=O)n(C)c(=O)n2C"),
    ("Éthanol", "CCO"),
    ("Ibuprofène", "CC(C)Cc1ccc(cc1)C(C)C(=O)O"),
    ("Benzène", "c1ccccc1"),
    ("Glucose (ouvert)", "OCC(O)C(O)C(O)C(O)C=O"),
    ("Paracétamol", "CC(=O)Nc1ccc(O)cc1"),
    ("Cholestérol", "CC(C)CCCC(C)C1CCC2C1(CCC3C2CC=C4C3(CCC(C4)O)C)C"),
]

# (nom affiché, nom UICPA saisi) — français accepté.
NAME_EXAMPLES: list[tuple[str, str]] = [
    ("Acide acétique", "acide acétique"),
    ("Benzène", "benzène"),
    ("Aspirine", "aspirine"),
    ("Caféine", "caféine"),
    ("Paracétamol", "paracétamol"),
    ("Ibuprofène", "ibuprofène"),
    ("Chlorure de sodium", "chlorure de sodium"),
    ("Acétate d'éthyle", "acétate d'éthyle"),
    ("Acide 2-acétyloxybenzoïque", "acide 2-acétyloxybenzoïque"),
    ("Acide (2R)-2-hydroxypropanoïque", "acide (2R)-2-hydroxypropanoïque"),
]

_BG_PANEL = "#1b1f2a"
_BG_LABEL = "#12151d"

# Couleurs de la colonne « Type ».
_KIND_COLORS = {
    "exact": "#7fd18b",
    "estimate": "#f0b45a",
    "unavailable": "#8a92a5",
}
_KIND_LABELS = {
    "exact": "Exacte",
    "estimate": "Estimée",
    "unavailable": "Indisponible",
}


class Embed3DWorker(QThread):
    """Calcule la géométrie 3D en arrière-plan pour ne pas figer l'UI."""

    success = pyqtSignal(int, str)
    failure = pyqtSignal(int, str)

    def __init__(self, request_id: int, smiles: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._request_id = request_id
        self._smiles = smiles

    def run(self) -> None:  # noqa: D401 - méthode Qt
        try:
            mol = chemistry.parse_smiles(self._smiles)
            molblock = chemistry.compute_3d(mol)
            self.success.emit(self._request_id, molblock)
        except Exception as exc:  # noqa: BLE001 - on remonte le message à l'UI
            self.failure.emit(self._request_id, str(exc))


class NameResolveWorker(QThread):
    """Résout un nom UICPA en molécule (OPSIN peut démarrer une JVM)."""

    success = pyqtSignal(int, str)
    failure = pyqtSignal(int, str)

    def __init__(self, request_id: int, name: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._request_id = request_id
        self._name = name

    def run(self) -> None:  # noqa: D401 - méthode Qt
        try:
            mol = nomenclature.name_to_mol(self._name)
            self.success.emit(self._request_id, Chem.MolToSmiles(mol))
        except Exception as exc:  # noqa: BLE001 - message affiché tel quel
            self.failure.emit(self._request_id, str(exc))


class IupacNameWorker(QThread):
    """Génère et vérifie le nom UICPA sans figer l'interface."""

    result = pyqtSignal(int, object)  # nomenclature.IupacResult | None
    failure = pyqtSignal(int, str)

    def __init__(self, request_id: int, smiles: str, parent: QWidget | None = None) -> None:
        super().__init__(parent)
        self._request_id = request_id
        self._smiles = smiles

    def run(self) -> None:  # noqa: D401 - méthode Qt
        try:
            mol = Chem.MolFromSmiles(self._smiles)
            if mol is None:
                raise ValueError("Structure invalide pour la nomenclature.")
            self.result.emit(self._request_id, nomenclature.mol_to_iupac(mol))
        except Exception as exc:  # noqa: BLE001
            self.failure.emit(self._request_id, str(exc))


class MainWindow(QMainWindow):
    def __init__(self) -> None:
        super().__init__()
        self.setWindowTitle("SMILES Lab — Structures moléculaires 2D / 3D")
        self.resize(1240, 780)
        self.setMinimumSize(900, 600)

        self._request_id = 0
        self._workers: set[QThread] = set()

        self._png_bytes: bytes | None = None
        self._svg_text: str | None = None
        self._molblock: str | None = None
        self._pixmap_original: QPixmap | None = None
        self._property_entries: list[properties.PropertyEntry] = []
        self._iupac_english = ""

        self._build_ui()
        self._apply_theme()
        self.statusBar().showMessage("Prêt.")

    # ------------------------------------------------------------------ UI
    def _build_ui(self) -> None:
        central = QWidget(self)
        root = QVBoxLayout(central)
        root.setContentsMargins(14, 14, 14, 10)
        root.setSpacing(12)

        root.addWidget(self._build_input_row())

        main_splitter = QSplitter(Qt.Orientation.Vertical)
        main_splitter.setChildrenCollapsible(False)

        top_splitter = QSplitter(Qt.Orientation.Horizontal)
        top_splitter.setChildrenCollapsible(False)
        top_splitter.addWidget(self._build_2d_panel())
        top_splitter.addWidget(self._build_3d_panel())
        top_splitter.setSizes([600, 600])

        main_splitter.addWidget(top_splitter)
        main_splitter.addWidget(self._build_properties_panel())
        main_splitter.setSizes([560, 260])

        root.addWidget(main_splitter, 1)

        root.addLayout(self._build_bottom_bar())

        self.setCentralWidget(central)

    def _build_input_row(self) -> QWidget:
        group = QGroupBox("Saisie — SMILES ou nom UICPA")
        outer = QVBoxLayout(group)
        outer.setContentsMargins(12, 14, 12, 12)
        outer.setSpacing(6)

        row = QHBoxLayout()
        row.setSpacing(8)

        self.input_mode_combo = QComboBox()
        self.input_mode_combo.addItem("Détection auto", "auto")
        self.input_mode_combo.addItem("SMILES", "smiles")
        self.input_mode_combo.addItem("Nom UICPA", "iupac")
        self.input_mode_combo.setMinimumWidth(150)
        self.input_mode_combo.currentIndexChanged.connect(
            self._update_input_placeholder
        )

        self.smiles_edit = QLineEdit()
        self.smiles_edit.setClearButtonEnabled(True)
        self.smiles_edit.returnPressed.connect(self.generate)

        self.example_combo = QComboBox()
        self.example_combo.addItem("Exemples…")
        for name, smiles in EXAMPLES:
            self.example_combo.addItem(f"SMILES — {name}", ("smiles", smiles))
        for name, text in NAME_EXAMPLES:
            self.example_combo.addItem(f"Nom UICPA — {name}", ("iupac", text))
        self.example_combo.activated.connect(self._pick_example)

        self.generate_btn = QPushButton("Générer")
        self.generate_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.generate_btn.clicked.connect(self.generate)

        row.addWidget(self.input_mode_combo)
        row.addWidget(self.smiles_edit, 1)
        row.addWidget(self.example_combo)
        row.addWidget(self.generate_btn)
        outer.addLayout(row)

        # --- Ligne « Nom UICPA » (anglais vérifié + français automatique) --
        name_row = QHBoxLayout()
        name_row.setSpacing(8)

        name_title = QLabel("Nom UICPA :")
        name_title.setStyleSheet("color:#8a92a5; font-weight:600;")

        self.iupac_en_label = QLabel("—")
        self.iupac_en_label.setWordWrap(True)
        self.iupac_en_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )
        self.iupac_en_label.setSizePolicy(
            QSizePolicy.Policy.Expanding, QSizePolicy.Policy.Preferred
        )

        self.iupac_badge = QLabel("")
        self.iupac_badge.setStyleSheet("color:#8a92a5;")

        self.copy_iupac_btn = QPushButton("Copier")
        self.copy_iupac_btn.setEnabled(False)
        self.copy_iupac_btn.setCursor(Qt.CursorShape.PointingHandCursor)
        self.copy_iupac_btn.clicked.connect(self.copy_iupac)

        name_row.addWidget(name_title)
        name_row.addWidget(self.iupac_en_label, 1)
        name_row.addWidget(self.iupac_badge)
        name_row.addWidget(self.copy_iupac_btn)
        outer.addLayout(name_row)

        self.iupac_fr_label = QLabel("")
        self.iupac_fr_label.setStyleSheet("color:#aeb6c7;")
        self.iupac_fr_label.setWordWrap(True)
        self.iupac_fr_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )
        self.iupac_fr_label.setVisible(False)
        outer.addWidget(self.iupac_fr_label)

        self._update_input_placeholder()
        return group

    def _update_input_placeholder(self) -> None:
        mode = self.input_mode_combo.currentData()
        if mode == "iupac":
            self.smiles_edit.setPlaceholderText(
                "Ex. : acide acétique, benzène, chlorure de sodium…"
            )
        elif mode == "smiles":
            self.smiles_edit.setPlaceholderText(
                "Ex. : CC(=O)Oc1ccccc1C(=O)O   (aspirine)"
            )
        else:
            self.smiles_edit.setPlaceholderText(
                "SMILES ou nom UICPA — ex. : CCO ou éthanol"
            )

    def _build_2d_panel(self) -> QWidget:
        group = QGroupBox("Structure 2D")
        layout = QVBoxLayout(group)
        layout.setContentsMargins(10, 12, 10, 10)

        self.image_label = QLabel("La structure 2D apparaîtra ici.")
        self.image_label.setAlignment(Qt.AlignmentFlag.AlignCenter)
        self.image_label.setMinimumSize(320, 320)
        self.image_label.setSizePolicy(
            QSizePolicy.Policy.Ignored, QSizePolicy.Policy.Ignored
        )
        self.image_label.setStyleSheet(
            f"background:{_BG_LABEL}; border-radius:10px; color:#7c8394;"
        )
        layout.addWidget(self.image_label)
        return group

    def _build_3d_panel(self) -> QWidget:
        group = QGroupBox("Structure 3D")
        layout = QVBoxLayout(group)
        layout.setContentsMargins(10, 12, 10, 10)
        layout.setSpacing(0)

        self.viewer = Viewer3D()
        layout.addWidget(self.viewer)
        return group

    def _build_properties_panel(self) -> QWidget:
        group = QGroupBox("Propriétés physico-chimiques")
        layout = QVBoxLayout(group)
        layout.setContentsMargins(10, 12, 10, 10)
        layout.setSpacing(8)

        self.properties_table = QTableWidget(0, 5)
        self.properties_table.setHorizontalHeaderLabels(
            ["Propriété", "Valeur", "Unité", "Type", "Méthode"]
        )
        self.properties_table.setEditTriggers(
            QAbstractItemView.EditTrigger.NoEditTriggers
        )
        self.properties_table.setSelectionBehavior(
            QAbstractItemView.SelectionBehavior.SelectRows
        )
        self.properties_table.setSelectionMode(
            QAbstractItemView.SelectionMode.SingleSelection
        )
        self.properties_table.setAlternatingRowColors(True)
        self.properties_table.verticalHeader().setVisible(False)
        self.properties_table.setWordWrap(False)
        self.properties_table.setTextElideMode(Qt.TextElideMode.ElideRight)
        self.properties_table.setMinimumHeight(140)

        header = self.properties_table.horizontalHeader()
        header.setSectionResizeMode(0, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(1, QHeaderView.ResizeMode.Interactive)
        header.resizeSection(1, 260)
        header.setSectionResizeMode(2, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(3, QHeaderView.ResizeMode.ResizeToContents)
        header.setSectionResizeMode(4, QHeaderView.ResizeMode.Stretch)

        layout.addWidget(self.properties_table)

        footer = QHBoxLayout()
        footer.setSpacing(8)

        self.properties_legend = QLabel(
            "Vert : exacte / fiable   ·   Orange : estimation   ·   Gris : indisponible"
        )
        self.properties_legend.setStyleSheet("color:#8a92a5;")

        self.export_props_btn = QPushButton("Exporter CSV…")
        self.export_props_btn.setEnabled(False)
        self.export_props_btn.clicked.connect(self.export_properties)

        footer.addWidget(self.properties_legend, 1)
        footer.addWidget(self.export_props_btn)
        layout.addLayout(footer)
        return group

    def _build_bottom_bar(self) -> QHBoxLayout:
        bar = QHBoxLayout()
        bar.setSpacing(8)

        self.info_label = QLabel(
            "Saisissez un SMILES puis cliquez sur « Générer »."
        )
        self.info_label.setWordWrap(True)
        self.info_label.setTextInteractionFlags(
            Qt.TextInteractionFlag.TextSelectableByMouse
        )

        self.export2d_btn = QPushButton("Exporter 2D…")
        self.export2d_btn.setEnabled(False)
        self.export2d_btn.clicked.connect(self.export_2d)

        self.export3d_btn = QPushButton("Exporter 3D…")
        self.export3d_btn.setEnabled(False)
        self.export3d_btn.clicked.connect(self.export_3d)

        bar.addWidget(self.info_label, 1)
        bar.addWidget(self.export2d_btn)
        bar.addWidget(self.export3d_btn)
        return bar

    def _apply_theme(self) -> None:
        self.setStyleSheet(
            f"""
            QMainWindow, QWidget {{ background:#0f1116; color:#e6e9f0; }}
            QGroupBox {{
                border:1px solid rgba(255,255,255,.10);
                border-radius:12px; margin-top:10px; padding-top:6px;
                background:{_BG_PANEL};
                font-weight:600;
            }}
            QGroupBox::title {{
                subcontrol-origin: margin; left:12px; padding:0 6px;
                color:#aeb6c7;
            }}
            QLineEdit {{
                background:#0b0e14; border:1px solid rgba(255,255,255,.14);
                border-radius:8px; padding:9px 12px; font-family:monospace;
                font-size:14px; selection-background-color:#2f6bdb;
            }}
            QLineEdit:focus {{ border:1px solid #5b9dff; }}
            QPushButton {{
                background:#232837; border:1px solid rgba(255,255,255,.12);
                border-radius:8px; padding:9px 16px; font-weight:600;
            }}
            QPushButton:hover {{ background:#2b3242; }}
            QPushButton:pressed {{ background:#1b202c; }}
            QPushButton:disabled {{ color:#5a6070; background:#191d27; }}
            QComboBox {{
                background:#232837; border:1px solid rgba(255,255,255,.12);
                border-radius:8px; padding:8px 12px; min-width:130px;
            }}
            QComboBox QAbstractItemView {{
                background:#232837; selection-background-color:#2f6bdb;
                border:1px solid rgba(255,255,255,.12);
            }}
            QTableWidget {{
                background:#12151d; alternate-background-color:#161a23;
                border:1px solid rgba(255,255,255,.08); border-radius:8px;
                gridline-color:rgba(255,255,255,.06);
                selection-background-color:#2f6bdb; font-size:12.5px;
            }}
            QTableWidget::item {{ padding:3px 6px; }}
            QHeaderView::section {{
                background:#1b1f2a; color:#aeb6c7; border:none;
                border-bottom:1px solid rgba(255,255,255,.10);
                padding:6px 8px; font-weight:600;
            }}
            QSplitter::handle {{ background:transparent; width:10px; }}
            QSplitter::handle:vertical {{ height:10px; }}
            QStatusBar {{ color:#8a92a5; }}
            """
        )

    # ------------------------------------------------------------- actions
    def _pick_example(self, index: int) -> None:
        data = self.example_combo.itemData(index)
        if not data:
            return
        mode, text = data
        mode_index = self.input_mode_combo.findData(mode)
        if mode_index >= 0:
            self.input_mode_combo.setCurrentIndex(mode_index)
        self.smiles_edit.setText(text)
        self.example_combo.setCurrentIndex(0)
        self.generate()

    def _clear_iupac_display(self, message: str = "Calcul du nom UICPA…") -> None:
        self._iupac_english = ""
        self.iupac_en_label.setText(message)
        self.iupac_en_label.setStyleSheet("color:#8a92a5;")
        self.iupac_badge.setText("")
        self.iupac_badge.setToolTip("")
        self.iupac_badge.setStyleSheet("color:#8a92a5;")
        self.iupac_fr_label.setText("")
        self.iupac_fr_label.setVisible(False)
        self.copy_iupac_btn.setEnabled(False)

    def generate(self) -> None:
        text = self.smiles_edit.text().strip()
        mode = self.input_mode_combo.currentData() or "auto"
        self._request_id += 1
        request_id = self._request_id

        if mode in {"auto", "smiles"}:
            try:
                mol = chemistry.parse_smiles(text)
            except chemistry.SmilesError as exc:
                if mode == "smiles":
                    self._show_error(str(exc))
                    return
            else:
                self._start_generation(mol, request_id)
                return

        self._resolve_name(text, request_id)

    def _resolve_name(self, text: str, request_id: int) -> None:
        if not text:
            self._show_error("Veuillez saisir un nom UICPA ou un SMILES.")
            return

        self.generate_btn.setEnabled(False)
        self.statusBar().showMessage("Résolution du nom UICPA…")

        worker = NameResolveWorker(request_id, text, self)
        worker.success.connect(self._on_name_success)
        worker.failure.connect(self._on_name_failure)
        worker.finished.connect(lambda w=worker: self._on_worker_finished(w))
        self._workers.add(worker)
        worker.start()

    def _on_name_success(self, request_id: int, smiles: str) -> None:
        if request_id != self._request_id:
            return
        try:
            mol = chemistry.parse_smiles(smiles)
        except chemistry.SmilesError as exc:
            self._show_error(f"Nom UICPA résolu, mais structure invalide : {exc}")
            return
        self._start_generation(mol, request_id)

    def _on_name_failure(self, request_id: int, message: str) -> None:
        if request_id != self._request_id:
            return
        self._show_error(message)

    def _start_generation(self, mol: Chem.Mol, request_id: int) -> None:
        # --- 2D (rapide, dans le thread principal) -----------------------
        try:
            self._png_bytes = chemistry.generate_2d_png(mol)
            self._svg_text = chemistry.generate_2d_svg(mol)
        except Exception as exc:  # noqa: BLE001
            self._show_error(f"Erreur lors du rendu 2D : {exc}")
            return

        pixmap = QPixmap()
        pixmap.loadFromData(self._png_bytes, "PNG")
        self._pixmap_original = pixmap
        self._update_2d_pixmap()

        info = chemistry.compute_info(mol)
        self.info_label.setStyleSheet("")
        self.info_label.setText(info.summary())
        self.export2d_btn.setEnabled(True)

        # --- Propriétés (calcul immédiat, purement local) ----------------
        self._fill_properties(mol)

        canonical = Chem.MolToSmiles(mol)
        self._clear_iupac_display()

        # --- 3D (en arrière-plan) ----------------------------------------
        self._molblock = None
        self.export3d_btn.setEnabled(False)
        self.generate_btn.setEnabled(False)
        self.statusBar().showMessage("Génération de la structure 3D…")
        self.viewer.clear()
        self.viewer.set_placeholder("Calcul de la géométrie 3D…")

        worker_3d = Embed3DWorker(request_id, canonical, self)
        worker_3d.success.connect(self._on_3d_success)
        worker_3d.failure.connect(self._on_3d_failure)
        worker_3d.finished.connect(lambda w=worker_3d: self._on_worker_finished(w))
        self._workers.add(worker_3d)
        worker_3d.start()

        # --- Nom UICPA (openclatura + vérification OPSIN) -----------------
        worker_name = IupacNameWorker(request_id, canonical, self)
        worker_name.result.connect(self._on_iupac_result)
        worker_name.failure.connect(self._on_iupac_failure)
        worker_name.finished.connect(
            lambda w=worker_name: self._on_worker_finished(w)
        )
        self._workers.add(worker_name)
        worker_name.start()

    def _on_3d_success(self, request_id: int, molblock: str) -> None:
        if request_id != self._request_id:
            return
        self._molblock = molblock
        self.viewer.load_molecule(molblock)
        self.export3d_btn.setEnabled(True)
        self.statusBar().showMessage("Structure générée avec succès.")

    def _on_3d_failure(self, request_id: int, message: str) -> None:
        if request_id != self._request_id:
            return
        self._molblock = None
        self.viewer.clear()
        self.viewer.set_placeholder(
            "Structure 3D indisponible pour cette molécule."
        )
        self.statusBar().showMessage(f"Échec de la génération 3D : {message}")

    def _on_worker_finished(self, worker: QThread) -> None:
        self._workers.discard(worker)
        if not self._workers:
            self.generate_btn.setEnabled(True)

    def _on_iupac_result(self, request_id: int, result: object) -> None:
        if request_id != self._request_id:
            return
        if not isinstance(result, nomenclature.IupacResult):
            result = None

        if result is None:
            self._iupac_english = ""
            self.iupac_en_label.setStyleSheet("color:#8a92a5;")
            self.iupac_badge.setText("non vérifié")
            self.iupac_badge.setStyleSheet("color:#8a92a5;")
            if not nomenclature.opsin_available():
                self.iupac_en_label.setText(
                    "Nom UICPA indisponible — Java 11+ requis pour la vérification."
                )
                self.iupac_badge.setToolTip(
                    "La vérification OPSIN nécessite Java 11 ou plus."
                )
            else:
                self.iupac_en_label.setText(
                    "Nom UICPA indisponible — nom non vérifié."
                )
                self.iupac_badge.setToolTip(
                    "Le nom généré n'a pas pu être confirmé par OPSIN ; "
                    "il n'est pas affiché pour éviter toute ambiguïté."
                )
            self.iupac_fr_label.setText("")
            self.iupac_fr_label.setVisible(False)
            self.copy_iupac_btn.setEnabled(False)
            return

        self._iupac_english = result.english
        self.iupac_en_label.setText(result.english)
        self.iupac_en_label.setStyleSheet("color:#e6e9f0; font-weight:600;")
        if result.verified:
            self.iupac_badge.setText("✅ vérifié OPSIN")
            self.iupac_badge.setStyleSheet("color:#7fd18b;")
        else:
            self.iupac_badge.setText("non vérifié")
            self.iupac_badge.setStyleSheet("color:#f0b45a;")
        self.iupac_badge.setToolTip(result.note)

        if result.french and result.french.casefold() != result.english.casefold():
            self.iupac_fr_label.setText(
                f"FR — {result.french}   ·   traduction automatique"
            )
            self.iupac_fr_label.setVisible(True)
        else:
            self.iupac_fr_label.setText("")
            self.iupac_fr_label.setVisible(False)
        self.copy_iupac_btn.setEnabled(True)

    def _on_iupac_failure(self, request_id: int, message: str) -> None:
        if request_id != self._request_id:
            return
        self._clear_iupac_display("Nom UICPA indisponible.")
        self.iupac_badge.setText("non vérifié")
        self.iupac_badge.setToolTip(message)

    def copy_iupac(self) -> None:
        if not self._iupac_english:
            return
        QGuiApplication.clipboard().setText(self._iupac_english)
        self.statusBar().showMessage("Nom UICPA copié dans le presse-papiers.")

    def _show_error(self, message: str) -> None:
        self.info_label.setText(message)
        self.info_label.setStyleSheet("color:#ff7b7b;")
        self.statusBar().showMessage(message)

    # ----------------------------------------------------------- propriétés
    def _fill_properties(self, mol: Chem.Mol) -> None:
        """Remplit le tableau avec les propriétés calculées/estimées."""
        try:
            entries = properties.build_property_table(mol)
        except Exception as exc:  # noqa: BLE001 - ne jamais bloquer la génération
            self._property_entries = []
            self.properties_table.setRowCount(0)
            self.export_props_btn.setEnabled(False)
            self.statusBar().showMessage(
                f"Propriétés indisponibles pour cette molécule : {exc}"
            )
            return

        self._property_entries = entries
        table = self.properties_table
        table.setRowCount(len(entries))

        for row, entry in enumerate(entries):
            values = [
                entry.name,
                entry.value,
                entry.unit,
                _KIND_LABELS.get(entry.kind, entry.kind),
                entry.method,
            ]
            for column, text in enumerate(values):
                item = QTableWidgetItem(text)
                if entry.note:
                    item.setToolTip(entry.note)
                if column == 3:
                    item.setForeground(
                        QColor(_KIND_COLORS.get(entry.kind, "#e6e9f0"))
                    )
                elif column == 1:
                    item.setForeground(
                        QColor("#e6e9f0" if entry.kind != "unavailable" else "#8a92a5")
                    )
                if column in (1, 2, 3):
                    item.setTextAlignment(Qt.AlignmentFlag.AlignCenter)
                table.setItem(row, column, item)

        self.export_props_btn.setEnabled(bool(entries))

    def export_properties(self) -> None:
        if not self._property_entries:
            return

        path, _selected = QFileDialog.getSaveFileName(
            self,
            "Exporter les propriétés",
            "proprietes.csv",
            "Fichier CSV (*.csv)",
        )
        if not path:
            return
        if not path.lower().endswith(".csv"):
            path += ".csv"

        try:
            with open(path, "w", newline="", encoding="utf-8") as handle:
                writer = csv.writer(handle, delimiter=";")
                writer.writerow(
                    ["Propriété", "Valeur", "Unité", "Type", "Méthode", "Note"]
                )
                for entry in self._property_entries:
                    writer.writerow(
                        [
                            entry.name,
                            entry.value,
                            entry.unit,
                            _KIND_LABELS.get(entry.kind, entry.kind),
                            entry.method,
                            entry.note,
                        ]
                    )
            self.statusBar().showMessage(f"Propriétés exportées : {path}")
        except OSError as exc:
            QMessageBox.critical(self, "Erreur d'export", str(exc))

    # -------------------------------------------------------------- exports
    def export_2d(self) -> None:
        if self._png_bytes is None:
            return

        path, selected = QFileDialog.getSaveFileName(
            self,
            "Exporter la structure 2D",
            "molecule_2d.png",
            "Image PNG (*.png);;Image vectorielle SVG (*.svg)",
        )
        if not path:
            return

        try:
            if "svg" in selected.lower() or path.lower().endswith(".svg"):
                if not path.lower().endswith(".svg"):
                    path += ".svg"
                Path(path).write_text(self._svg_text or "", encoding="utf-8")
            else:
                if not path.lower().endswith(".png"):
                    path += ".png"
                Path(path).write_bytes(self._png_bytes)
            self.statusBar().showMessage(f"Structure 2D exportée : {path}")
        except OSError as exc:
            QMessageBox.critical(self, "Erreur d'export", str(exc))

    def export_3d(self) -> None:
        if self._molblock is None:
            return

        path, selected = QFileDialog.getSaveFileName(
            self,
            "Exporter la structure 3D",
            "molecule_3d.sdf",
            "Structure SDF (*.sdf);;Protéine PDB (*.pdb);;Coordonnées XYZ (*.xyz)",
        )
        if not path:
            return

        try:
            if "pdb" in selected.lower() or path.lower().endswith(".pdb"):
                if not path.lower().endswith(".pdb"):
                    path += ".pdb"
                content = chemistry.molblock_to_pdb(self._molblock)
            elif "xyz" in selected.lower() or path.lower().endswith(".xyz"):
                if not path.lower().endswith(".xyz"):
                    path += ".xyz"
                content = chemistry.molblock_to_xyz(self._molblock)
            else:
                if not path.lower().endswith(".sdf"):
                    path += ".sdf"
                content = chemistry.molblock_to_sdf(self._molblock)
            Path(path).write_text(content, encoding="utf-8")
            self.statusBar().showMessage(f"Structure 3D exportée : {path}")
        except Exception as exc:  # noqa: BLE001
            QMessageBox.critical(self, "Erreur d'export", str(exc))

    # -------------------------------------------------------------- resize
    def resizeEvent(self, event) -> None:  # noqa: N802 - API Qt
        super().resizeEvent(event)
        self._update_2d_pixmap()

    def closeEvent(self, event) -> None:  # noqa: N802 - API Qt
        # Ne jamais détruire un QThread encore en cours d'exécution.
        for worker in list(self._workers):
            if worker.isRunning():
                worker.wait(3000)
        super().closeEvent(event)

    def _update_2d_pixmap(self) -> None:
        if self._pixmap_original is None or self._pixmap_original.isNull():
            return
        target = self.image_label.size()
        if target.width() <= 1 or target.height() <= 1:
            return
        scaled = self._pixmap_original.scaled(
            target,
            Qt.AspectRatioMode.KeepAspectRatio,
            Qt.TransformationMode.SmoothTransformation,
        )
        self.image_label.setPixmap(scaled)
