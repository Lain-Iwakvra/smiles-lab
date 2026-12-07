"""Viewer 3D interactif basé sur 3Dmol.js embarqué dans QtWebEngine."""

from __future__ import annotations

import json
from pathlib import Path

from PyQt6.QtCore import QUrl
from PyQt6.QtGui import QColor
from PyQt6.QtWebEngineWidgets import QWebEngineView
from PyQt6.QtWidgets import QVBoxLayout, QWidget

_ASSETS_DIR = Path(__file__).resolve().parent / "assets"
_VIEWER_HTML = _ASSETS_DIR / "viewer.html"


class Viewer3D(QWidget):
    """Widget affichant une molécule en 3D de façon manipulable.

    La page HTML (3Dmol.js) est chargée une seule fois ; on lui transmet ensuite
    les blocs MOL via :meth:`load_molecule`.
    """

    def __init__(self, parent: QWidget | None = None) -> None:
        super().__init__(parent)

        self._view = QWebEngineView(self)
        self._view.page().setBackgroundColor(QColor("#0f1116"))

        layout = QVBoxLayout(self)
        layout.setContentsMargins(0, 0, 0, 0)
        layout.addWidget(self._view)

        self._ready = False
        self._pending_molblock: str | None = None
        self._pending_placeholder: str | None = None

        self._view.loadFinished.connect(self._on_load_finished)
        self._view.setUrl(QUrl.fromLocalFile(str(_VIEWER_HTML)))

    # ------------------------------------------------------------------ API
    def load_molecule(self, molblock: str) -> None:
        """Affiche une nouvelle molécule (bloc MOL/SDF)."""
        self._pending_molblock = molblock
        self._pending_placeholder = None
        if self._ready:
            self._run(f"window.loadMolecule({json.dumps(molblock)});")

    def clear(self) -> None:
        """Vide la scène 3D."""
        self._pending_molblock = None
        if self._ready:
            self._run("window.clearMolecule();")

    def set_placeholder(self, text: str) -> None:
        """Affiche un message par-dessus la zone 3D (ex. « Calcul en cours… »)."""
        self._pending_placeholder = text
        if self._ready:
            self._run(f"window.setPlaceholderText({json.dumps(text)});")

    # -------------------------------------------------------------- interne
    def _on_load_finished(self, ok: bool) -> None:
        self._ready = bool(ok)
        if not ok:
            return
        if self._pending_molblock is not None:
            self._run(f"window.loadMolecule({json.dumps(self._pending_molblock)});")
        elif self._pending_placeholder is not None:
            self._run(f"window.setPlaceholderText({json.dumps(self._pending_placeholder)});")

    def _run(self, script: str) -> None:
        self._view.page().runJavaScript(script)
