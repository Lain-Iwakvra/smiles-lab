"""Point d'entrée de l'application SMILES Lab."""

from __future__ import annotations

import os
import sys


def _load_main_window():
    """Importe MainWindow, que le module soit lancé en paquet ou en direct."""
    if __package__:
        from .main_window import MainWindow

        return MainWindow

    # Cas d'une exécution directe : python smiles_lab/__main__.py
    from pathlib import Path

    root = Path(__file__).resolve().parent.parent
    if str(root) not in sys.path:
        sys.path.insert(0, str(root))
    from smiles_lab.main_window import MainWindow

    return MainWindow


def main() -> None:
    # Certains environnements (conteneurs, SSH) ne disposent pas du bac à sable
    # Chromium nécessaire à QtWebEngine. On peut le désactiver via une variable
    # d'environnement, sans l'imposer par défaut.
    if os.environ.get("SMILES_LAB_NO_SANDBOX") == "1":
        os.environ.setdefault("QTWEBENGINE_DISABLE_SANDBOX", "1")

    # L'import de QtWebEngineWidgets doit précéder la création de QApplication.
    from PyQt6 import QtWebEngineWidgets  # noqa: F401
    from PyQt6.QtWidgets import QApplication

    MainWindow = _load_main_window()

    app = QApplication(sys.argv)
    app.setApplicationName("SMILES Lab")
    app.setApplicationDisplayName("SMILES Lab")

    window = MainWindow()
    window.show()
    sys.exit(app.exec())


if __name__ == "__main__":
    main()
