"""Launch the CHEMSMART GUI.

Registered as ``chemsmart run gui``. Starts the local FastAPI backend
and opens the Electron window with the built frontend.
"""

import shutil
import subprocess
import sys
from pathlib import Path

import click


def gui_root() -> Path:
    """Return the GUI directory next to this CHEMSMART checkout."""
    root = Path(__file__).resolve().parents[2] / "gui"
    launcher = root / "scripts" / "start.mjs"
    if not launcher.is_file():
        raise click.ClickException(
            f"CHEMSMART GUI launcher not found at {launcher}."
        )
    return root


@click.command(name="gui")
def gui() -> None:
    """Start the GUI backend and open the Electron window."""
    node = shutil.which("node")
    if node is None:
        raise click.ClickException(
            "Node.js is required to run the CHEMSMART GUI."
        )

    root = gui_root()
    completed = subprocess.run(
        [node, str(root / "scripts" / "start.mjs")],
        cwd=root,
        check=False,
    )
    sys.exit(completed.returncode)
