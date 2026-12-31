"""Register ``chemsmart run gui`` on the installed CHEMSMART CLI."""

import importlib.util
from pathlib import Path


def register() -> None:
    """Add the GUI launcher to ``chemsmart run`` when it is missing."""
    try:
        from chemsmart.cli.run import run
    except Exception:
        return

    if "gui" in run.commands:
        return

    gui_py = (
        Path(__file__).resolve().parents[4] / "chemsmart" / "cli" / "gui.py"
    )
    if not gui_py.is_file():
        return

    spec = importlib.util.spec_from_file_location(
        "chemsmart_gui_run_command",
        gui_py,
    )
    if spec is None or spec.loader is None:
        return

    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    run.add_command(module.gui)
