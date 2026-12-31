"""Register ``chemsmart run gui`` on the installed CHEMSMART CLI."""

import importlib.util
from pathlib import Path

import click


def _skip_jobrunner_for_gui(run: click.Group) -> None:
    """Let ``chemsmart run gui`` start without a server yaml."""
    if getattr(run, "_chemsmart_gui_jobrunner_skipped", False):
        return

    original = run.callback

    def callback(*args, **kwargs):
        ctx = click.get_current_context()
        if ctx.invoked_subcommand == "gui":
            ctx.ensure_object(dict)
            return None
        return original(*args, **kwargs)

    run.callback = callback
    run._chemsmart_gui_jobrunner_skipped = True


def register() -> None:
    """Add the GUI launcher to ``chemsmart run`` when it is missing."""
    try:
        from chemsmart.cli.run import run
    except Exception:
        return

    _skip_jobrunner_for_gui(run)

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
