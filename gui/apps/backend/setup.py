"""Install the CHEMSMART GUI backend and register ``chemsmart run gui``."""

import shutil
import sysconfig
from pathlib import Path

from setuptools import setup
from setuptools.command.develop import develop
from setuptools.command.editable_wheel import editable_wheel
from setuptools.command.install import install

PTH_NAME = "chemsmart_run_gui.pth"


def install_run_gui_pth() -> None:
    """Copy the CLI registration hook into the active site-packages."""
    source = Path(__file__).resolve().parent / PTH_NAME
    destination = Path(sysconfig.get_path("purelib")) / PTH_NAME
    destination.parent.mkdir(parents=True, exist_ok=True)
    shutil.copy2(source, destination)


class InstallWithGuiCommand(install):
    def run(self) -> None:
        super().run()
        install_run_gui_pth()


class DevelopWithGuiCommand(develop):
    def run(self) -> None:
        super().run()
        install_run_gui_pth()


class EditableWheelWithGuiCommand(editable_wheel):
    def run(self) -> None:
        super().run()
        install_run_gui_pth()


setup(
    cmdclass={
        "install": InstallWithGuiCommand,
        "develop": DevelopWithGuiCommand,
        "editable_wheel": EditableWheelWithGuiCommand,
    }
)
