"""List CHEMSMART server and project names from the user config folders."""

from pathlib import Path


def chemsmart_home() -> Path:
    return Path.home() / ".chemsmart"


def _yaml_names(folder: Path, excluded: set[str] | None = None) -> list[str]:
    if not folder.is_dir():
        return []
    names = []
    for path in sorted(folder.glob("*.yaml")):
        name = path.stem
        if excluded and name in excluded:
            continue
        names.append(name)
    return names


def list_server_names() -> list[str]:
    return _yaml_names(chemsmart_home() / "server")


def list_project_names(program: str) -> list[str]:
    return _yaml_names(chemsmart_home() / program, excluded={"defaults"})


def build_job_command(
    action: str,
    server: str,
    program: str,
    project: str,
    filename: str,
    charge: int,
    multiplicity: int,
    jobtype: str,
) -> str:
    return (
        f"chemsmart {action} -s {server} {program} -p {project} "
        f"-f {filename} -c {charge} -m {multiplicity} {jobtype}"
    )
