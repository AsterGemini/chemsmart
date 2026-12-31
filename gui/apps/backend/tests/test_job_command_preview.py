from pathlib import Path

from fastapi.testclient import TestClient

from chemsmart_gui.main import app

client = TestClient(app)


def write_yaml(path: Path) -> None:
    path.parent.mkdir(parents=True, exist_ok=True)
    path.write_text("synthetic: true\n", encoding="utf-8")


def test_job_config_lists_server_and_project_names(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    write_yaml(tmp_path / ".chemsmart" / "server" / "local.yaml")
    write_yaml(tmp_path / ".chemsmart" / "gaussian" / "water.yaml")
    write_yaml(tmp_path / ".chemsmart" / "gaussian" / "defaults.yaml")
    write_yaml(tmp_path / ".chemsmart" / "orca" / "co2.yaml")

    response = client.get("/api/jobs/config")

    assert response.status_code == 200
    assert response.json() == {
        "servers": ["local"],
        "gaussian_projects": ["water"],
        "orca_projects": ["co2"],
    }


def test_job_config_returns_empty_lists_when_folders_are_missing(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.setattr(Path, "home", lambda: tmp_path)

    response = client.get("/api/jobs/config")

    assert response.status_code == 200
    assert response.json() == {
        "servers": [],
        "gaussian_projects": [],
        "orca_projects": [],
    }


def test_command_preview_builds_cli_without_submission(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    write_yaml(tmp_path / ".chemsmart" / "server" / "local.yaml")
    write_yaml(tmp_path / ".chemsmart" / "gaussian" / "water.yaml")

    response = client.post(
        "/api/jobs/command-preview",
        json={
            "action": "sub",
            "server": "local",
            "program": "gaussian",
            "project": "water",
            "filename": "water.xyz",
            "charge": 0,
            "multiplicity": 1,
            "jobtype": "opt",
        },
    )

    assert response.status_code == 200
    body = response.json()
    assert body["submitted"] is False
    assert body["command"] == (
        "chemsmart sub -s local gaussian -p water "
        "-f water.xyz -c 0 -m 1 opt"
    )


def test_gaussian_run_preview_is_rejected(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    write_yaml(tmp_path / ".chemsmart" / "server" / "local.yaml")
    write_yaml(tmp_path / ".chemsmart" / "gaussian" / "water.yaml")

    response = client.post(
        "/api/jobs/command-preview",
        json={
            "action": "run",
            "server": "local",
            "program": "gaussian",
            "project": "water",
            "filename": "water.xyz",
            "charge": 0,
            "multiplicity": 1,
            "jobtype": "opt",
        },
    )

    assert response.status_code == 400
    assert response.json()["detail"] == "Gaussian jobs use sub only."


def test_orca_run_preview_remains_available(
    tmp_path: Path,
    monkeypatch,
) -> None:
    monkeypatch.setattr(Path, "home", lambda: tmp_path)
    write_yaml(tmp_path / ".chemsmart" / "server" / "local.yaml")
    write_yaml(tmp_path / ".chemsmart" / "orca" / "co2.yaml")

    response = client.post(
        "/api/jobs/command-preview",
        json={
            "action": "run",
            "server": "local",
            "program": "orca",
            "project": "co2",
            "filename": "co2.xyz",
            "charge": 0,
            "multiplicity": 1,
            "jobtype": "opt",
        },
    )

    assert response.status_code == 200
    assert response.json()["command"] == (
        "chemsmart run -s local orca -p co2 -f co2.xyz -c 0 -m 1 opt"
    )


def test_submit_remains_disabled() -> None:
    response = client.post("/api/jobs/submit")

    assert response.status_code == 403
