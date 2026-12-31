from fastapi.testclient import TestClient

from chemsmart_gui.adapters.chemsmart_adapter import ChemsmartAdapter
from chemsmart_gui.main import app

client = TestClient(app)
WATER_PATH = "sample-data/water.xyz"


def open_water_document() -> dict:
    return ChemsmartAdapter().open_molecule_from_path(WATER_PATH).model_dump()


def test_preview_gaussian_job_writes_input_without_submission() -> None:
    response = client.post(
        "/api/jobs/preview",
        json={
            "document": open_water_document(),
            "program": "gaussian",
            "method": "b3lyp",
            "basis": "6-31g",
            "jobtype": "opt",
            "freq": True,
            "title": "synthetic water preview",
        },
    )

    assert response.status_code == 200
    body = response.json()
    assert body["submitted"] is False
    assert body["filetype"] == "com"
    assert "# opt freq b3lyp 6-31g" in body["content"]
    assert "O        0.0000000000" in body["content"]
    assert "not submitted" in body["submission_blocked_reason"]


def test_preview_orca_job_writes_input_without_submission() -> None:
    response = client.post(
        "/api/jobs/preview",
        json={
            "document": open_water_document(),
            "program": "orca",
            "method": "b3lyp",
            "basis": "def2-SVP",
            "jobtype": "opt",
            "freq": False,
            "title": "synthetic water preview",
        },
    )

    assert response.status_code == 200
    body = response.json()
    assert body["submitted"] is False
    assert body["filetype"] == "inp"
    assert "! Opt b3lyp def2-SVP" in body["content"]
    assert "* xyz 0 1" in body["content"]


def test_submit_job_is_disabled() -> None:
    response = client.post("/api/jobs/submit")

    assert response.status_code == 403
    assert "disabled" in response.json()["detail"]
