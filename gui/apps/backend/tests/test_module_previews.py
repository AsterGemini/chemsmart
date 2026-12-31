from fastapi.testclient import TestClient

from chemsmart_gui.adapters.chemsmart_adapter import ChemsmartAdapter
from chemsmart_gui.main import app

client = TestClient(app)
WATER_PATH = "sample-data/water.xyz"


def open_water_document() -> dict:
    return ChemsmartAdapter().open_molecule_from_path(WATER_PATH).model_dump()


def test_thermochemistry_preview_uses_synthetic_frequencies() -> None:
    response = client.post(
        "/api/modules/thermochemistry/preview",
        json={"document": open_water_document()},
    )

    assert response.status_code == 200
    body = response.json()
    assert body["source"] == "synthetic"
    assert body["submitted"] is False
    assert body["frequencies_cm_minus_1"] == [1600.0, 3600.0, 3700.0]
    assert body["gibbs_free_energy_j_per_mol"] is not None
    assert body["enthalpy_j_per_mol"] is not None
    assert body["zero_point_energy_j_per_mol"] is not None


def test_database_preview_round_trips_synthetic_record() -> None:
    response = client.post(
        "/api/modules/database/preview",
        json={"document": open_water_document()},
    )

    assert response.status_code == 200
    body = response.json()
    assert body["source"] == "synthetic"
    assert body["submitted"] is False
    assert body["record_count"] == 1
    assert body["records"][0]["record_id"] == "synthetic-gui-preview"
    assert body["records"][0]["program"] == "synthetic"


def test_iterator_preview_returns_chemsmart_template() -> None:
    response = client.post("/api/modules/iterator/preview", json={})

    assert response.status_code == 200
    body = response.json()
    assert body["submitted"] is False
    assert body["filename"] == "iterate_template.toml"
    assert "CHEMSMART Iterate Configuration Template" in body["content"]
    assert "[[skeletons]]" in body["content"]
