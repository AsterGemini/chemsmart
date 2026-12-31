from pathlib import Path

from fastapi.testclient import TestClient

from chemsmart_gui.main import FRONTEND_DIST, app

client = TestClient(app)


def test_api_health_still_works_when_frontend_is_served() -> None:
    response = client.get("/api/health")

    assert response.status_code == 200
    assert response.json() == {"status": "ok"}


def test_root_serves_built_frontend_when_dist_exists() -> None:
    index_path = FRONTEND_DIST / "index.html"
    response = client.get("/")

    if not index_path.is_file():
        assert response.status_code == 404
        return

    assert response.status_code == 200
    assert "text/html" in response.headers["content-type"]
    assert "CHEMSMART GUI" in response.text
    assert Path(index_path).name == "index.html"


def test_submit_stays_disabled() -> None:
    response = client.post("/api/jobs/submit")

    assert response.status_code == 403
