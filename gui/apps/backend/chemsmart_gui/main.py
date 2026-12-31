from pathlib import Path

from fastapi import FastAPI, HTTPException
from fastapi.middleware.cors import CORSMiddleware
from fastapi.responses import FileResponse
from fastapi.staticfiles import StaticFiles

from chemsmart_gui.api.documents import router as documents_router
from chemsmart_gui.api.health import router as health_router
from chemsmart_gui.api.jobs import router as jobs_router
from chemsmart_gui.api.modules import router as modules_router

FRONTEND_DIST = Path(__file__).resolve().parents[2] / "frontend" / "dist"

app = FastAPI(title="CHEMSMART GUI Backend", version="0.1.0")
app.add_middleware(
    CORSMiddleware,
    allow_origins=[
        "http://127.0.0.1:5173",
        "http://localhost:5173",
        "null",
    ],
    allow_methods=["GET", "POST"],
    allow_headers=["Content-Type"],
)
app.include_router(health_router)
app.include_router(documents_router)
app.include_router(jobs_router)
app.include_router(modules_router)


def _frontend_index() -> Path | None:
    index_path = FRONTEND_DIST / "index.html"
    return index_path if index_path.is_file() else None


if (FRONTEND_DIST / "assets").is_dir():
    app.mount(
        "/assets",
        StaticFiles(directory=FRONTEND_DIST / "assets"),
        name="frontend-assets",
    )


@app.get("/")
def frontend_index() -> FileResponse:
    index_path = _frontend_index()
    if index_path is None:
        raise HTTPException(status_code=404, detail="Frontend build is missing.")
    return FileResponse(index_path)


@app.get("/index.html")
def frontend_index_html() -> FileResponse:
    return frontend_index()
