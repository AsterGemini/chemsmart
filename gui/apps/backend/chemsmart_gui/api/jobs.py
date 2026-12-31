from fastapi import APIRouter, HTTPException, status

from chemsmart_gui.adapters.chemsmart_adapter import ChemsmartAdapter
from chemsmart_gui.domain.jobs import (
    JobCommandPreviewRequest,
    JobCommandPreviewResponse,
    JobConfigResponse,
    JobPreviewRequest,
    JobPreviewResponse,
)
from chemsmart_gui.jobs_config import (
    build_job_command,
    list_project_names,
    list_server_names,
)

router = APIRouter(prefix="/api/jobs", tags=["jobs"])
_adapter = ChemsmartAdapter()


@router.get("/config", response_model=JobConfigResponse)
def job_config() -> JobConfigResponse:
    return JobConfigResponse(
        servers=list_server_names(),
        gaussian_projects=list_project_names("gaussian"),
        orca_projects=list_project_names("orca"),
    )


@router.post("/command-preview", response_model=JobCommandPreviewResponse)
def preview_job_command(
    request: JobCommandPreviewRequest,
) -> JobCommandPreviewResponse:
    servers = list_server_names()
    projects = list_project_names(request.program)
    if request.server not in servers:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=f"Unknown server name: {request.server}",
        )
    if request.project not in projects:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=f"Unknown project name: {request.project}",
        )
    if request.program == "gaussian" and request.action != "sub":
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail="Gaussian jobs use sub only.",
        )

    return JobCommandPreviewResponse(
        command=build_job_command(
            action=request.action,
            server=request.server,
            program=request.program,
            project=request.project,
            filename=request.filename,
            charge=request.charge,
            multiplicity=request.multiplicity,
            jobtype=request.jobtype,
        ),
        submitted=False,
    )


@router.post("/preview", response_model=JobPreviewResponse)
def preview_job(request: JobPreviewRequest) -> JobPreviewResponse:
    try:
        filename, filetype, content = _adapter.preview_job_input(
            document=request.document,
            program=request.program,
            method=request.method,
            basis=request.basis,
            jobtype=request.jobtype,
            freq=request.freq,
            title=request.title,
        )
    except ValueError as exc:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=str(exc),
        ) from exc

    return JobPreviewResponse(
        program=request.program,
        filename=filename,
        filetype=filetype,  # type: ignore[arg-type]
        content=content,
        submitted=False,
    )


@router.post("/submit")
def submit_job() -> None:
    raise HTTPException(
        status_code=status.HTTP_403_FORBIDDEN,
        detail=(
            "Quantum-chemistry job submission is disabled in this test build."
        ),
    )
