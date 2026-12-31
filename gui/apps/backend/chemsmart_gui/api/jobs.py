from fastapi import APIRouter, HTTPException, status

from chemsmart_gui.adapters.chemsmart_adapter import ChemsmartAdapter
from chemsmart_gui.domain.jobs import JobPreviewRequest, JobPreviewResponse

router = APIRouter(prefix="/api/jobs", tags=["jobs"])
_adapter = ChemsmartAdapter()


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
