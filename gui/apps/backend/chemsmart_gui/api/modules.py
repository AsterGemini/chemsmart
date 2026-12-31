from fastapi import APIRouter, HTTPException, status

from chemsmart_gui.adapters.chemsmart_adapter import ChemsmartAdapter
from chemsmart_gui.domain.modules import (
    DatabasePreviewRequest,
    DatabasePreviewResponse,
    DatabaseRecordPreview,
    IteratorPreviewRequest,
    IteratorPreviewResponse,
    ThermochemistryPreviewRequest,
    ThermochemistryPreviewResponse,
)

router = APIRouter(prefix="/api/modules", tags=["modules"])
_adapter = ChemsmartAdapter()


@router.post(
    "/thermochemistry/preview",
    response_model=ThermochemistryPreviewResponse,
)
def preview_thermochemistry(
    request: ThermochemistryPreviewRequest,
) -> ThermochemistryPreviewResponse:
    try:
        result = _adapter.preview_thermochemistry(
            document=request.document,
            temperature_k=request.temperature_k,
            frequencies_cm_minus_1=request.frequencies_cm_minus_1,
            electronic_energy_hartree=request.electronic_energy_hartree,
        )
    except (ValueError, AttributeError, TypeError) as exc:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=str(exc),
        ) from exc

    return ThermochemistryPreviewResponse(
        temperature_k=float(result["temperature_k"]),
        electronic_energy_hartree=float(result["electronic_energy_hartree"]),
        zero_point_energy_j_per_mol=result["zero_point_energy_j_per_mol"],  # type: ignore[arg-type]
        enthalpy_j_per_mol=result["enthalpy_j_per_mol"],  # type: ignore[arg-type]
        gibbs_free_energy_j_per_mol=result["gibbs_free_energy_j_per_mol"],  # type: ignore[arg-type]
        frequencies_cm_minus_1=list(result["frequencies_cm_minus_1"]),  # type: ignore[arg-type]
        submitted=False,
    )


@router.post("/database/preview", response_model=DatabasePreviewResponse)
def preview_database(
    request: DatabasePreviewRequest,
) -> DatabasePreviewResponse:
    try:
        records = _adapter.preview_database(request.document)
    except (ValueError, TypeError) as exc:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=str(exc),
        ) from exc

    return DatabasePreviewResponse(
        record_count=len(records),
        records=[DatabaseRecordPreview(**record) for record in records],
        submitted=False,
    )


@router.post("/iterator/preview", response_model=IteratorPreviewResponse)
def preview_iterator(
    request: IteratorPreviewRequest,
) -> IteratorPreviewResponse:
    del request
    try:
        filename, content = _adapter.preview_iterator_template()
    except (ValueError, OSError) as exc:
        raise HTTPException(
            status_code=status.HTTP_400_BAD_REQUEST,
            detail=str(exc),
        ) from exc

    return IteratorPreviewResponse(
        filename=filename,
        content=content,
        submitted=False,
    )
