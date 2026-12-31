from typing import Literal

from pydantic import BaseModel, Field

from chemsmart_gui.domain.document import MoleculeDocument


class ThermochemistryPreviewRequest(BaseModel):
    document: MoleculeDocument
    temperature_k: float = Field(default=298.15, gt=0)
    frequencies_cm_minus_1: list[float] = Field(
        default_factory=lambda: [1600.0, 3600.0, 3700.0],
        min_length=1,
    )
    electronic_energy_hartree: float = -76.4


class ThermochemistryPreviewResponse(BaseModel):
    source: Literal["synthetic"] = "synthetic"
    temperature_k: float
    electronic_energy_hartree: float
    zero_point_energy_j_per_mol: float | None
    enthalpy_j_per_mol: float | None
    gibbs_free_energy_j_per_mol: float | None
    frequencies_cm_minus_1: list[float]
    submitted: Literal[False] = False


class DatabasePreviewRequest(BaseModel):
    document: MoleculeDocument


class DatabaseRecordPreview(BaseModel):
    record_id: str
    program: str | None = None
    method: str | None = None
    basis: str | None = None
    jobtype: str | None = None


class DatabasePreviewResponse(BaseModel):
    source: Literal["synthetic"] = "synthetic"
    record_count: int
    records: list[DatabaseRecordPreview]
    submitted: Literal[False] = False


class IteratorPreviewRequest(BaseModel):
    document: MoleculeDocument | None = None


class IteratorPreviewResponse(BaseModel):
    filename: str
    content: str
    submitted: Literal[False] = False
