from typing import Literal

from pydantic import BaseModel, Field

from chemsmart_gui.domain.document import MoleculeDocument

JobProgram = Literal["gaussian", "orca"]
JobType = Literal["sp", "opt", "ts"]
JobAction = Literal["run", "sub"]


class JobPreviewRequest(BaseModel):
    document: MoleculeDocument
    program: JobProgram
    method: str = Field(min_length=1)
    basis: str = Field(min_length=1)
    jobtype: JobType = "opt"
    freq: bool = False
    title: str = "CHEMSMART GUI preview"


class JobPreviewResponse(BaseModel):
    program: JobProgram
    filename: str
    filetype: Literal["com", "inp"]
    content: str
    submitted: Literal[False] = False
    submission_blocked_reason: str = (
        "This test build prepares and previews jobs only. "
        "Quantum-chemistry jobs are not submitted."
    )


class JobConfigResponse(BaseModel):
    servers: list[str]
    gaussian_projects: list[str]
    orca_projects: list[str]


class JobCommandPreviewRequest(BaseModel):
    action: JobAction
    server: str = Field(min_length=1)
    program: JobProgram
    project: str = Field(min_length=1)
    filename: str = Field(min_length=1)
    charge: int
    multiplicity: int = Field(ge=1)
    jobtype: JobType


class JobCommandPreviewResponse(BaseModel):
    command: str
    submitted: Literal[False] = False
    submission_blocked_reason: str = (
        "This test build prepares and previews jobs only. "
        "Quantum-chemistry jobs are not submitted."
    )
