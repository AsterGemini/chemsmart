from typing import Literal

from pydantic import BaseModel, Field

from chemsmart_gui.domain.document import MoleculeDocument

JobProgram = Literal["gaussian", "orca"]
JobType = Literal["sp", "opt", "ts"]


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
