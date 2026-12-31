import type {
  ApplyMoleculeEditRequest,
  BroadenedIrSpectrumRequest,
  BroadenedIrSpectrumResponse,
  MoleculeDocument,
  MoleculeExportPreviewRequest,
  MoleculeExportPreviewResponse,
  MoleculeExportWriteRequest,
  MoleculeExportWriteResponse,
  MoleculeEditResponse,
  MoleculeModeDisplacementRequest,
  MoleculeModeDisplacementResponse,
  MoleculeSourceStatusRequest,
  MoleculeSourceStatusResponse,
  MoleculeSourceWriteRequest,
  MoleculeSourceWriteResponse,
  OpenedDocument,
  OpenDocumentRequest,
  JobCommandPreviewRequest,
  JobCommandPreviewResponse,
  JobConfigResponse,
  JobPreviewRequest,
  JobPreviewResponse,
  ThermochemistryPreviewRequest,
  ThermochemistryPreviewResponse,
  DatabasePreviewRequest,
  DatabasePreviewResponse,
  IteratorPreviewResponse,
} from '../shared/types';

const ELECTRON_API_BASE_URL = 'http://127.0.0.1:8000';

export function resolveApiBaseUrl(
  locationLike: Pick<Location, 'protocol' | 'origin'> = window.location,
  desktopBaseUrl: string | undefined = window.chemsmartDesktop?.backendBaseUrl,
): string {
  if (import.meta.env.VITE_API_BASE_URL) {
    return import.meta.env.VITE_API_BASE_URL;
  }
  if (locationLike.protocol === 'http:' || locationLike.protocol === 'https:') {
    return locationLike.origin;
  }
  return desktopBaseUrl || ELECTRON_API_BASE_URL;
}

interface ErrorResponseBody {
  detail?: unknown;
}

async function readErrorDetail(response: Response): Promise<string | null> {
  const contentType = response.headers.get('Content-Type') ?? '';
  if (!contentType.includes('application/json')) {
    return null;
  }

  try {
    const body = (await response.json()) as ErrorResponseBody;
    return typeof body.detail === 'string' ? body.detail : null;
  } catch {
    return null;
  }
}

async function request<T>(path: string, init?: RequestInit): Promise<T> {
  const response = await fetch(`${resolveApiBaseUrl()}${path}`, {
    headers: { 'Content-Type': 'application/json' },
    ...init,
  });

  if (!response.ok) {
    const detail = await readErrorDetail(response);
    throw new Error(
      detail ?? `Request failed (${response.status}): ${response.statusText}`,
    );
  }

  return response.json() as Promise<T>;
}

export function healthCheck(): Promise<{ status: string }> {
  return request('/api/health');
}

export function openDocument(
  payload: OpenDocumentRequest,
): Promise<OpenedDocument> {
  return request('/api/documents/open', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function importDocument(file: File): Promise<OpenedDocument> {
  return request(
    `/api/documents/import?filename=${encodeURIComponent(file.name)}`,
    {
      method: 'POST',
      headers: { 'Content-Type': 'application/octet-stream' },
      body: file,
    },
  );
}

export function applyMoleculeEdit(
  payload: ApplyMoleculeEditRequest,
): Promise<MoleculeEditResponse> {
  return request('/api/documents/edit', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function generateMoleculeModeDisplacement(
  payload: MoleculeModeDisplacementRequest,
): Promise<MoleculeModeDisplacementResponse> {
  return request('/api/documents/mode-displacement', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function previewBroadenedIrSpectrum(
  payload: BroadenedIrSpectrumRequest,
): Promise<BroadenedIrSpectrumResponse> {
  return request('/api/documents/ir-spectrum-preview', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function previewMoleculeExport(
  payload: MoleculeExportPreviewRequest,
): Promise<MoleculeExportPreviewResponse> {
  return request('/api/documents/export-preview', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function writeMoleculeExport(
  payload: MoleculeExportWriteRequest,
): Promise<MoleculeExportWriteResponse> {
  return request('/api/documents/export', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function writeMoleculeSource(
  payload: MoleculeSourceWriteRequest,
): Promise<MoleculeSourceWriteResponse> {
  return request('/api/documents/source-write', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function checkMoleculeSourceStatus(
  payload: MoleculeSourceStatusRequest,
): Promise<MoleculeSourceStatusResponse> {
  return request('/api/documents/source-status', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function getDocument(documentId: string): Promise<OpenedDocument> {
  return request(`/api/documents/${encodeURIComponent(documentId)}`);
}

export function previewJob(
  payload: JobPreviewRequest,
): Promise<JobPreviewResponse> {
  return request('/api/jobs/preview', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function getJobConfig(): Promise<JobConfigResponse> {
  return request('/api/jobs/config');
}

export function previewJobCommand(
  payload: JobCommandPreviewRequest,
): Promise<JobCommandPreviewResponse> {
  return request('/api/jobs/command-preview', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function previewThermochemistry(
  payload: ThermochemistryPreviewRequest,
): Promise<ThermochemistryPreviewResponse> {
  return request('/api/modules/thermochemistry/preview', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function previewDatabase(
  payload: DatabasePreviewRequest,
): Promise<DatabasePreviewResponse> {
  return request('/api/modules/database/preview', {
    method: 'POST',
    body: JSON.stringify(payload),
  });
}

export function previewIterator(): Promise<IteratorPreviewResponse> {
  return request('/api/modules/iterator/preview', {
    method: 'POST',
    body: JSON.stringify({}),
  });
}
