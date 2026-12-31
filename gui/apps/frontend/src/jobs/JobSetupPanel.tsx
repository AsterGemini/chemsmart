import { useState } from 'react';

import { previewJob } from '../api/client';
import { downloadTextFile } from '../shared/download';
import type {
  JobPreviewResponse,
  JobProgram,
  JobType,
  MoleculeDocument,
} from '../shared/types';

interface JobSetupPanelProps {
  document: MoleculeDocument | null;
  program: JobProgram;
}

export function JobSetupPanel({
  document,
  program,
}: JobSetupPanelProps): JSX.Element {
  const [method, setMethod] = useState('b3lyp');
  const [basis, setBasis] = useState(program === 'orca' ? 'def2-SVP' : '6-31g');
  const [jobtype, setJobtype] = useState<JobType>('opt');
  const [freq, setFreq] = useState(true);
  const [preview, setPreview] = useState<JobPreviewResponse | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [isPreviewing, setIsPreviewing] = useState(false);

  const previewCurrentJob = async (): Promise<void> => {
    if (!document) {
      setError('Open a molecule before preparing a job.');
      return;
    }

    setIsPreviewing(true);
    setError(null);
    try {
      const response = await previewJob({
        document,
        program,
        method,
        basis,
        jobtype,
        freq,
        title: `${program} preview`,
      });
      setPreview(response);
    } catch (previewError) {
      setPreview(null);
      setError(
        previewError instanceof Error
          ? previewError.message
          : 'Job preview failed.',
      );
    } finally {
      setIsPreviewing(false);
    }
  };

  return (
    <section aria-labelledby="job-setup-heading" className="workbench-form">
      <h3 id="job-setup-heading">
        {program === 'gaussian' ? 'Gaussian' : 'ORCA'} Job Setup
      </h3>
      <p>
        Prepare a CHEMSMART input preview from the current molecule. This test
        build does not submit quantum-chemistry jobs.
      </p>
      <label className="workbench-field">
        <span className="workbench-field-label">Method</span>
        <input
          className="workbench-input"
          onChange={(event) => setMethod(event.currentTarget.value)}
          value={method}
        />
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Basis</span>
        <input
          className="workbench-input"
          onChange={(event) => setBasis(event.currentTarget.value)}
          value={basis}
        />
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Job type</span>
        <select
          className="workbench-input"
          onChange={(event) => setJobtype(event.currentTarget.value as JobType)}
          value={jobtype}
        >
          <option value="sp">Single point</option>
          <option value="opt">Optimization</option>
          <option value="ts">Transition state</option>
        </select>
      </label>
      <label className="workbench-inline-control">
        <input
          checked={freq}
          onChange={(event) => setFreq(event.currentTarget.checked)}
          type="checkbox"
        />
        Include frequencies
      </label>
      <div className="workbench-button-row">
        <button
          className="workbench-button"
          disabled={!document || isPreviewing}
          onClick={() => {
            void previewCurrentJob();
          }}
          type="button"
        >
          {isPreviewing ? 'Preparing Preview...' : 'Preview Job Input'}
        </button>
        <button className="workbench-button" disabled type="button">
          Submit Job
        </button>
      </div>
      <p className="workbench-placeholder">
        Submit Job stays disabled. Jobs are prepared and previewed only.
      </p>
      {error ? <p className="workbench-error">{error}</p> : null}
      {preview ? (
        <>
          <p className="workbench-status-line">
            Previewed {preview.filename}. Submission blocked.
          </p>
          <textarea
            aria-label="Job input preview"
            className="workbench-input"
            readOnly
            rows={12}
            value={preview.content}
          />
          <button
            className="workbench-button"
            onClick={() => {
              downloadTextFile(
                preview.filename,
                preview.content,
                'text/plain;charset=utf-8',
              );
            }}
            type="button"
          >
            Download Input Preview
          </button>
        </>
      ) : null}
    </section>
  );
}
