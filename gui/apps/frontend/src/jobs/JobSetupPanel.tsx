import { useEffect, useState } from 'react';

import { getJobConfig, previewJobCommand } from '../api/client';
import type {
  JobAction,
  JobCommandPreviewResponse,
  JobConfigResponse,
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
  const [selectedProgram, setSelectedProgram] = useState<JobProgram>(program);
  const [action, setAction] = useState<JobAction>(
    program === 'gaussian' ? 'sub' : 'run',
  );
  const [server, setServer] = useState('');
  const [project, setProject] = useState('');
  const [filename, setFilename] = useState(
    document?.source?.filename ?? 'molecule.xyz',
  );
  const [charge, setCharge] = useState(document?.charge ?? 0);
  const [multiplicity, setMultiplicity] = useState(document?.multiplicity ?? 1);
  const [jobtype, setJobtype] = useState<JobType>('opt');
  const [config, setConfig] = useState<JobConfigResponse | null>(null);
  const [preview, setPreview] = useState<JobCommandPreviewResponse | null>(
    null,
  );
  const [error, setError] = useState<string | null>(null);
  const [isPreviewing, setIsPreviewing] = useState(false);

  useEffect(() => {
    let cancelled = false;
    getJobConfig()
      .then((response) => {
        if (cancelled) {
          return;
        }
        setConfig(response);
        setServer((current) => current || response.servers[0] || '');
      })
      .catch((configError: unknown) => {
        if (!cancelled) {
          setError(
            configError instanceof Error
              ? configError.message
              : 'Could not list CHEMSMART server and project names.',
          );
        }
      });
    return () => {
      cancelled = true;
    };
  }, []);

  const projects =
    selectedProgram === 'gaussian'
      ? (config?.gaussian_projects ?? [])
      : (config?.orca_projects ?? []);

  useEffect(() => {
    setProject((current) =>
      projects.includes(current) ? current : (projects[0] ?? ''),
    );
  }, [projects]);

  const availableActions: JobAction[] =
    selectedProgram === 'gaussian' ? ['sub'] : ['run', 'sub'];

  useEffect(() => {
    if (selectedProgram === 'gaussian' && action !== 'sub') {
      setAction('sub');
    }
  }, [action, selectedProgram]);

  const previewCommand = async (): Promise<void> => {
    setIsPreviewing(true);
    setError(null);
    try {
      const response = await previewJobCommand({
        action,
        server,
        program: selectedProgram,
        project,
        filename,
        charge,
        multiplicity,
        jobtype,
      });
      setPreview(response);
    } catch (previewError) {
      setPreview(null);
      setError(
        previewError instanceof Error
          ? previewError.message
          : 'CLI command preview failed.',
      );
    } finally {
      setIsPreviewing(false);
    }
  };

  return (
    <section aria-labelledby="job-setup-heading" className="workbench-form">
      <h3 id="job-setup-heading">CHEMSMART Job Setup</h3>
      <p>
        Choose the CLI action, server, program, and project. This test build
        previews the command only and does not submit jobs.
      </p>
      <label className="workbench-field">
        <span className="workbench-field-label">Action</span>
        <select
          aria-label="Action"
          className="workbench-input"
          onChange={(event) =>
            setAction(event.currentTarget.value as JobAction)
          }
          value={action}
        >
          {availableActions.map((name) => (
            <option key={name} value={name}>
              {name}
            </option>
          ))}
        </select>
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Server</span>
        <select
          aria-label="Server"
          className="workbench-input"
          disabled={!config || config.servers.length === 0}
          onChange={(event) => setServer(event.currentTarget.value)}
          value={server}
        >
          {config?.servers.length ? (
            config.servers.map((name) => (
              <option key={name} value={name}>
                {name}
              </option>
            ))
          ) : (
            <option value="">No server names found</option>
          )}
        </select>
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Program</span>
        <select
          aria-label="Program"
          className="workbench-input"
          onChange={(event) =>
            setSelectedProgram(event.currentTarget.value as JobProgram)
          }
          value={selectedProgram}
        >
          <option value="gaussian">Gaussian</option>
          <option value="orca">ORCA</option>
        </select>
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Project</span>
        <select
          aria-label="Project"
          className="workbench-input"
          disabled={projects.length === 0}
          onChange={(event) => setProject(event.currentTarget.value)}
          value={project}
        >
          {projects.length ? (
            projects.map((name) => (
              <option key={name} value={name}>
                {name}
              </option>
            ))
          ) : (
            <option value="">No project names found</option>
          )}
        </select>
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Filename</span>
        <input
          aria-label="Filename"
          className="workbench-input"
          onChange={(event) => setFilename(event.currentTarget.value)}
          value={filename}
        />
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Charge</span>
        <input
          aria-label="Charge"
          className="workbench-input"
          onChange={(event) => setCharge(Number(event.currentTarget.value))}
          type="number"
          value={charge}
        />
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Multiplicity</span>
        <input
          aria-label="Multiplicity"
          className="workbench-input"
          min={1}
          onChange={(event) =>
            setMultiplicity(Number(event.currentTarget.value))
          }
          type="number"
          value={multiplicity}
        />
      </label>
      <label className="workbench-field">
        <span className="workbench-field-label">Job type</span>
        <select
          aria-label="Job type"
          className="workbench-input"
          onChange={(event) => setJobtype(event.currentTarget.value as JobType)}
          value={jobtype}
        >
          <option value="sp">sp</option>
          <option value="opt">opt</option>
          <option value="ts">ts</option>
        </select>
      </label>
      <div className="workbench-button-row">
        <button
          className="workbench-button"
          disabled={!server || !project || !filename || isPreviewing}
          onClick={() => {
            void previewCommand();
          }}
          type="button"
        >
          {isPreviewing ? 'Preparing Preview...' : 'Preview CLI Command'}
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
            Command preview only. Submission blocked.
          </p>
          <textarea
            aria-label="CLI command preview"
            className="workbench-input"
            readOnly
            rows={3}
            value={preview.command}
          />
        </>
      ) : null}
    </section>
  );
}
