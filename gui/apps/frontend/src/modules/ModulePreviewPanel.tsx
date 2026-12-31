import { useState } from 'react';

import {
  previewDatabase,
  previewIterator,
  previewThermochemistry,
} from '../api/client';
import type { MoleculeDocument } from '../shared/types';

export type ModulePreviewKind =
  | 'thermochemistry'
  | 'database'
  | 'iterator';

interface ModulePreviewPanelProps {
  document: MoleculeDocument | null;
  kind: ModulePreviewKind;
}

export function ModulePreviewPanel({
  document,
  kind,
}: ModulePreviewPanelProps): JSX.Element {
  const [resultText, setResultText] = useState<string | null>(null);
  const [error, setError] = useState<string | null>(null);
  const [isRunning, setIsRunning] = useState(false);

  const runPreview = async (): Promise<void> => {
    if (kind !== 'iterator' && !document) {
      setError('Open a molecule before running this module preview.');
      return;
    }

    setIsRunning(true);
    setError(null);
    try {
      if (kind === 'thermochemistry' && document) {
        const response = await previewThermochemistry({ document });
        setResultText(
          [
            `Source: ${response.source}`,
            `Temperature: ${response.temperature_k} K`,
            `Electronic energy: ${response.electronic_energy_hartree} Eh`,
            `ZPE: ${response.zero_point_energy_j_per_mol} J/mol`,
            `Enthalpy: ${response.enthalpy_j_per_mol} J/mol`,
            `Gibbs free energy: ${response.gibbs_free_energy_j_per_mol} J/mol`,
            'No quantum-chemistry job was submitted.',
          ].join('\n'),
        );
        return;
      }

      if (kind === 'database' && document) {
        const response = await previewDatabase({ document });
        setResultText(
          [
            `Source: ${response.source}`,
            `Records: ${response.record_count}`,
            ...response.records.map(
              (record) =>
                `${record.record_id} · ${record.program} · ${record.method}`,
            ),
            'No quantum-chemistry job was submitted.',
          ].join('\n'),
        );
        return;
      }

      const response = await previewIterator();
      setResultText(response.content);
    } catch (previewError) {
      setResultText(null);
      setError(
        previewError instanceof Error
          ? previewError.message
          : 'Module preview failed.',
      );
    } finally {
      setIsRunning(false);
    }
  };

  const title =
    kind === 'thermochemistry'
      ? 'Thermochemistry Preview'
      : kind === 'database'
        ? 'Database Preview'
        : 'Iterator Preview';

  return (
    <section aria-labelledby="module-preview-heading" className="workbench-form">
      <h3 id="module-preview-heading">{title}</h3>
      <p>
        This preview uses CHEMSMART modules with synthetic data. It does not
        submit jobs or assemble real calculation outputs.
      </p>
      <button
        className="workbench-button"
        disabled={isRunning || (kind !== 'iterator' && !document)}
        onClick={() => {
          void runPreview();
        }}
        type="button"
      >
        {isRunning ? 'Running Preview...' : 'Run Module Preview'}
      </button>
      {error ? <p className="workbench-error">{error}</p> : null}
      {resultText ? (
        <textarea
          aria-label={`${title} result`}
          className="workbench-input"
          readOnly
          rows={12}
          value={resultText}
        />
      ) : null}
    </section>
  );
}
