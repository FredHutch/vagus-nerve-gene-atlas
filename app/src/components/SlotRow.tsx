import type { Gene } from '../lib/types';

interface Props {
  slotIdx: number;
  color: string;
  selectedGeneIdx: number;
  genes: Gene[];
  onChange: (geneIdx: number) => void;
  disabled?: boolean;
}

export default function SlotRow({ slotIdx, color, selectedGeneIdx, genes, onChange, disabled }: Props) {
  const filled = selectedGeneIdx >= 0;
  return (
    <div className={`slot-row ${filled ? 'filled' : 'empty'}`} data-slot={slotIdx}>
      <span className="dot" style={{ background: color }} />
      <span className="slot-label">Gene {slotIdx + 1}</span>
      <select
        className="gene-select"
        aria-label={`Select gene ${slotIdx + 1}`}
        value={String(selectedGeneIdx)}
        disabled={disabled}
        onChange={(e) => onChange(parseInt(e.target.value, 10))}
      >
        <option value="-1">— none —</option>
        {genes.map((g, i) => (
          <option key={g.prefix} value={i}>{g.label}</option>
        ))}
      </select>
      <button
        className="clear-btn"
        title="Remove this gene"
        aria-label="Remove this gene"
        onClick={() => onChange(-1)}
        disabled={disabled}
        style={{ visibility: filled ? 'visible' : 'hidden' }}
      >
        ×
      </button>
    </div>
  );
}
