import SlotRow from './SlotRow';
import { ThresholdSlider } from './LevelSliders';
import Legend from './Legend';
import { SLOT_COLORS, geneColor } from '../lib/colors';
import type { Gene, SlotState, StageId } from '../lib/types';

interface Props {
  stage: StageId;
  genes: Gene[];
  slots: SlotState[];
  showAll: boolean;
  onSlotChange: (slotIdx: number, geneIdx: number) => void;
  onLevelChange: (slotIdx: number, level: number) => void;
  onToggleShowAll: (next: boolean) => void;
}

export default function ControlPanel({
  genes, slots, showAll,
  onSlotChange, onLevelChange, onToggleShowAll,
}: Props) {
  const anyFilled = slots.some((s) => s.geneIdx >= 0);

  return (
    <aside className="control-panel" aria-label="Visualization controls">
      <section>
        <button
          className={`show-all-btn ${showAll ? 'active' : ''}`}
          aria-pressed={showAll}
          onClick={() => onToggleShowAll(!showAll)}
        >
          {showAll ? '● Showing all genes' : 'Show all genes'}
        </button>
      </section>

      {showAll && (
        <section>
          <h3 className="section-title">Legend</h3>
          <Legend items={genes.map((g, i) => ({ label: g.label, color: geneColor(i) }))} />
        </section>
      )}

      <section className={showAll ? 'locked' : undefined} aria-disabled={showAll}>
        <h3 className="section-title">Genes (up to 3)</h3>
        {slots.map((slot, i) => (
          <SlotRow
            key={i}
            slotIdx={i}
            color={SLOT_COLORS[i]}
            selectedGeneIdx={slot.geneIdx}
            genes={genes}
            onChange={(geneIdx) => onSlotChange(i, geneIdx)}
            disabled={showAll}
          />
        ))}
      </section>

      {anyFilled && (
        <section className={showAll ? 'locked' : undefined} aria-disabled={showAll}>
          <h3 className="section-title">Probability threshold</h3>
          {slots.map((slot, i) =>
            slot.geneIdx >= 0 && genes[slot.geneIdx] ? (
              <ThresholdSlider
                key={i}
                id={`slot-panel-${i}`}
                label={genes[slot.geneIdx].label}
                color={SLOT_COLORS[i]}
                levels={genes[slot.geneIdx].levels}
                selectedLevel={slot.selectedLevel}
                onSelectLevel={(level) => onLevelChange(i, level)}
                disabled={showAll}
              />
            ) : null,
          )}
        </section>
      )}
    </aside>
  );
}
