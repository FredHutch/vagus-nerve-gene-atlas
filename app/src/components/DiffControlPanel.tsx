import { DIFF_A_COLOR, DIFF_B_COLOR, DIFF_SHARED_COLOR } from '../lib/colors';
import type { DiffPair, DiffRegionToggles } from '../lib/types';

interface Props {
  pairs: DiffPair[];
  selectedPairIdx: number;
  regions: DiffRegionToggles;
  onPairChange: (idx: number) => void;
  onToggleRegion: (region: keyof DiffRegionToggles, on: boolean) => void;
}

function RegionToggle({
  label, color, checked, available, onChange,
}: {
  label: string;
  color: string;
  checked: boolean;
  available: boolean;
  onChange: (on: boolean) => void;
}) {
  return (
    <label className={`region-toggle ${available ? '' : 'unavailable'}`}>
      <input
        type="checkbox"
        checked={checked && available}
        disabled={!available}
        style={{ accentColor: color }}
        onChange={(e) => onChange(e.target.checked)}
      />
      <span className="dot" style={{ background: color }} />
      <span className="region-label">{label}</span>
      {!available && <span className="empty-note">none</span>}
    </label>
  );
}

export default function DiffControlPanel({
  pairs, selectedPairIdx, regions, onPairChange, onToggleRegion,
}: Props) {
  const pair = pairs[selectedPairIdx];

  return (
    <aside className="control-panel" aria-label="Difference controls">
      <section>
        <h3 className="section-title">Difference pair</h3>
        <div className="slot-row filled">
          <select
            className="gene-select"
            aria-label="Select gene pair"
            value={String(selectedPairIdx)}
            onChange={(e) => onPairChange(parseInt(e.target.value, 10))}
          >
            {pairs.map((p, i) => (
              <option key={p.label} value={i}>{p.label}</option>
            ))}
          </select>
        </div>
      </section>

      {pair && (
        <section>
          <h3 className="section-title">Regions</h3>
          <div className="region-toggles">
            <RegionToggle
              label={`${pair.a} majority`}
              color={DIFF_A_COLOR}
              checked={regions.a}
              available={!!pair.a_url}
              onChange={(on) => onToggleRegion('a', on)}
            />
            <RegionToggle
              label={`${pair.b} majority`}
              color={DIFF_B_COLOR}
              checked={regions.b}
              available={!!pair.b_url}
              onChange={(on) => onToggleRegion('b', on)}
            />
            <RegionToggle
              label="shared"
              color={DIFF_SHARED_COLOR}
              checked={regions.shared}
              available={!!pair.shared_url}
              onChange={(on) => onToggleRegion('shared', on)}
            />
          </div>
        </section>
      )}
    </aside>
  );
}
