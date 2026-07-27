import { useMemo } from 'react';

/* ───────── Single-axis slider used for template opacity ───────── */
interface SliderRowProps {
  label: string;
  value: number;
  min?: number;
  max?: number;
  step?: number;
  onChange: (v: number) => void;
  color?: string;
  formatValue?: (v: number) => string;
  ariaLabel?: string;
}

export function SliderRow({
  label, value, min = 0, max = 1, step = 0.01,
  onChange, color, formatValue, ariaLabel,
}: SliderRowProps) {
  return (
    <div className="slider-row">
      {color && <span className="dot" style={{ background: color }} />}
      <span className="name" style={color ? { color } : undefined}>{label}</span>
      <input
        type="range"
        min={min} max={max} step={step}
        value={value}
        aria-label={ariaLabel ?? label}
        style={color ? { accentColor: color } : undefined}
        onChange={(e) => onChange(parseFloat(e.target.value))}
      />
      <span className="val">
        {formatValue ? formatValue(value) : value.toFixed(2)}
      </span>
    </div>
  );
}

/* ───────── Discrete threshold slider (single contour at a time) ─────────
 * Generic over any level list ({ level }) so it serves both the per-gene
 * probability picker and the difference-pair picker. */
interface ThresholdSliderProps {
  id?: string;
  label: string;
  color: string;
  levels: { level: number }[];
  selectedLevel: number;
  onSelectLevel: (level: number) => void;
  disabled?: boolean;
}

export function ThresholdSlider({
  id, label, color, levels, selectedLevel, onSelectLevel, disabled,
}: ThresholdSliderProps) {
  const sortedLevels = useMemo(
    () => [...levels].sort((a, b) => a.level - b.level),
    [levels],
  );

  const selectedIdx = useMemo(() => {
    const i = sortedLevels.findIndex((l) => l.level === selectedLevel);
    return i >= 0 ? i : Math.floor(sortedLevels.length / 2);
  }, [sortedLevels, selectedLevel]);

  const activeLevel = sortedLevels[selectedIdx];

  if (sortedLevels.length === 0) {
    return (
      <div className="contour-group" id={id}>
        <div className="group-header">
          <span className="dot" style={{ background: color }} />
          <span style={{ color }}>{label}</span>
          <span className="empty-note">no contours</span>
        </div>
      </div>
    );
  }

  return (
    <div className="contour-group" id={id}>
      <div className="group-header">
        <span className="dot" style={{ background: color }} />
        <span style={{ color }}>{label}</span>
        <span className="threshold-readout" style={{ color }}>
          P ≥ {activeLevel.level.toFixed(2)}
        </span>
      </div>
      <div className="threshold-slider">
        <input
          type="range"
          min={0}
          max={sortedLevels.length - 1}
          step={1}
          value={selectedIdx}
          disabled={disabled}
          aria-label={`${label} probability threshold`}
          style={{ accentColor: color }}
          onChange={(e) => {
            const idx = parseInt(e.target.value, 10);
            onSelectLevel(sortedLevels[idx].level);
          }}
        />
        <div className="threshold-ticks" aria-hidden="true">
          {sortedLevels.map((l, i) => (
            <span
              key={l.level}
              className={`tick ${i === selectedIdx ? 'active' : ''}`}
              title={`P ≥ ${l.level.toFixed(2)}`}
            >
              {l.level.toFixed(1)}
            </span>
          ))}
        </div>
      </div>
    </div>
  );
}
