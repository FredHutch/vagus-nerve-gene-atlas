export interface LegendItem {
  label: string;
  color: string;
}

export default function Legend({ items }: { items: LegendItem[] }) {
  return (
    <div className="legend">
      {items.map((it) => (
        <div className="legend-row" key={it.label}>
          <span className="dot" style={{ background: it.color }} />
          <span className="legend-label">{it.label}</span>
        </div>
      ))}
    </div>
  );
}
