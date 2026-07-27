import type { StageId } from '../lib/types';

interface Props {
  stage: StageId;
  stages: StageId[];
  onStageChange: (s: StageId) => void;
}

export default function Header({ stage, stages, onStageChange }: Props) {
  return (
    <header id="atlas-header">
      <div className="hdr-row">
        <h1 id="hdr-title">Vagus Nerve Gene Atlas</h1>
        <div className="hdr-spacer" />
        <div className="stage-segmented" role="tablist" aria-label="Developmental stage">
          {stages.map((s) => (
            <button
              key={s}
              role="tab"
              className={`stage-btn ${s === stage ? 'active' : ''}`}
              aria-selected={s === stage}
              onClick={() => onStageChange(s)}
            >
              {s.replace('dpf', ' dpf')}
            </button>
          ))}
        </div>
      </div>
      <p className="hdr-desc">
        This visualization allows users to explore the spatial expression patterns of genes in the developing zebrafish vagus nerve at 2 and 3 days post-fertilization (dpf).
        The gray channel is a reference template of the vagus nerve structure derived from the average of many individual samples. The colored regions represent the probabilistic expression
        domains of different genes. Users can toggle gene visibility, adjust which probability contour is displayed, and rotate the 3D view to examine
        the spatial relationships between gene expression patterns and the underlying nerve anatomy.
      </p>
    </header>
  );
}
