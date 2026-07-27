export type StageId = '2dpf' | '3dpf';

export interface LevelEntry {
  level: number;
  url: string;
  opacity: number;
  n_verts: number;
}

export interface Gene {
  gene: string;
  prefix: string;
  label: string;
  levels: LevelEntry[];
}

/** A pair of genes whose difference contours can be displayed at one probability
 *  threshold (`level`), as three independently-toggled region meshes:
 *  `a_url` = A-only (A≥p, B<p), `b_url` = B-only (B≥p, A<p), `shared_url` = overlap
 *  (A≥p, B≥p). A region URL is absent when that region is empty for the pair. */
export interface DiffPair {
  a: string;
  b: string;
  label: string;
  level: number;
  a_url?: string;
  b_url?: string;
  shared_url?: string;
}

/** Which of the three difference regions are currently visible. */
export interface DiffRegionToggles {
  a: boolean;
  b: boolean;
  shared: boolean;
}

export interface StageData {
  template_url: string;
  genes: Gene[];
  diffs: DiffPair[];
}

export interface AtlasIndex {
  default: StageId;
  stages: Record<StageId, StageData>;
}

export interface TemplateMeta {
  stage: StageId;
  count: number;
  pos_offset: number;
  pos_bytes: number;
  int_offset: number;
  int_bytes: number;
  bin: string;
  /** Root-relative URL of the solid surface mesh GLB for this stage's template. */
  mesh: string;
  spacing_um: { x: number; y: number; z: number };
  dims: { x: number; y: number; z: number };
  bbox: { min: [number, number, number]; max: [number, number, number] };
  center: [number, number, number];
  size: [number, number, number];
}

export interface SlotState {
  /** Index into the CURRENT stage's gene list. -1 = empty. */
  geneIdx: number;
  /** Gene name (e.g. "hoxa5a"). Empty string when slot is empty. Used to
   *  preserve the selection when switching between stages. */
  geneName: string;
  /**
   * The chosen probability threshold (e.g. 0.5). The viewer renders just the
   * single contour mesh whose level matches. NaN when no gene is selected.
   */
  selectedLevel: number;
}
