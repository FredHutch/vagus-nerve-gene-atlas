import { useCallback, useEffect, useMemo, useState } from 'react';
import Header from './components/Header';
import ControlPanel from './components/ControlPanel';
import Viewer, { type ShowAllItem } from './components/Viewer';
import DiffViewer from './components/DiffViewer';
import DiffControlPanel from './components/DiffControlPanel';
import Writeup from './components/Writeup';
import { geneColor } from './lib/colors';
import { loadIndex, loadTemplate } from './lib/atlasData';
import type { AtlasIndex, DiffRegionToggles, Gene, SlotState, StageId } from './lib/types';

const N_SLOTS = 3;
const emptySlot = (): SlotState => ({ geneIdx: -1, geneName: '', selectedLevel: NaN });

function defaultLevel(levels: { level: number }[]): number {
  if (levels.length === 0) return NaN;
  const sorted = [...levels].sort((a, b) => a.level - b.level);
  const half = sorted.find((l) => l.level === 0.5);
  return (half ?? sorted[Math.floor(sorted.length / 2)]).level;
}
const defaultLevelFor = (gene: Gene): number => defaultLevel(gene.levels);

function remapSlot(slot: SlotState, newGenes: Gene[]): SlotState {
  if (!slot.geneName) return emptySlot();
  const idx = newGenes.findIndex((g) => g.gene === slot.geneName);
  if (idx < 0) return emptySlot();
  const gene = newGenes[idx];
  // Keep the same threshold if it exists in the new stage's level set
  const sameLevel = gene.levels.some((l) => l.level === slot.selectedLevel);
  return {
    geneIdx: idx,
    geneName: gene.gene,
    selectedLevel: sameLevel ? slot.selectedLevel : defaultLevelFor(gene),
  };
}

export default function App() {
  const [index, setIndex]   = useState<AtlasIndex | null>(null);
  const [stage, setStage]   = useState<StageId | null>(null);
  const [template, setTemplate] = useState<Awaited<ReturnType<typeof loadTemplate>> | null>(null);
  const [slots, setSlots]   = useState<SlotState[]>(() => Array.from({ length: N_SLOTS }, emptySlot));
  const [showAll, setShowAll] = useState(false);
  const [diffPairIdx, setDiffPairIdx] = useState(0);
  const [diffRegions, setDiffRegions] = useState<DiffRegionToggles>({ a: true, b: true, shared: true });
  const [resetSignal, setResetSignal] = useState(0);
  const [diffResetSignal, setDiffResetSignal] = useState(0);
  const [error, setError]   = useState<string | null>(null);

  // ── boot: load atlas index, pick default stage ──
  useEffect(() => {
    loadIndex()
      .then((idx) => { setIndex(idx); setStage(idx.default); })
      .catch((e) => setError(String(e)));
  }, []);

  // ── load template + remap (or auto-pick) gene slots whenever stage changes ──
  useEffect(() => {
    if (!index || !stage) return;
    let cancelled = false;
    setTemplate(null);

    const newGenes = index.stages[stage].genes;
    setSlots((prev) => {
      const anyFilled = prev.some((s) => s.geneName);
      if (anyFilled) {
        return prev.map((s) => remapSlot(s, newGenes));
      }
      // auto-fill slot 1 with the first available gene.
      return prev.map((_, i) => {
        if (i !== 0 || newGenes.length === 0) return emptySlot();
        const g = newGenes[0];
        return { geneIdx: 0, geneName: g.gene, selectedLevel: defaultLevelFor(g) };
      });
    });

    const newDiffs = index.stages[stage].diffs;
    setDiffPairIdx((idx) => (newDiffs.length ? Math.min(Math.max(idx, 0), newDiffs.length - 1) : -1));

    loadTemplate(index.stages[stage].template_url)
      .then((t) => { if (!cancelled) setTemplate(t); })
      .catch((e) => setError(String(e)));
    return () => { cancelled = true; };
  }, [index, stage]);

  const stages = useMemo(() => (index ? Object.keys(index.stages) as StageId[] : []), [index]);
  const genes  = useMemo(() => (stage && index ? index.stages[stage].genes : []), [index, stage]);
  const diffs  = useMemo(() => (stage && index ? index.stages[stage].diffs : []), [index, stage]);

  const showAllItems = useMemo<ShowAllItem[]>(
    () => genes.map((g, i) => ({ gene: g, color: geneColor(i), level: defaultLevelFor(g) })),
    [genes],
  );

  const setSlotGene = useCallback((slotIdx: number, geneIdx: number) => {
    setSlots((prev) => prev.map((s, i) => {
      if (i !== slotIdx) return s;
      if (geneIdx < 0) return emptySlot();
      const g = genes[geneIdx];
      return { geneIdx, geneName: g.gene, selectedLevel: defaultLevelFor(g) };
    }));
  }, [genes]);

  const setLevel = useCallback((slotIdx: number, level: number) => {
    setSlots((prev) => prev.map((s, i) => (i === slotIdx ? { ...s, selectedLevel: level } : s)));
  }, []);

  const toggleDiffRegion = useCallback((region: keyof DiffRegionToggles, on: boolean) => {
    setDiffRegions((prev) => ({ ...prev, [region]: on }));
  }, []);

  const diffPair = diffPairIdx >= 0 ? diffs[diffPairIdx] ?? null : null;

  if (error)  return <div className="boot-error">Failed to load atlas data: {error}</div>;
  if (!index || !stage) return <div className="boot-error">Loading atlas index…</div>;

  return (
    <>
      <Header stage={stage} stages={stages} onStageChange={setStage} />

      <div id="viewer-wrap">
        <Viewer
          stage={stage}
          template={template}
          genes={genes}
          slots={slots}
          showAll={showAll}
          showAllItems={showAllItems}
          resetSignal={resetSignal}
        />

        <ControlPanel
          stage={stage}
          genes={genes}
          slots={slots}
          showAll={showAll}
          onSlotChange={setSlotGene}
          onLevelChange={setLevel}
          onToggleShowAll={setShowAll}
        />

        <button
          className="snap-btn"
          title="Reset camera"
          onClick={() => setResetSignal((n) => n + 1)}
        >
          ⇱ Reset view
        </button>

        <div id="hints">
          <span><kbd>drag</kbd> rotate</span>
          <span><kbd>right-click</kbd> + <kbd>drag</kbd> pan</span>
          <span><kbd>scroll</kbd> zoom</span>
        </div>
      </div>

      <h2 className="window-title">Difference contours</h2>

      <div id="viewer-wrap">
        <DiffViewer
          stage={stage}
          template={template}
          pair={diffPair}
          regions={diffRegions}
          resetSignal={diffResetSignal}
        />

        <DiffControlPanel
          pairs={diffs}
          selectedPairIdx={diffPairIdx}
          regions={diffRegions}
          onPairChange={setDiffPairIdx}
          onToggleRegion={toggleDiffRegion}
        />

        <button
          className="snap-btn"
          title="Reset camera"
          onClick={() => setDiffResetSignal((n) => n + 1)}
        >
          ⇱ Reset view
        </button>

        <div id="hints">
          <span><kbd>drag</kbd> rotate</span>
          <span><kbd>right-click</kbd> + <kbd>drag</kbd> pan</span>
          <span><kbd>scroll</kbd> zoom</span>
        </div>
      </div>

      <Writeup />
    </>
  );
}
