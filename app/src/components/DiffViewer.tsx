import { Canvas } from '@react-three/fiber';
import * as THREE from 'three';
import TemplateSurface from './TemplateSurface';
import DiffContours from './DiffContours';
import { CameraRig, DEFAULT_CAMERA_POS, DEFAULT_CAMERA_UP } from './Viewer';
import { DIFF_A_COLOR, DIFF_B_COLOR, DIFF_SHARED_COLOR } from '../lib/colors';
import type { DiffPair, DiffRegionToggles, StageId, TemplateMeta } from '../lib/types';

interface DiffViewerProps {
  stage: StageId;
  template: { meta: TemplateMeta; geometry: THREE.BufferGeometry } | null;
  pair: DiffPair | null;
  regions: DiffRegionToggles;
  resetSignal: number;
}

export default function DiffViewer({ stage, template, pair, regions, resetSignal }: DiffViewerProps) {
  return (
    <Canvas
      gl={{ antialias: true }}
      camera={{ fov: 45, near: 0.1, far: 5000, position: DEFAULT_CAMERA_POS, up: DEFAULT_CAMERA_UP }}
      style={{ position: 'absolute', inset: 0, background: '#000' }}
    >
      <ambientLight intensity={0.5} />
      <directionalLight position={[1, 1, 1]} intensity={0.8} />

      <CameraRig stage={stage} resetSignal={resetSignal} />

      {template && <TemplateSurface geometry={template.geometry} />}

      {pair && (
        <DiffContours
          pair={pair}
          colorA={DIFF_A_COLOR}
          colorB={DIFF_B_COLOR}
          colorShared={DIFF_SHARED_COLOR}
          regions={regions}
        />
      )}
    </Canvas>
  );
}
