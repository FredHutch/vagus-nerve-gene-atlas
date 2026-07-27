import { Canvas, useThree } from '@react-three/fiber';
import { TrackballControls } from '@react-three/drei';
import { useEffect, useLayoutEffect, useRef } from 'react';
import * as THREE from 'three';
import TemplateSurface from './TemplateSurface';
import GeneContours from './GeneContours';
import { SLOT_COLORS } from '../lib/colors';
import type { Gene, SlotState, StageId, TemplateMeta } from '../lib/types';

/** One gene rendered in "show all" mode: its mesh, color, and chosen level. */
export interface ShowAllItem {
  gene: Gene;
  color: string;
  level: number;
}

// Makes sure volume start rotated correctly
export const DEFAULT_CAMERA_POS:    [number, number, number] = [95.58, -281.22, 112.98];
const DEFAULT_CAMERA_TARGET: [number, number, number] = [93.05,  37.50,  116.25];

export const DEFAULT_CAMERA_UP: [number, number, number] = [1, 0, 0];

interface ViewerProps {
  stage: StageId;
  template: { meta: TemplateMeta; geometry: THREE.BufferGeometry } | null;
  genes: Gene[];
  slots: SlotState[];
  showAll: boolean;
  showAllItems: ShowAllItem[];
  resetSignal: number;
}

export default function Viewer({ stage, template, genes, slots, showAll, showAllItems, resetSignal }: ViewerProps) {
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

      {showAll
        ? showAllItems.map((item, i) => (
            <GeneContours
              key={`all-${item.gene.gene}`}
              slotIdx={i}
              slotColor={item.color}
              gene={item.gene}
              selectedLevel={item.level}
            />
          ))
        : slots.map((slot, slotIdx) =>
            slot.geneIdx >= 0 && genes[slot.geneIdx] ? (
              <GeneContours
                key={`${slotIdx}-${slot.geneIdx}`}
                slotIdx={slotIdx}
                slotColor={SLOT_COLORS[slotIdx]}
                gene={genes[slot.geneIdx]}
                selectedLevel={slot.selectedLevel}
              />
            ) : null,
          )}
    </Canvas>
  );
}


export function CameraRig({ stage, resetSignal }: { stage: StageId; resetSignal: number }) {
  const { camera } = useThree();
  const controlsRef = useRef<any>(null);

  useLayoutEffect(() => {
    if (controlsRef.current) {
      controlsRef.current.target.set(...DEFAULT_CAMERA_TARGET);
    }
    camera.position.set(...DEFAULT_CAMERA_POS);
    camera.up.set(...DEFAULT_CAMERA_UP);
    camera.lookAt(...DEFAULT_CAMERA_TARGET);
    camera.updateProjectionMatrix();
    if (controlsRef.current) {
      controlsRef.current.update();
      controlsRef.current.handleResize?.();
    }
  }, [stage, resetSignal, camera]);

  useEffect(() => {
    const onKey = (down: boolean) => (e: KeyboardEvent) => {
      if (e.key !== 'Shift' || !controlsRef.current) return;
      controlsRef.current.mouseButtons = down
        ? { LEFT: THREE.MOUSE.PAN,    MIDDLE: THREE.MOUSE.DOLLY, RIGHT: THREE.MOUSE.PAN }
        : { LEFT: THREE.MOUSE.ROTATE, MIDDLE: THREE.MOUSE.DOLLY, RIGHT: THREE.MOUSE.PAN };
    };
    const onDown = onKey(true);
    const onUp   = onKey(false);
    window.addEventListener('keydown', onDown);
    window.addEventListener('keyup',   onUp);
    return () => {
      window.removeEventListener('keydown', onDown);
      window.removeEventListener('keyup',   onUp);
    };
  }, []);

  return (
    <TrackballControls
      ref={controlsRef}
      makeDefault
      target={DEFAULT_CAMERA_TARGET}
      rotateSpeed={2.5}
      zoomSpeed={1.2}
      panSpeed={1.0}
      dynamicDampingFactor={0.15}
      staticMoving={false}
    />
  );
}
