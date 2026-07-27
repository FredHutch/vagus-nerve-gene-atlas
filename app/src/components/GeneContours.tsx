import { useEffect, useMemo, useState } from 'react';
import * as THREE from 'three';
import { loadGeometry } from '../lib/glb';
import type { Gene } from '../lib/types';

interface Props {
  slotIdx: number;
  slotColor: string;
  gene: Gene;
  selectedLevel: number;
}

export default function GeneContours({ slotIdx, slotColor, gene, selectedLevel }: Props) {
  const activeLevel = useMemo(
    () => gene.levels.find((l) => l.level === selectedLevel) ?? null,
    [gene, selectedLevel],
  );

  const [geometry, setGeometry] = useState<THREE.BufferGeometry | null>(null);

  useEffect(() => {
    if (!activeLevel) { setGeometry(null); return; }
    let cancelled = false;
    loadGeometry(activeLevel.url).then((g) => {
      if (!cancelled) setGeometry(g);
    });
    return () => { cancelled = true; };
  }, [activeLevel]);

  // All levels of one gene share the slot's color (per request).
  const color    = useMemo(() => new THREE.Color(slotColor), [slotColor]);
  const emissive = useMemo(() => color.clone().multiplyScalar(0.15), [color]);

  if (!activeLevel || !geometry) return null;

  return (
    <mesh geometry={geometry} renderOrder={100 + slotIdx}>
      <meshStandardMaterial
        color={color}
        emissive={emissive}
        transparent
        opacity={0.55}
        depthTest={false}
        depthWrite={false}
        side={THREE.DoubleSide}
        roughness={0.6}
        metalness={0}
      />
    </mesh>
  );
}
