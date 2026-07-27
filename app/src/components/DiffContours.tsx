import { useEffect, useMemo, useState } from 'react';
import * as THREE from 'three';
import { loadGeometry } from '../lib/glb';
import type { DiffPair, DiffRegionToggles } from '../lib/types';

function ContourMesh({ url, color }: { url: string; color: string }) {
  const [geometry, setGeometry] = useState<THREE.BufferGeometry | null>(null);

  useEffect(() => {
    let cancelled = false;
    loadGeometry(url).then((g) => { if (!cancelled) setGeometry(g); });
    return () => { cancelled = true; };
  }, [url]);

  const col      = useMemo(() => new THREE.Color(color), [color]);
  const emissive = useMemo(() => col.clone().multiplyScalar(0.15), [col]);

  if (!geometry) return null;
  return (
    // depthTest:false + high renderOrder so it draws over the template volume.
    <mesh geometry={geometry} renderOrder={100}>
      <meshStandardMaterial
        color={col}
        emissive={emissive}
        transparent
        opacity={0.6}
        depthTest={false}
        depthWrite={false}
        side={THREE.DoubleSide}
        roughness={0.6}
        metalness={0}
      />
    </mesh>
  );
}

interface Props {
  pair: DiffPair;
  colorA: string;
  colorB: string;
  colorShared: string;
  /** Which regions are visible. */
  regions: DiffRegionToggles;
}

/** gene pairs three difference regions */
export default function DiffContours({ pair, colorA, colorB, colorShared, regions }: Props) {
  return (
    <>
      {regions.a && pair.a_url && <ContourMesh url={pair.a_url} color={colorA} />}
      {regions.b && pair.b_url && <ContourMesh url={pair.b_url} color={colorB} />}
      {regions.shared && pair.shared_url && (
        <ContourMesh url={pair.shared_url} color={colorShared} />
      )}
    </>
  );
}
