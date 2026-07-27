import { useMemo } from 'react';
import * as THREE from 'three';

interface Props {
  geometry: THREE.BufferGeometry;
}

/**
 * The vagus nerve reference rendered as an opaque solid surface mesh. Drawn with
 * default renderOrder (0); gene/difference contours use depthTest:false and a
 * high renderOrder so they always sit on top of this volume.
 */
export default function TemplateSurface({ geometry }: Props) {
  const color = useMemo(() => new THREE.Color(0xc8c8d0), []);
  return (
    <mesh geometry={geometry}>
      <meshStandardMaterial
        color={color}
        side={THREE.DoubleSide}
        roughness={0.85}
        metalness={0}
      />
    </mesh>
  );
}
