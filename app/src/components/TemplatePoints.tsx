import { useEffect, useMemo } from 'react';
import * as THREE from 'three';
import type { TemplateMeta } from '../lib/types';

const VS = /* glsl */ `
attribute float intensity;
varying float vI;
uniform float uSize;
void main() {
  vI = intensity;
  gl_PointSize = uSize;
  gl_Position = projectionMatrix * modelViewMatrix * vec4(position, 1.0);
}`;

const FS = /* glsl */ `
varying float vI;
uniform float uOpacity;
uniform vec3 uColor;
void main() {
  gl_FragColor = vec4(uColor, vI * uOpacity);
}`;

interface Props {
  meta: TemplateMeta;
  buffer: ArrayBuffer;
  opacity: number;
}

export default function TemplatePoints({ meta, buffer, opacity }: Props) {
  const geometry = useMemo(() => {
    const positions = new Float32Array(buffer, meta.pos_offset, meta.pos_bytes / 4);
    const intensityU8 = new Uint8Array(buffer, meta.int_offset, meta.int_bytes);
    const intensity = new Float32Array(intensityU8.length);
    for (let i = 0; i < intensityU8.length; i++) intensity[i] = intensityU8[i] / 255;

    const g = new THREE.BufferGeometry();
    g.setAttribute('position',  new THREE.BufferAttribute(positions, 3));
    g.setAttribute('intensity', new THREE.BufferAttribute(intensity, 1));
    return g;
  }, [buffer, meta]);

  useEffect(() => () => { geometry.dispose(); }, [geometry]);

  const uniforms = useMemo(() => ({
    uOpacity: { value: opacity },
    uColor:   { value: new THREE.Color(0xc8c8d0) },
    uSize:    { value: 1.4 },
  }), []);

  useEffect(() => { uniforms.uOpacity.value = opacity; }, [opacity, uniforms]);

  return (
    <points geometry={geometry}>
      <shaderMaterial
        vertexShader={VS}
        fragmentShader={FS}
        transparent
        depthWrite={false}
        uniforms={uniforms}
      />
    </points>
  );
}
