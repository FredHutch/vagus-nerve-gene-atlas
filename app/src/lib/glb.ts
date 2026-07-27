import * as THREE from 'three';
import { GLTFLoader } from 'three/examples/jsm/loaders/GLTFLoader.js';

// Shared loader + per-URL geometry cache so swapping meshes (gene contours,
// template surface, difference contours) is instant after the first fetch.
const loader = new GLTFLoader();
const geomCache = new Map<string, THREE.BufferGeometry>();
const inflight = new Map<string, Promise<THREE.BufferGeometry>>();

/** Load the first mesh geometry from a GLB, cached by URL. `url` is root-relative. */
export function loadGeometry(url: string): Promise<THREE.BufferGeometry> {
  const cached = geomCache.get(url);
  if (cached) return Promise.resolve(cached);
  const pending = inflight.get(url);
  if (pending) return pending;
  const p = loader.loadAsync(`/${url}`).then((gltf) => {
    let geom: THREE.BufferGeometry | null = null;
    gltf.scene.traverse((o) => {
      if (!geom && (o as THREE.Mesh).isMesh) geom = (o as THREE.Mesh).geometry as THREE.BufferGeometry;
    });
    if (!geom) throw new Error(`no mesh in ${url}`);
    (geom as THREE.BufferGeometry).computeVertexNormals();
    geomCache.set(url, geom);
    inflight.delete(url);
    return geom as THREE.BufferGeometry;
  });
  inflight.set(url, p);
  return p;
}
