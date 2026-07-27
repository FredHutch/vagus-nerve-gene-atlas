import * as THREE from 'three';
import type { AtlasIndex, TemplateMeta } from './types';
import { loadGeometry } from './glb';

const indexCache = { value: null as AtlasIndex | null };
const templateCache = new Map<string, { meta: TemplateMeta; geometry: THREE.BufferGeometry }>();

export async function loadIndex(): Promise<AtlasIndex> {
  if (indexCache.value) return indexCache.value;
  const r = await fetch('/atlas_data/index.json');
  if (!r.ok) throw new Error(`failed to load atlas index (${r.status})`);
  indexCache.value = (await r.json()) as AtlasIndex;
  return indexCache.value;
}

/** Load a stage template as a solid surface mesh geometry (+ its metadata). */
export async function loadTemplate(url: string): Promise<{ meta: TemplateMeta; geometry: THREE.BufferGeometry }> {
  const cached = templateCache.get(url);
  if (cached) return cached;
  const meta = (await fetch(`/${url}`).then((r) => r.json())) as TemplateMeta;
  const geometry = await loadGeometry(meta.mesh);
  const entry = { meta, geometry };
  templateCache.set(url, entry);
  return entry;
}
