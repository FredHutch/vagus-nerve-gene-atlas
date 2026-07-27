"""Preprocess the Vagus Nerve Gene Atlas data for the web viewer.

The interactive viewer is the React/Vite app under app/; this script only
produces the data files it consumes (see app/vite.config.ts).

Reads:
  data/2dpf_template.tiff          — registered reference volume (4-channel TIF)
  data/<gene>_2dpf/web/*.glb       — per-gene probability-contour meshes (already
                                     web-ready isosurface GLBs)
  public/atlas_data/diffs/...      — precomputed difference-region GLBs (cataloged)

Writes:
  public/atlas_data/template_2dpf.{bin,glb,json} — backdrop point cloud + surface
  public/atlas_data/<gene>_2dpf/level_*.glb       — copies of the gene meshes
  public/atlas_data/index.json                    — gene + diff catalog
"""
import json
import os
import re
import shutil
import struct

import numpy as np
import tifffile
from scipy import ndimage
from skimage import measure

# ── Paths ────────────────────────────────────────────────────────────────────
REPO       = os.path.dirname(os.path.abspath(__file__))
DATA_SRC   = os.path.join(REPO, 'data')
PUBLIC     = os.path.join(REPO, 'public')
ATLAS_DIR  = os.path.join(PUBLIC, 'atlas_data')
ATLAS_URL  = 'atlas_data'  # url prefix the app fetches data under

# ── Config ───────────────────────────────────────────────────────────────────
STAGES             = ['2dpf', '3dpf']
DEFAULT_STAGE      = '2dpf'
TEMPLATE_CHANNEL   = 0          # GFP / vagus reference channel
TEMPLATE_THRESHOLD = 25
TEMPLATE_MAX_PTS   = 700_000    # downsample cap, keeps each .bin around 11 MB

# Per-level default opacity hint written into index.json; the app may override.
LEVEL_OPACITY = {round(p, 2): 0.85 for p in [i / 10 for i in range(1, 10)]}

# ── Minimal binary glTF (GLB) writer ─────────────────────────────────────────
def write_glb(path, verts, faces):
    """Write an indexed triangle mesh as a self-contained binary glTF.

    No external GLB library required: one buffer holding float32 POSITION
    followed by uint32 indices, with the minimal JSON wrapper. Vertex normals
    are left for the client (GLTFLoader → computeVertexNormals).
    """
    verts = np.asarray(verts, dtype=np.float32)
    faces = np.asarray(faces, dtype=np.uint32)
    pos_bytes = verts.tobytes()
    idx_bytes = faces.reshape(-1).tobytes()
    bin_blob  = pos_bytes + idx_bytes  # float32 + uint32 are both 4-byte aligned

    gltf = {
        'asset':       {'version': '2.0', 'generator': 'vagus-atlas build.py'},
        'scene':       0,
        'scenes':      [{'nodes': [0]}],
        'nodes':       [{'mesh': 0}],
        'meshes':      [{'primitives': [{'attributes': {'POSITION': 0}, 'indices': 1, 'mode': 4}]}],
        'buffers':     [{'byteLength': len(bin_blob)}],
        'bufferViews': [
            {'buffer': 0, 'byteOffset': 0,               'byteLength': len(pos_bytes), 'target': 34962},
            {'buffer': 0, 'byteOffset': len(pos_bytes),  'byteLength': len(idx_bytes), 'target': 34963},
        ],
        'accessors': [
            {'bufferView': 0, 'componentType': 5126, 'count': int(verts.shape[0]), 'type': 'VEC3',
             'min': verts.min(axis=0).tolist(), 'max': verts.max(axis=0).tolist()},
            {'bufferView': 1, 'componentType': 5125, 'count': int(faces.size), 'type': 'SCALAR'},
        ],
    }
    json_bytes = json.dumps(gltf, separators=(',', ':')).encode('utf-8')
    json_bytes += b' ' * ((4 - len(json_bytes) % 4) % 4)   # pad with spaces
    bin_blob   += b'\x00' * ((4 - len(bin_blob) % 4) % 4)   # pad with zeros
    total = 12 + 8 + len(json_bytes) + 8 + len(bin_blob)
    with open(path, 'wb') as f:
        f.write(struct.pack('<III', 0x46546C67, 2, total))          # 'glTF', version 2
        f.write(struct.pack('<II', len(json_bytes), 0x4E4F534A))    # JSON chunk header
        f.write(json_bytes)
        f.write(struct.pack('<II', len(bin_blob), 0x004E4942))      # BIN chunk header
        f.write(bin_blob)


# ── Template processing ──────────────────────────────────────────────────────
def process_template(stage):
    src = os.path.join(DATA_SRC, f'{stage}_template.tiff')
    img = tifffile.imread(src)
    if img.ndim != 4:
        raise SystemExit(f'unexpected template shape {img.shape}')
    num_z, _num_c, num_y, num_x = img.shape

    with tifffile.TiffFile(src) as tif:
        meta = tif.imagej_metadata or {}
        z_um = float(meta.get('spacing', 1.0))
        x_res = tif.pages[0].tags['XResolution'].value
        y_res = tif.pages[0].tags['YResolution'].value
        x_um = x_res[1] / x_res[0]
        y_um = y_res[1] / y_res[0]

    vol  = img[:, TEMPLATE_CHANNEL, :, :]
    mask = vol > TEMPLATE_THRESHOLD
    if not mask.any():
        raise SystemExit('template threshold removed every voxel')
    zs, ys, xs = np.where(mask)
    intensity = vol[mask].astype(np.float32) / 255.0

    # GLB mesh vertex order is (x_um, z_um, y_um) per the manifests (Y-up). Put
    # template points in the same coordinate frame so meshes land on top.
    x_pos = (xs * x_um).astype(np.float32)
    y_pos = (ys * y_um).astype(np.float32)
    z_pos = (zs * z_um).astype(np.float32)
    positions = np.stack([x_pos, z_pos, y_pos], axis=1).astype(np.float32)

    if positions.shape[0] > TEMPLATE_MAX_PTS:
        rng = np.random.default_rng(42)
        idx = rng.choice(positions.shape[0], size=TEMPLATE_MAX_PTS, replace=False)
        positions = positions[idx]
        intensity = intensity[idx]

    n_pts = positions.shape[0]
    print(f'template {stage}: {n_pts:,} points  ({num_x}×{num_y}×{num_z}, spacing x={x_um:.4f} y={y_um:.4f} z={z_um:.4f} µm)')

    pos_bytes = positions.tobytes()
    int_bytes = (np.clip(intensity, 0, 1) * 255).astype(np.uint8).tobytes()

    os.makedirs(ATLAS_DIR, exist_ok=True)
    bin_path = os.path.join(ATLAS_DIR, f'template_{stage}.bin')
    with open(bin_path, 'wb') as f:
        f.write(pos_bytes)
        f.write(int_bytes)

    bbox = {
        'min': [float(positions[:, 0].min()), float(positions[:, 1].min()), float(positions[:, 2].min())],
        'max': [float(positions[:, 0].max()), float(positions[:, 1].max()), float(positions[:, 2].max())],
    }
    bbox_center = [(bbox['min'][i] + bbox['max'][i]) / 2 for i in range(3)]
    bbox_size   = [bbox['max'][i] - bbox['min'][i] for i in range(3)]

    # Solid surface mesh (marching cubes) — the web viewer renders this opaque
    # instead of the translucent point cloud. Smoothing + step_size=2 keep the
    # triangle count (and GLB size) reasonable.
    vol_smooth = ndimage.gaussian_filter(vol.astype(np.float32), sigma=1.0)
    mverts, mfaces, _normals, _vals = measure.marching_cubes(
        vol_smooth, level=float(TEMPLATE_THRESHOLD),
        spacing=(z_um, y_um, x_um), step_size=2,
    )
    # marching_cubes returns verts in (z, y, x) physical order; reorder to
    # (x, z, y) to match the gene GLB frame (same reorder as the point cloud above).
    mverts = mverts[:, [2, 0, 1]].astype(np.float32)
    glb_path = os.path.join(ATLAS_DIR, f'template_{stage}.glb')
    write_glb(glb_path, mverts, mfaces)
    print(f'  {stage} template surface: {mverts.shape[0]:,} verts, {mfaces.shape[0]:,} tris '
          f'→ {os.path.getsize(glb_path) / 1e6:.1f} MB')

    meta_out = {
        'stage':      stage,
        'channel':    TEMPLATE_CHANNEL,
        'count':      int(n_pts),
        'pos_offset': 0,
        'pos_bytes':  len(pos_bytes),
        'int_offset': len(pos_bytes),
        'int_bytes':  len(int_bytes),
        'bin':        f'{ATLAS_URL}/template_{stage}.bin',
        'mesh':       f'{ATLAS_URL}/template_{stage}.glb',
        'spacing_um': {'x': x_um, 'y': y_um, 'z': z_um},
        'dims':       {'x': int(num_x), 'y': int(num_y), 'z': int(num_z)},
        'bbox':       bbox,
        'center':     bbox_center,
        'size':       bbox_size,
    }
    with open(os.path.join(ATLAS_DIR, f'template_{stage}.json'), 'w') as f:
        json.dump(meta_out, f, separators=(',', ':'))
    return meta_out


# ── Gene meshes ──────────────────────────────────────────────────────────────
def _derive_manifest(src_dir):
    """Synthesize a manifest from any level_0pXX.glb files present."""
    levels = []
    for fname in sorted(os.listdir(src_dir)):
        m = re.match(r'level_0p(\d{2})\.glb$', fname)
        if not m:
            continue
        value = int(m.group(1)) / 100.0
        levels.append({'level': value, 'file': fname})
    return {'levels': levels, 'data_range': {}}


def collect_genes(stage):
    genes = []
    for entry in sorted(os.listdir(DATA_SRC)):
        if not entry.endswith(f'_{stage}'):
            continue
        src_dir = os.path.join(DATA_SRC, entry, 'web')
        if not os.path.isdir(src_dir):
            continue
        manifest_path = os.path.join(src_dir, 'manifest.json')
        if os.path.exists(manifest_path):
            manifest = json.load(open(manifest_path))
        else:
            manifest = _derive_manifest(src_dir)
            if not manifest['levels']:
                continue
            print(f'  {stage} {entry}: synthesized manifest with {len(manifest["levels"])} levels')

        dst_dir = os.path.join(ATLAS_DIR, entry)
        os.makedirs(dst_dir, exist_ok=True)

        levels = []
        for lvl in manifest['levels']:
            if not lvl.get('file'):
                continue
            src_file = os.path.join(src_dir, lvl['file'])
            if not os.path.exists(src_file):
                continue  # manifest listed it but the GLB wasn't shipped
            shutil.copy2(src_file, os.path.join(dst_dir, lvl['file']))
            level_value = float(lvl['level'])
            levels.append({
                'level':   level_value,
                'url':     f'{ATLAS_URL}/{entry}/{lvl["file"]}',
                'n_verts': int(lvl.get('n_verts', 0)),
                'opacity': LEVEL_OPACITY.get(round(level_value, 2), 0.20),
            })
        if not levels:
            continue

        gene_name = entry[:-len(f'_{stage}')]
        genes.append({
            'gene':       gene_name,
            'prefix':     entry,
            'label':      gene_name,
            'levels':     levels,
            'data_range': manifest.get('data_range', {}),
        })
        print(f'  {stage} gene {gene_name}: {len(levels)} levels')
    return genes


# ── Difference contours ───────────────────────────────────────────────────────
# Per gene pair, three region meshes at one probability threshold: A-only,
# B-only, and the shared overlap. The meshes themselves are produced by a
# separate offline pipeline and delivered as GLBs under
# public/atlas_data/diffs/<stage>/<a>_vs_<b>/region_<region>_0p<NN>.glb.
# build.py only *catalogs* the GLBs already present on disk into index.json —
# it does not (re)compute them, so a rebuild never clobbers the delivered art.

# region tag in the GLB filename → index.json key
DIFF_REGIONS = {'A_only': 'a_url', 'B_only': 'b_url', 'shared': 'shared_url'}
_DIFF_FILE_RE = re.compile(r'^region_(A_only|B_only|shared)_0p(\d{2})\.glb$')


def build_diffs(stage):
    """Catalog the difference-contour GLBs committed under atlas_data/diffs/<stage>.
    Each pair directory (`<a>_vs_<b>`) yields one entry with the regions present:
      { a, b, label, level, a_url?, b_url?, shared_url? }
    A region key is omitted when that GLB is absent (the region was empty)."""
    stage_dir = os.path.join(ATLAS_DIR, 'diffs', stage)
    if not os.path.isdir(stage_dir):
        print(f'  {stage} diffs: none on disk')
        return []

    diffs = []
    for pair in sorted(os.listdir(stage_dir)):
        pair_dir = os.path.join(stage_dir, pair)
        if not (os.path.isdir(pair_dir) and '_vs_' in pair):
            continue
        a, b = pair.split('_vs_', 1)
        entry = {'a': a, 'b': b, 'label': f'{a} vs {b}'}
        for fname in sorted(os.listdir(pair_dir)):
            m = _DIFF_FILE_RE.match(fname)
            if not m:
                continue
            region, pp = m.group(1), int(m.group(2)) / 100.0
            entry['level'] = pp  # all regions of a pair share one threshold
            entry[DIFF_REGIONS[region]] = f'{ATLAS_URL}/diffs/{stage}/{pair}/{fname}'
        if 'level' in entry:  # at least one region mesh was found
            diffs.append(entry)
    print(f'  {stage} diffs: cataloged {len(diffs)} gene pairs')
    return diffs


# ── Main ─────────────────────────────────────────────────────────────────────
def main():
    stages_data = {}
    for stage in STAGES:
        print(f'── stage {stage} ──')
        process_template(stage)
        genes = collect_genes(stage)
        if not genes:
            raise SystemExit(f'no genes found for stage {stage}')
        diffs = build_diffs(stage)
        stages_data[stage] = {
            'template_url': f'{ATLAS_URL}/template_{stage}.json',
            'genes':        genes,
            'diffs':        diffs,
        }
    index_path = os.path.join(ATLAS_DIR, 'index.json')
    with open(index_path, 'w') as f:
        json.dump({'stages': stages_data, 'default': DEFAULT_STAGE}, f, separators=(',', ':'))
    total = sum(len(d['genes']) for d in stages_data.values())
    print(f'wrote {index_path}  ({len(stages_data)} stages, {total} gene entries)')


if __name__ == '__main__':
    main()
