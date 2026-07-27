#!/usr/bin/env python3
"""
gene_expression_pairwise_diff.py
─────────────────────────────────────────────────────────────────────────────
Stage 4 of the vagus atlas gene-expression analysis pipeline:
compute pairwise differential-expression maps between every pair of genes
within each timepoint.

For each pair (gene_A, gene_B) at the same timepoint:
  1. Load both KDE maps produced by gene_expression_frequency_kde.py
  2. Compute the signed difference map  D = KDE_A − KDE_B   (float32, [-1, 1])
  3. At each user-specified confidence level L, derive a 3-class label volume:
         0 = neither     (KDE_A <  L  AND  KDE_B <  L)
         1 = A-only      (KDE_A >= L  AND  KDE_B <  L)
         2 = shared      (KDE_A >= L  AND  KDE_B >= L)
         3 = B-only      (KDE_A <  L  AND  KDE_B >= L)
  4. Extract one isosurface per non-empty region (A-only, shared, B-only) and
     count voxels for quantitative comparison.
  5. Optionally bake one .glb per level — a closed union-mask shell whose
     vertices are coloured by the signed difference (cyan → white → magenta
     diverging gradient) for a self-contained static web viewer.

Workflow
  1. Pick the BASE folder produced by gene_expression_frequency_kde.py
     (the folder containing  hoxa5a_2dpf/,  hoxc6b_2dpf/, … sub-folders).
  2. Pick the OUTPUT folder for the pairwise results.
  3. Parameter dialog: confidence levels, minimum region size, NIfTI / web
     toggles, optional spacing override.
  4. For every (timepoint, gene_A, gene_B) pair (alphabetically ordered, so
     each unordered pair is computed once), the script writes a sub-folder
     with the difference map, label volumes, .obj surfaces, and stats.

Output layout
  {output}/{timepoint}/{geneA}_vs_{geneB}/
      difference_map.tif             float32 (Z,Y,X), signed [-1, 1]
                                       +1 = A-only, -1 = B-only, 0 = equal
      difference_map_shifted.tif     float32 (Z,Y,X), shifted [0, 2]
                                       0 = strongest B-only,
                                       1 = equal (no difference),
                                       2 = strongest A-only
                                       (open in any viewer w/ contrast_limits=(0,2);
                                        diff_shifted = signed_diff + 1)
      difference_map.nii.gz          (optional, antspyx)
      difference_map_shifted.nii.gz  (optional, antspyx)
      labels_p{L}.tif                uint8 (Z,Y,X), 4-class
      A_only_p{L}.obj                isosurface of A-only region (µm coords)
      shared_p{L}.obj
      B_only_p{L}.obj
      web/                           (optional, trimesh)
          pair_union_p{L}.glb        one .glb per level: a single closed shell
                                       at the boundary of  (KDE_A ≥ L) ∪ (KDE_B ≥ L),
                                       vertex-coloured by the signed diff sampled
                                       at each surface point (diverging gradient).
          region_A_only_p{L}.glb     uniform-magenta mesh of the A-only Venn region
          region_shared_p{L}.glb     uniform-gold mesh of the shared region
          region_B_only_p{L}.glb     uniform-cyan mesh of the B-only Venn region
          manifest.json
          index.html                 drop-in <model-viewer> page with a View selector
                                       (Union / A-only / shared / B-only) plus cutoff
                                       buttons
      pairwise_log.txt

Dependencies
  pip install tifffile numpy scipy scikit-image
  pip install trimesh   # optional (web mesh export)
  pip install antspyx   # optional (NIfTI output)
"""

import os
import re
import sys
import json
import datetime
import warnings
import tkinter as tk
from tkinter import filedialog, messagebox
from itertools import combinations
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import map_coordinates
from skimage.measure import marching_cubes

try:
    import ants
    ANTS_AVAILABLE = True
except ImportError:
    ANTS_AVAILABLE = False

try:
    import trimesh
    TRIMESH_AVAILABLE = True
except ImportError:
    TRIMESH_AVAILABLE = False


# ── Voxel spacing — default matches vagus_groupwise_template_masked.py ────────
FORCE_SPACING = (0.9999284, 0.4549905, 0.4549905)   # (Z, Y, X) in µm
FORCE_UNIT    = "um"

# Region label values inside  labels_p{L}.tif
LABEL_NEITHER = 0
LABEL_A_ONLY  = 1
LABEL_SHARED  = 2
LABEL_B_ONLY  = 3

# Detects 2dpf / 3dpf / 24hpf suffix in group_key, case-insensitive.
TIMEPOINT_PATTERN = re.compile(r"_(\d+(?:hpf|dpf))$", re.IGNORECASE)


# ─────────────────────────────────────────────────────────────────────────────
# Group / file discovery
# ─────────────────────────────────────────────────────────────────────────────

def parse_group_key(key: str) -> tuple[str, str | None]:
    """'hoxc6b_3dpf' → ('hoxc6b', '3dpf').  Returns (key, None) on no match."""
    m = TIMEPOINT_PATTERN.search(key)
    if not m:
        return key, None
    return key[: m.start()].lower(), m.group(1).lower()


def find_kde_maps(base_dir: str) -> dict[tuple[str, str], str]:
    """
    Walk the KDE output base folder and return:
        {(gene, timepoint) : path-to-{group}_kde_map.tif}

    Expects the layout  {base}/{group_key}/{group_key}_kde_map.tif
    produced by gene_expression_frequency_kde.py.
    """
    out: dict[tuple[str, str], str] = {}
    skipped_no_tp: list[str] = []
    for entry in sorted(os.listdir(base_dir)):
        sub = os.path.join(base_dir, entry)
        if not os.path.isdir(sub):
            continue
        candidate = os.path.join(sub, f"{entry}_kde_map.tif")
        if not os.path.exists(candidate):
            continue
        gene, tp = parse_group_key(entry)
        if tp is None:
            skipped_no_tp.append(entry)
            continue
        out[(gene, tp)] = candidate
    if skipped_no_tp:
        print(f"WARNING: {len(skipped_no_tp)} folder(s) had no timepoint suffix "
              f"and were skipped: {skipped_no_tp}")
    return out


def enumerate_pairs(groups: dict[tuple[str, str], str]
                    ) -> list[tuple[str, str, str]]:
    """
    Within each timepoint, list every unordered gene pair (alphabetical).
    Returns list of (timepoint, gene_A, gene_B) tuples.
    """
    by_tp: dict[str, list[str]] = {}
    for (gene, tp) in groups.keys():
        by_tp.setdefault(tp, []).append(gene)
    pairs = []
    for tp in sorted(by_tp.keys()):
        for a, b in combinations(sorted(by_tp[tp]), 2):
            pairs.append((tp, a, b))
    return pairs


# ─────────────────────────────────────────────────────────────────────────────
# IO helpers
# ─────────────────────────────────────────────────────────────────────────────

def load_kde_map(path: str) -> np.ndarray:
    """Read a {group}_kde_map.tif as (Z, Y, X) float32."""
    arr = tifffile.imread(path)
    if arr.ndim != 3:
        raise ValueError(f"{Path(path).name}: expected 3D (Z,Y,X), got {arr.shape}")
    return arr.astype(np.float32)


def save_tif_zyx(arr: np.ndarray, path: str, spacing: tuple) -> None:
    z_sp, y_sp, x_sp = spacing
    tifffile.imwrite(
        path, arr, imagej=True,
        resolution=(1.0 / x_sp, 1.0 / y_sp),
        metadata={"spacing": z_sp, "unit": FORCE_UNIT, "axes": "ZYX"},
    )


def save_nifti(arr: np.ndarray, path: str, spacing: tuple) -> None:
    if not ANTS_AVAILABLE:
        warnings.warn("antspyx not available — NIfTI output skipped.", stacklevel=2)
        return
    img = ants.from_numpy(arr.astype(np.float32), spacing=list(spacing))
    ants.image_write(img, path)


def save_obj(
    verts:   np.ndarray,
    faces:   np.ndarray,
    normals: np.ndarray,
    path:    str,
    label:   str,
    spacing: tuple,
) -> None:
    """
    Save a marching-cubes surface as Wavefront .obj.  Vertex axes are remapped
    array(z,y,x) µm → OBJ(x, z, y) µm so the model stands upright (Y-up) in
    Blender / MeshLab / 3D Slicer — matching the convention used elsewhere
    in this pipeline (gene_expression_frequency_kde.save_obj).
    """
    with open(path, "w") as f:
        f.write(f"# Pairwise differential expression isosurface\n")
        f.write(f"# Label   : {label}\n")
        f.write(f"# Spacing : Z={spacing[0]:.6f} Y={spacing[1]:.6f} "
                f"X={spacing[2]:.6f} µm\n")
        f.write(f"# Vertices: {len(verts)}\n")
        f.write(f"# Faces   : {len(faces)}\n\n")
        f.write(f"o {label}\n\n")
        for v in verts:
            f.write(f"v {v[2]:.4f} {v[0]:.4f} {v[1]:.4f}\n")
        f.write("\n")
        for n in normals:
            f.write(f"vn {n[2]:.4f} {n[0]:.4f} {n[1]:.4f}\n")
        f.write("\n")
        for face in faces:
            a, b, c = face[0] + 1, face[1] + 1, face[2] + 1
            f.write(f"f {a}//{a} {b}//{b} {c}//{c}\n")


# ─────────────────────────────────────────────────────────────────────────────
# Pairwise computation
# ─────────────────────────────────────────────────────────────────────────────

def compute_pair_labels(
    kde_a: np.ndarray, kde_b: np.ndarray, level: float,
) -> tuple[np.ndarray, dict]:
    """
    Build a 4-class label volume and per-region voxel counts at one level.

    Labels: 0=neither, 1=A-only, 2=shared, 3=B-only.
    """
    bin_a = kde_a >= level
    bin_b = kde_b >= level
    labels = np.zeros(kde_a.shape, dtype=np.uint8)
    labels[bin_a & ~bin_b] = LABEL_A_ONLY
    labels[bin_a &  bin_b] = LABEL_SHARED
    labels[~bin_a & bin_b] = LABEL_B_ONLY
    counts = {
        "A_only":       int(np.count_nonzero(labels == LABEL_A_ONLY)),
        "shared":       int(np.count_nonzero(labels == LABEL_SHARED)),
        "B_only":       int(np.count_nonzero(labels == LABEL_B_ONLY)),
        "total_either": int(np.count_nonzero(labels != LABEL_NEITHER)),
    }
    return labels, counts


def extract_region_mesh(
    mask: np.ndarray, spacing: tuple, min_voxels: int,
) -> tuple[np.ndarray, np.ndarray, np.ndarray] | None:
    """Marching-cubes on a binary mask; returns (verts, faces, normals) in µm
    or None if the region is too small / degenerate."""
    n_vox = int(np.count_nonzero(mask))
    if n_vox < min_voxels:
        return None
    try:
        verts, faces, normals, _ = marching_cubes(
            mask.astype(np.float32),
            level=0.5,
            spacing=spacing,
            allow_degenerate=False,
        )
    except (ValueError, RuntimeError):
        return None
    if len(verts) == 0 or len(faces) == 0:
        return None
    return verts, faces, normals


# ─────────────────────────────────────────────────────────────────────────────
# Web .glb bake — one union-mask shell per level, vertex-coloured by signed
# difference.  Gives a single connected mesh per confidence cutoff whose
# surface acts as a heat-map of "which gene dominates here".
# ─────────────────────────────────────────────────────────────────────────────

# Diverging colormap endpoints — chosen for readability on a dark background.
# Negative (gene B dominates) → cyan;  positive (gene A dominates) → magenta;
# zero (equal expression / no difference) → near-white.  Cyan and magenta have
# similar luminance, so the gradient stays perceptually balanced.
_NEG_RGB = np.array([ 60, 200, 220], dtype=np.float32)   # -1  → cyan
_MID_RGB = np.array([240, 240, 240], dtype=np.float32)   #  0  → off-white
_POS_RGB = np.array([220,  60, 200], dtype=np.float32)   # +1  → magenta
_ALPHA   = 235                                            # opaque-ish

# Uniform colours for the three Venn-region .glb files.  Chosen so the
# region colours line up with the union-shell gradient endpoints: A-only
# uses the same magenta as the positive gradient end, B-only uses the same
# cyan as the negative end, and 'shared' gets a distinct gold.
REGION_GLB_COLORS = {
    "A_only": (220,  60, 200, 240),   # magenta
    "shared": (255, 215,  80, 235),   # gold
    "B_only": ( 60, 200, 220, 240),   # cyan
}


def diverging_rgba(values: np.ndarray) -> np.ndarray:
    """
    Map a 1-D array of signed values in [-1, 1] to (N, 4) uint8 RGBA.
    Values are clipped to [-1, 1] before mapping; the gradient is piecewise
    linear from blue → off-white at 0 → red.
    """
    v = np.clip(values.astype(np.float32), -1.0, 1.0)
    rgb = np.empty((v.size, 3), dtype=np.float32)
    pos_mask = v >= 0
    neg_mask = ~pos_mask
    # positive: lerp MID → POS by t = v
    t_pos = v[pos_mask, None]
    rgb[pos_mask] = _MID_RGB + (_POS_RGB - _MID_RGB) * t_pos
    # negative: lerp MID → NEG by t = -v
    t_neg = -v[neg_mask, None]
    rgb[neg_mask] = _MID_RGB + (_NEG_RGB - _MID_RGB) * t_neg
    rgba = np.empty((v.size, 4), dtype=np.uint8)
    rgba[:, :3] = np.clip(rgb, 0, 255).astype(np.uint8)
    rgba[:,  3] = _ALPHA
    return rgba


def extract_union_shell(
    level:      float,
    kde_a:      np.ndarray,
    kde_b:      np.ndarray,
    diff:       np.ndarray,
    spacing:    tuple,
    min_voxels: int,
) -> tuple[dict | None, dict]:
    """
    Build the union-mask isosurface at `level` (i.e. the boundary of
    (KDE_A ≥ level) ∪ (KDE_B ≥ level)) and sample the signed difference
    (KDE_A − KDE_B) at every vertex's position.

    Returns (mesh_data | None, info_dict).  mesh_data is None when the
    region is too small or marching_cubes failed; info_dict reports voxel
    counts and the reason in that case.  When non-None, mesh_data contains:
        verts_xyz       (N, 3) float32 — Y-up axis order, in µm
        normals_xyz     (N, 3) float32 — Y-up axis order
        faces           (M, 3) uint32
        sampled         (N,)   float32 — signed diff at each vertex
    """
    union_mask = (kde_a >= level) | (kde_b >= level)
    n_vox = int(union_mask.sum())
    if n_vox < min_voxels:
        return None, {"n_voxels": n_vox,
                      "reason": f"<{min_voxels} voxels"}

    try:
        verts, faces, normals, _ = marching_cubes(
            union_mask.astype(np.float32),
            level=0.5,
            spacing=spacing,
            allow_degenerate=False,
        )
    except (ValueError, RuntimeError) as exc:
        return None, {"n_voxels": n_vox, "reason": str(exc)}

    if len(verts) == 0 or len(faces) == 0:
        return None, {"n_voxels": n_vox, "reason": "empty mesh"}

    # Sample the signed difference at each vertex.  marching_cubes returned
    # vertices in (z, y, x) µm coordinates, so divide by spacing to get
    # fractional voxel indices and trilinearly interpolate the diff volume.
    voxel_coords = np.column_stack([
        verts[:, 0] / spacing[0],
        verts[:, 1] / spacing[1],
        verts[:, 2] / spacing[2],
    ])
    sampled = map_coordinates(diff, voxel_coords.T, order=1, mode="nearest")

    # Axis remap to Y-up for the .glb (matches save_obj convention).
    verts_xyz   = np.stack([verts[:, 2],   verts[:, 0],   verts[:, 1]],   axis=1)
    normals_xyz = np.stack([normals[:, 2], normals[:, 0], normals[:, 1]], axis=1)

    mesh_data = {
        "verts_xyz":   verts_xyz.astype(np.float32),
        "normals_xyz": normals_xyz.astype(np.float32),
        "faces":       faces.astype(np.uint32),
        "sampled":     sampled.astype(np.float32),
    }
    info = {
        "n_voxels":         n_vox,
        "n_verts":          int(len(verts)),
        "n_faces":          int(len(faces)),
        "diff_min_sampled": float(sampled.min()),
        "diff_max_sampled": float(sampled.max()),
    }
    return mesh_data, info


def write_union_shell_glb(
    web_dir:     str,
    level:       float,
    mesh_data:   dict,
    color_scale: float,
) -> str:
    """
    Write one union-shell .glb with vertex colours computed from the
    pre-extracted `mesh_data` and the user-chosen `color_scale`:

        normalized = clip(sampled / color_scale, -1, +1)

    `color_scale = 1.0` reproduces the canonical [-1, 1] mapping (no stretch).
    `color_scale = max(|sampled|)` over a pair gives full per-pair colour
    contrast (stretched).  Returns the relative filename.
    """
    os.makedirs(web_dir, exist_ok=True)
    sampled = mesh_data["sampled"]
    cs = max(float(color_scale), 1e-6)
    normalized = np.clip(sampled / cs, -1.0, 1.0)

    mesh = trimesh.Trimesh(
        vertices=mesh_data["verts_xyz"],
        faces=mesh_data["faces"],
        vertex_normals=mesh_data["normals_xyz"],
        vertex_colors=diverging_rgba(normalized),
        process=False,
    )

    level_str = f"{level:.2f}".replace(".", "p")
    out_name  = f"pair_union_{level_str}.glb"
    out_path  = os.path.join(web_dir, out_name)
    mesh.export(out_path, file_type="glb")

    size_kb = os.path.getsize(out_path) / 1024
    print(f"      → web/{out_name}  ({size_kb:.0f} KB, "
          f"{len(mesh_data['verts_xyz']):,} verts, "
          f"{len(mesh_data['faces']):,} faces, "
          f"diff∈[{sampled.min():.3f}, {sampled.max():.3f}], "
          f"scale={cs:.3f})")
    return out_name


def write_region_glb(
    web_dir:     str,
    region_name: str,
    level:       float,
    region_mesh: tuple,        # (verts, faces, normals) in array (z, y, x) µm
    color_rgba:  tuple,
) -> str:
    """
    Write one Venn-region surface (A_only / shared / B_only) as a
    uniform-coloured .glb.  Mirrors the .obj output but in glTF format
    so the same surface can be loaded by the web viewer.

    The vertices coming out of marching_cubes are in (z, y, x) µm array
    order; we apply the same Y-up axis remap used elsewhere in the
    pipeline ((z, y, x) → (x, z, y)) before exporting.
    """
    os.makedirs(web_dir, exist_ok=True)
    verts, faces, normals = region_mesh
    verts_xyz   = np.stack([verts[:, 2],   verts[:, 0],   verts[:, 1]],   axis=1)
    normals_xyz = np.stack([normals[:, 2], normals[:, 0], normals[:, 1]], axis=1)

    mesh = trimesh.Trimesh(
        vertices=verts_xyz.astype(np.float32),
        faces=faces.astype(np.uint32),
        vertex_normals=normals_xyz.astype(np.float32),
        process=False,
    )
    mesh.visual.face_colors = np.tile(
        np.asarray(color_rgba, dtype=np.uint8), (len(faces), 1),
    )

    level_str = f"{level:.2f}".replace(".", "p")
    out_name  = f"region_{region_name}_{level_str}.glb"
    out_path  = os.path.join(web_dir, out_name)
    mesh.export(out_path, file_type="glb")

    size_kb = os.path.getsize(out_path) / 1024
    print(f"      → web/{out_name}  ({size_kb:.0f} KB, "
          f"{len(verts):,} verts, {len(faces):,} faces, uniform colour)")
    return out_name


def write_pair_manifest(
    web_dir:          str,
    pair_label:       str,
    gene_a:           str,
    gene_b:           str,
    spacing:          tuple,
    per_level:        dict,
    counts:           dict,
    voxel_um3:        float,
    color_scale:      float = 1.0,
    stretch_contrast: bool  = False,
) -> None:
    """Write/overwrite manifest.json describing every level baked for this pair.

    Per-level entries include both the union-shell .glb info AND the 3-class
    region counts.  The colormap block records the colour-stretch in use so
    the web viewer can label its legend with the real signed-diff endpoints.
    """
    manifest = {
        "pair":               pair_label,
        "gene_a":             gene_a,
        "gene_b":             gene_b,
        "spacing_um":         {"z": spacing[0], "y": spacing[1], "x": spacing[2]},
        "voxel_volume_um3":   voxel_um3,
        "axis_order_in_mesh": "x_um, z_um, y_um  (Y-up)",
        "colormap": {
            "kind":             "diverging",
            "low":              _NEG_RGB.astype(int).tolist(),
            "mid":              _MID_RGB.astype(int).tolist(),
            "high":             _POS_RGB.astype(int).tolist(),
            "color_scale":      float(color_scale),
            "stretch_contrast": bool(stretch_contrast),
            "range":            [-float(color_scale), float(color_scale)],
            "meaning":
                "vertex colour encodes clip((KDE_A - KDE_B) / color_scale, -1, 1)"
                " at each surface point",
        },
        "levels":             {},
    }
    for level, entry in sorted(per_level.items()):
        c = counts.get(level, {})
        manifest["levels"][f"{level:.2f}"] = {
            "file":             entry.get("file"),
            "n_voxels":         entry.get("n_voxels", 0),
            "n_verts":          entry.get("n_verts", 0),
            "n_faces":          entry.get("n_faces", 0),
            "diff_min_sampled": entry.get("diff_min_sampled"),
            "diff_max_sampled": entry.get("diff_max_sampled"),
            "voxel_counts":     {k: c.get(k, 0) for k in ("A_only", "shared", "B_only")},
            "volumes_um3":      {k: float(c.get(k, 0) * voxel_um3)
                                 for k in ("A_only", "shared", "B_only")},
            "region_files":     entry.get("region_files",
                                          {"A_only": None, "shared": None, "B_only": None}),
        }
    manifest["region_colors"] = {
        k: list(map(int, v)) for k, v in REGION_GLB_COLORS.items()
    }
    with open(os.path.join(web_dir, "manifest.json"), "w") as f:
        json.dump(manifest, f, indent=2)


PAIRWISE_HTML = """<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>__PAIR__ — pairwise differential expression</title>
  <script type="module"
    src="https://ajax.googleapis.com/ajax/libs/model-viewer/3.5.0/model-viewer.min.js">
  </script>
  <style>
    :root { color-scheme: dark; }
    body { font-family: system-ui, sans-serif; margin: 0; padding: 20px;
           background: #111; color: #eee; }
    h1 { font-weight: 500; margin: 0 0 4px; font-size: 1.25rem; }
    .subtitle { color: #888; font-size: 0.9rem; margin-bottom: 14px; }
    model-viewer { width: 100%; height: 65vh; background: #111;
                   border-radius: 6px; }
    .row { margin-top: 14px; display: flex; flex-wrap: wrap; gap: 8px;
           align-items: center; }
    .row .label { color: #aaa; margin-right: 6px; font-size: 0.95rem; }
    .row button {
      background: #1d1d1d; color: #ccc; border: 1px solid #333;
      padding: 7px 14px; font-size: 0.95rem; font-family: inherit;
      border-radius: 4px; cursor: pointer; transition: all 0.12s ease;
      font-variant-numeric: tabular-nums;
    }
    .row button:hover { background: #262626; border-color: #555; color: #fff; }
    .row button.active {
      background: #f5b042; color: #111; border-color: #f5b042; font-weight: 600;
    }
    .row button.unavailable { opacity: 0.35; cursor: not-allowed; }
    .gradient-legend { margin-top: 16px; }
    .gradient-bar {
      height: 14px; width: 100%; max-width: 480px; border-radius: 3px;
      border: 1px solid #222;
    }
    .gradient-labels {
      display: flex; justify-content: space-between;
      max-width: 480px; margin-top: 4px;
      color: #aaa; font-size: 0.85rem;
    }
    table.counts { margin-top: 14px; border-collapse: collapse; color: #bbb;
                   font-size: 0.85rem; }
    table.counts th, table.counts td { padding: 4px 12px; text-align: right;
                                       border-bottom: 1px solid #222; }
    table.counts th { color: #888; font-weight: 500; text-align: left; }
    .meta { margin-top: 12px; color: #888; font-size: 0.85rem; }
  </style>
</head>
<body>
  <h1 id="title">__PAIR__</h1>
  <div class="subtitle" id="subtitle">
    Choose a view and a confidence cutoff.
  </div>
  <model-viewer id="mv" alt="pairwise difference shell"
                camera-controls auto-rotate exposure="1.1"
                shadow-intensity="0"></model-viewer>
  <div class="row">
    <span class="label">View:</span>
    <div id="viewButtons" style="display: flex; flex-wrap: wrap; gap: 8px;"></div>
  </div>
  <div class="row">
    <span class="label">Cutoff:</span>
    <div id="levelButtons" style="display: flex; flex-wrap: wrap; gap: 8px;"></div>
  </div>
  <div class="gradient-legend" id="legendBlock">
    <div class="gradient-bar" id="gradientBar"></div>
    <div class="gradient-labels" id="gradientLabels"></div>
  </div>
  <table class="counts" id="counts">
    <thead><tr><th>Region (inside the shell)</th><th>Voxels</th><th>Volume (µm³)</th></tr></thead>
    <tbody></tbody>
  </table>
  <div class="meta" id="meta"></div>
  <script>
  (async () => {
    const viewButtons  = document.getElementById("viewButtons");
    const levelButtons = document.getElementById("levelButtons");
    const gradBar      = document.getElementById("gradientBar");
    const gradLabels   = document.getElementById("gradientLabels");
    const legendBlock  = document.getElementById("legendBlock");
    const countsTbody  = document.querySelector("#counts tbody");
    const subtitle     = document.getElementById("subtitle");
    const meta         = document.getElementById("meta");
    const mv           = document.getElementById("mv");

    const manifest = await (await fetch("manifest.json")).json();
    const A = manifest.gene_a, B = manifest.gene_b;
    subtitle.innerHTML =
      `Pairwise expression of <b>${A}</b> vs <b>${B}</b>. ` +
      `<b>Union</b> view shows a single closed shell coloured by the signed ` +
      `difference (cyan ← ${B}-dominant, white = equal, magenta → ${A}-dominant). ` +
      `<b>${A}-only</b>, <b>shared</b>, and <b>${B}-only</b> views show that ` +
      `single Venn region in isolation at each cutoff.`;

    // Colormap config
    const cmap = manifest.colormap || {
      low:  [60, 200, 220], mid: [240, 240, 240], high: [220, 60, 200],
      color_scale: 1.0, stretch_contrast: false,
    };
    const rgb = (c) => `rgb(${c[0]}, ${c[1]}, ${c[2]})`;
    const cs  = cmap.color_scale ?? 1.0;
    const tag = cmap.stretch_contrast
      ? ` <span style="color:#888">(stretched)</span>`
      : ` <span style="color:#888">(canonical)</span>`;

    // Per-region uniform colours (manifest carries these from REGION_GLB_COLORS)
    const regionColors = manifest.region_colors || {
      A_only: [220, 60, 200, 240],
      shared: [255, 215, 80, 235],
      B_only: [60, 200, 220, 240],
    };

    // Sort levels ascending
    const entries = Object.entries(manifest.levels)
      .map(([k, v]) => ({ level: parseFloat(k), key: k, ...v }))
      .sort((a, b) => a.level - b.level);

    // ── View modes
    const VIEW_MODES = [
      { id: "union",  label: "Union (heatmap)",     fileFor: (e) => e.file,                       legend: "gradient" },
      { id: "A_only", label: `${A}-only`,           fileFor: (e) => e.region_files?.A_only ?? null, legend: "swatch", region: "A_only" },
      { id: "shared", label: "shared",              fileFor: (e) => e.region_files?.shared ?? null, legend: "swatch", region: "shared" },
      { id: "B_only", label: `${B}-only`,           fileFor: (e) => e.region_files?.B_only ?? null, legend: "swatch", region: "B_only" },
    ];

    let currentView  = VIEW_MODES[0];
    let currentEntry = null;

    const renderLegend = () => {
      if (currentView.legend === "gradient") {
        gradBar.style.background =
          `linear-gradient(to right, ${rgb(cmap.low)}, ${rgb(cmap.mid)} 50%, ${rgb(cmap.high)})`;
        gradLabels.innerHTML =
          `<span>${B}-dominant&nbsp;&nbsp;(−${cs.toFixed(2)})${tag}</span>` +
          `<span>equal (0)</span>` +
          `<span>${A}-dominant&nbsp;&nbsp;(+${cs.toFixed(2)})</span>`;
      } else {
        const c   = regionColors[currentView.region];
        const lab = currentView.id === "A_only" ? `${A}-only`
                  : currentView.id === "B_only" ? `${B}-only` : "shared";
        gradBar.style.background = rgb(c);
        gradLabels.innerHTML =
          `<span>Single region: <b>${lab}</b> ` +
          `(uniform colour ${rgb(c)})</span>`;
      }
    };

    const fmtRange = (entry) => {
      if (entry.diff_min_sampled == null || entry.diff_max_sampled == null) return "";
      return `   ·   signed diff on union shell ∈ [${entry.diff_min_sampled.toFixed(2)}, ${entry.diff_max_sampled.toFixed(2)}]`;
    };

    const renderTable = (entry) => {
      const c  = entry.voxel_counts || {};
      const vu = entry.volumes_um3 || {};
      countsTbody.innerHTML = [
        ["A_only", `${A}-only`],
        ["shared", "shared"],
        ["B_only", `${B}-only`],
      ].map(([k, lab]) => {
        const isCurrent = currentView.region === k;
        const cn = c[k] ?? 0, vol = vu[k] ?? 0;
        const style = isCurrent ? ' style="text-align:left; color:#f5b042; font-weight:600"' : ' style="text-align:left"';
        return `<tr><td${style}>${lab}</td>` +
               `<td>${cn.toLocaleString()}</td>` +
               `<td>${vol.toLocaleString(undefined, {maximumFractionDigits: 0})}</td></tr>`;
      }).join("");
    };

    const loadForCurrent = () => {
      if (currentEntry === null) return;
      const file = currentView.fileFor(currentEntry);
      if (file) {
        mv.src = file;
      } else {
        mv.removeAttribute("src");
      }
      renderLegend();
      renderTable(currentEntry);
      const shellInfo = currentView.id === "union"
        ? `union shell: ${(currentEntry.n_voxels ?? 0).toLocaleString()} voxels, ` +
          `${(currentEntry.n_verts ?? 0).toLocaleString()} verts, ` +
          `${(currentEntry.n_faces ?? 0).toLocaleString()} faces` + fmtRange(currentEntry)
        : (file
          ? `viewing ${currentView.label}`
          : `no surface at this cutoff for ${currentView.label}`);
      meta.textContent = `View: ${currentView.label}   ·   Cutoff ≥ ${(currentEntry.level * 100).toFixed(0)}%   ·   ` + shellInfo;
    };

    // Refresh level-button availability when view changes
    const refreshLevelButtons = () => {
      [...levelButtons.children].forEach(btn => {
        const lvl = parseFloat(btn.dataset.level);
        const entry = entries.find(e => Math.abs(e.level - lvl) < 1e-6);
        const has = entry && currentView.fileFor(entry);
        btn.disabled = !has;
        btn.classList.toggle("unavailable", !has);
        btn.title = has ? "" :
          `No ${currentView.label} surface at this cutoff ` +
          `(KDE maps don't reach this level or region too small)`;
      });
    };

    const selectLevel = (entry, btn) => {
      currentEntry = entry;
      levelButtons.querySelectorAll("button").forEach(b => b.classList.remove("active"));
      btn.classList.add("active");
      loadForCurrent();
    };

    // Render view buttons
    VIEW_MODES.forEach((vm, i) => {
      const btn = document.createElement("button");
      btn.textContent = vm.label;
      if (i === 0) btn.classList.add("active");
      btn.addEventListener("click", () => {
        viewButtons.querySelectorAll("button").forEach(b => b.classList.remove("active"));
        btn.classList.add("active");
        currentView = vm;
        refreshLevelButtons();
        loadForCurrent();
      });
      viewButtons.appendChild(btn);
    });

    // Render level buttons
    entries.forEach(entry => {
      const btn = document.createElement("button");
      btn.textContent = `${Math.round(entry.level * 100)}%`;
      btn.dataset.level = entry.level;
      btn.addEventListener("click", () => {
        if (btn.disabled) return;
        selectLevel(entry, btn);
      });
      levelButtons.appendChild(btn);
    });
    refreshLevelButtons();

    // Auto-select the median cutoff that has the current view available
    const avail = entries.filter(e => currentView.fileFor(e));
    if (avail.length) {
      const mid  = avail[Math.floor(avail.length / 2)];
      const btn  = [...levelButtons.children]
        .find(b => parseFloat(b.dataset.level) === mid.level);
      if (btn) selectLevel(mid, btn);
    }
  })();
  </script>
</body>
</html>
"""


def write_pair_viewer_html(web_dir: str, pair_label: str) -> None:
    html = PAIRWISE_HTML.replace("__PAIR__", pair_label)
    with open(os.path.join(web_dir, "index.html"), "w") as f:
        f.write(html)


# ─────────────────────────────────────────────────────────────────────────────
# Per-pair driver
# ─────────────────────────────────────────────────────────────────────────────

def process_pair(
    gene_a:          str,
    gene_b:          str,
    timepoint:       str,
    path_a:          str,
    path_b:          str,
    spacing:         tuple,
    levels:          list[float],
    min_voxels:      int,
    save_nifti_o:    bool,
    bake_web_o:      bool,
    stretch_contrast: bool,
    pair_dir:        str,
) -> dict:
    """Compute every output for one (A, B, timepoint) pair across all levels."""
    os.makedirs(pair_dir, exist_ok=True)
    pair_label = f"{gene_a}_vs_{gene_b}_{timepoint}"
    voxel_um3  = float(spacing[0] * spacing[1] * spacing[2])

    print(f"\n  Loading KDE maps…")
    print(f"    A = {gene_a}@{timepoint}   {path_a}")
    print(f"    B = {gene_b}@{timepoint}   {path_b}")
    kde_a = load_kde_map(path_a)
    kde_b = load_kde_map(path_b)

    if kde_a.shape != kde_b.shape:
        raise ValueError(
            f"Shape mismatch for pair {gene_a} vs {gene_b}: "
            f"{kde_a.shape} vs {kde_b.shape}.  KDE maps must come from the "
            "same atlas template."
        )

    # Signed difference map  (KDE_A - KDE_B):  range [-1, +1] float32.
    # +1 = only A expresses here, -1 = only B, 0 = equal (or both absent).
    # This is the canonical scientific output; view in napari with a
    # diverging colormap + contrast_limits=(-1, 1).
    diff = (kde_a - kde_b).astype(np.float32)
    diff_path = os.path.join(pair_dir, "difference_map.tif")
    save_tif_zyx(diff, diff_path, spacing)
    print(f"    Saved difference map  → difference_map.tif  "
          f"(signed [-1, 1]; min={diff.min():.3f}, max={diff.max():.3f})")

    # Shifted difference map: range [0, 2] float32, where
    #   0 = strongest B-only,  1 = equal / no difference,  2 = strongest A-only.
    # Viewer-friendly for tools that can't render signed floats (just open
    # with contrast_limits=(0, 2) and any sequential LUT — middle gray = 1 = no
    # difference).  Mathematically: diff_shifted = (KDE_A - KDE_B) + 1.
    diff_shifted = (diff + 1.0).astype(np.float32)
    shifted_path = os.path.join(pair_dir, "difference_map_shifted.tif")
    save_tif_zyx(diff_shifted, shifted_path, spacing)
    print(f"    Saved shifted diff    → difference_map_shifted.tif  "
          f"(shifted [0, 2]; 0=B-dominant, 1=equal, 2=A-dominant)")

    if save_nifti_o:
        save_nifti(diff, diff_path.replace(".tif", ".nii.gz"), spacing)
        print( "    Saved difference map → difference_map.nii.gz")
        save_nifti(diff_shifted, shifted_path.replace(".tif", ".nii.gz"), spacing)
        print( "    Saved shifted diff   → difference_map_shifted.nii.gz")

    web_dir = os.path.join(pair_dir, "web") if bake_web_o else None
    per_level_manifest: dict = {}
    per_level_counts:   dict = {}
    per_level_meshes:   dict = {}     # level → mesh_data (or None)

    kde_a_max = float(kde_a.max())
    kde_b_max = float(kde_b.max())

    summary = {
        "pair_label":  pair_label,
        "gene_a":      gene_a,
        "gene_b":      gene_b,
        "timepoint":   timepoint,
        "shape":       tuple(int(s) for s in kde_a.shape),
        "spacing":     spacing,
        "voxel_um3":   voxel_um3,
        "kde_a_max":   kde_a_max,
        "kde_b_max":   kde_b_max,
        "levels":      {},
    }

    sorted_levels = sorted(set(levels))

    # ── Phase 1: labels, per-region meshes, union-shell extraction ───────────
    for level in sorted_levels:
        level_str = f"{level:.2f}".replace(".", "p")
        print(f"\n  Level p≥{level:.2f}")

        labels, counts = compute_pair_labels(kde_a, kde_b, level)
        per_level_counts[level] = counts

        labels_path = os.path.join(pair_dir, f"labels_{level_str}.tif")
        save_tif_zyx(labels, labels_path, spacing)
        print(f"    Saved labels        → {os.path.basename(labels_path)}  "
              f"(A_only={counts['A_only']:,}, shared={counts['shared']:,}, "
              f"B_only={counts['B_only']:,})")

        # Per-region (.obj) meshes  — and, when web bake is enabled, parallel
        # uniform-colour (.glb) meshes for the web viewer's per-region views.
        region_files: dict[str, str | None] = {"A_only": None,
                                               "shared": None,
                                               "B_only": None}
        for region, lab in (("A_only", LABEL_A_ONLY),
                            ("shared", LABEL_SHARED),
                            ("B_only", LABEL_B_ONLY)):
            rm = extract_region_mesh(labels == lab, spacing, min_voxels)
            if rm is None:
                print(f"    {region:>7s}: no surface (region < {min_voxels} voxels "
                      f"or marching_cubes degenerate)")
                continue
            verts, faces, normals = rm
            obj_path = os.path.join(pair_dir, f"{region}_{level_str}.obj")
            save_obj(verts, faces, normals, obj_path,
                     label=f"{pair_label}_{region}_{level_str}",
                     spacing=spacing)
            print(f"    {region:>7s}: {len(verts):>8,} verts  "
                  f"{len(faces):>8,} faces  →  {os.path.basename(obj_path)}")

            # Parallel .glb so the web viewer can show this region in isolation.
            if bake_web_o and TRIMESH_AVAILABLE:
                glb_name = write_region_glb(
                    web_dir, region, level, rm, REGION_GLB_COLORS[region],
                )
                region_files[region] = glb_name

        # Extract union shell (mesh + sampled diff) for the web bake.  The .glb
        # itself is written in Phase 2 so we can apply a per-pair colour-stretch
        # factor derived from the entire pair's sampled-diff range.
        if bake_web_o and TRIMESH_AVAILABLE:
            mesh_data, shell_info = extract_union_shell(
                level, kde_a, kde_b, diff, spacing, min_voxels,
            )
            per_level_meshes[level] = mesh_data
            per_level_manifest[level] = {
                **shell_info, "file": None, "region_files": region_files,
            }
            if mesh_data is None:
                print(f"    union   : no shell ({shell_info.get('reason')})")
            else:
                print(f"    union   : {shell_info['n_verts']:>8,} verts  "
                      f"{shell_info['n_faces']:>8,} faces  (will bake in phase 2)")
        elif bake_web_o and not TRIMESH_AVAILABLE and level == sorted_levels[0]:
            print("    (trimesh not installed — skipping web bake)")

        # Per-level summary
        vol_um3 = {k: float(v * voxel_um3) for k, v in counts.items()}
        summary["levels"][f"{level:.2f}"] = {
            "voxel_counts": counts,
            "volumes_um3":  vol_um3,
        }

    # ── Phase 2: choose colour-stretch, write union-shell .glb files ─────────
    color_scale = 1.0    # canonical [-1, 1] mapping
    if bake_web_o and TRIMESH_AVAILABLE and per_level_meshes:
        if stretch_contrast:
            non_empty = [d["sampled"] for d in per_level_meshes.values() if d is not None]
            if non_empty:
                max_abs = max(float(np.max(np.abs(s))) for s in non_empty)
                if max_abs > 1e-6:
                    color_scale = max_abs
        print(f"\n  Web colour-stretch  : "
              + (f"per-pair (scale={color_scale:.3f}; "
                 "vertex colours rescaled so ±scale maps to colormap endpoints)"
                 if stretch_contrast else
                 "canonical (scale=1.0; vertex colours map directly from [-1, 1])"))

        for level in sorted_levels:
            mesh_data = per_level_meshes.get(level)
            if mesh_data is None:
                continue
            out_name = write_union_shell_glb(web_dir, level, mesh_data, color_scale)
            per_level_manifest[level]["file"] = out_name

    # Finalize web bake artifacts
    if bake_web_o and TRIMESH_AVAILABLE:
        # Include levels that were attempted but produced no regions
        for level in sorted(set(levels)):
            per_level_manifest.setdefault(level, {"file": None})
        write_pair_manifest(
            web_dir, pair_label, gene_a, gene_b, spacing,
            per_level_manifest, per_level_counts, voxel_um3,
            color_scale=color_scale,
            stretch_contrast=stretch_contrast,
        )
        write_pair_viewer_html(web_dir, pair_label)
        print(f"    Saved web viewer    → web/index.html")

    return summary


def write_pair_log(
    log_path: str, summary: dict, elapsed: datetime.timedelta,
) -> None:
    with open(log_path, "w") as f:
        f.write("Pairwise differential expression run log\n")
        f.write("=" * 60 + "\n")
        f.write(f"Pair             : {summary['pair_label']}\n")
        f.write(f"Gene A           : {summary['gene_a']}\n")
        f.write(f"Gene B           : {summary['gene_b']}\n")
        f.write(f"Timepoint        : {summary['timepoint']}\n")
        f.write(f"Date             : {datetime.datetime.now():%Y-%m-%d %H:%M:%S}\n")
        f.write(f"Total runtime    : {elapsed}\n\n")
        sp = summary["spacing"]
        f.write(f"KDE shape (Z,Y,X): {summary['shape']}\n")
        f.write(f"Voxel spacing    : Z={sp[0]} Y={sp[1]} X={sp[2]} µm  "
                f"(voxel volume {summary['voxel_um3']:.4f} µm³)\n")
        f.write(f"KDE max (A)      : {summary['kde_a_max']:.3f}\n")
        f.write(f"KDE max (B)      : {summary['kde_b_max']:.3f}\n\n")
        f.write("Per-level region counts + volumes:\n")
        f.write(f"  {'level':>6s}  {'A_only (vox)':>14s}  {'shared (vox)':>14s}  "
                f"{'B_only (vox)':>14s}    {'A_only µm³':>14s}  {'shared µm³':>14s}  "
                f"{'B_only µm³':>14s}\n")
        for key, info in sorted(summary["levels"].items()):
            c = info["voxel_counts"]; v = info["volumes_um3"]
            f.write(f"  p{key:>5s}  {c['A_only']:>14,}  {c['shared']:>14,}  "
                    f"{c['B_only']:>14,}    {v['A_only']:>14,.1f}  "
                    f"{v['shared']:>14,.1f}  {v['B_only']:>14,.1f}\n")


# ─────────────────────────────────────────────────────────────────────────────
# Parameter dialog (scrollable, same pattern as gene_expression_frequency_kde)
# ─────────────────────────────────────────────────────────────────────────────

def ask_parameters_dialog(parent, n_pairs: int) -> dict:
    dialog = tk.Toplevel(parent)
    dialog.title("Pairwise differential expression — parameters")
    dialog.grab_set()
    dialog.resizable(True, True)
    screen_w = dialog.winfo_screenwidth()
    screen_h = dialog.winfo_screenheight()
    init_w   = min(700, max(620, screen_w - 80))
    init_h   = min(int(screen_h * 0.85), 900)
    dialog.geometry(f"{init_w}x{init_h}")
    dialog.minsize(620, 360)
    dialog.maxsize(min(900, screen_w - 40), int(screen_h * 0.95))

    btn_frame = tk.Frame(dialog)
    btn_frame.pack(side="bottom", fill="x", pady=(6, 14))

    container = tk.Frame(dialog)
    container.pack(side="top", fill="both", expand=True)
    canvas    = tk.Canvas(container, borderwidth=0, highlightthickness=0)
    scrollbar = tk.Scrollbar(container, orient="vertical", command=canvas.yview)
    canvas.configure(yscrollcommand=scrollbar.set)
    scrollbar.pack(side="right", fill="y")
    canvas.pack(side="left", fill="both", expand=True)
    body    = tk.Frame(canvas)
    body_id = canvas.create_window((0, 0), window=body, anchor="nw")

    body.bind("<Configure>", lambda _e: canvas.configure(scrollregion=canvas.bbox("all")))
    canvas.bind("<Configure>", lambda e: canvas.itemconfig(body_id, width=e.width))

    def _on_wheel(event):
        if getattr(event, "delta", 0):
            canvas.yview_scroll(-1 if event.delta > 0 else 1, "units")
        else:
            canvas.yview_scroll(-1 if event.num == 4 else 1, "units")
    dialog.bind_all("<MouseWheel>", _on_wheel)
    dialog.bind_all("<Button-4>",   _on_wheel)
    dialog.bind_all("<Button-5>",   _on_wheel)

    def _unbind_wheel():
        for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            try: dialog.unbind_all(seq)
            except Exception: pass

    pad = dict(padx=14, pady=4)
    tk.Label(
        body,
        text=f"{n_pairs} pair(s) will be computed.",
        font=("", 11, "bold"),
    ).pack(padx=pad["padx"], pady=(14, 4), anchor="w")

    # Voxel spacing
    sp_frame = tk.LabelFrame(body, text="Voxel spacing (µm)", padx=10, pady=6)
    sp_frame.pack(fill=tk.X, **pad)
    use_default_sp = tk.BooleanVar(value=True)
    tk.Checkbutton(
        sp_frame,
        text=f"Use default from registration script:  "
             f"Z={FORCE_SPACING[0]}  Y={FORCE_SPACING[1]}  X={FORCE_SPACING[2]}",
        variable=use_default_sp,
    ).pack(anchor="w")
    sp_override = tk.Frame(sp_frame); sp_override.pack(anchor="w", padx=18)
    sp_z = tk.StringVar(value=str(FORCE_SPACING[0]))
    sp_y = tk.StringVar(value=str(FORCE_SPACING[1]))
    sp_x = tk.StringVar(value=str(FORCE_SPACING[2]))
    for lab, var in [("Z:", sp_z), ("Y:", sp_y), ("X:", sp_x)]:
        tk.Label(sp_override, text=lab, width=3).pack(side=tk.LEFT)
        tk.Entry(sp_override, textvariable=var, width=12).pack(side=tk.LEFT, padx=2)
    tk.Label(sp_override, text="  (only used when unchecked above)",
             fg="grey").pack(side=tk.LEFT)

    # Confidence levels
    cl_frame = tk.LabelFrame(body,
        text="Confidence levels  (where to compare expression overlap)",
        padx=10, pady=6,
    )
    cl_frame.pack(fill=tk.X, **pad)
    tk.Label(cl_frame, text="Levels (comma-separated, in (0, 1)):").pack(anchor="w")
    levels_var = tk.StringVar(value="0.25, 0.50, 0.75, 0.90")
    tk.Entry(cl_frame, textvariable=levels_var, width=50).pack(anchor="w", pady=4)
    tk.Label(
        cl_frame,
        text=("At each L, voxels are partitioned into:\n"
              "  • A-only  : KDE_A ≥ L  AND  KDE_B <  L\n"
              "  • shared  : KDE_A ≥ L  AND  KDE_B ≥ L\n"
              "  • B-only  : KDE_A <  L  AND  KDE_B ≥ L\n"
              "Levels above one map's KDE max simply yield no region for that gene."),
        fg="grey", justify=tk.LEFT, wraplength=520,
    ).pack(anchor="w")

    # Minimum region size for mesh extraction
    mv_frame = tk.LabelFrame(body, text="Minimum region size for mesh",
                             padx=10, pady=6)
    mv_frame.pack(fill=tk.X, **pad)
    inner = tk.Frame(mv_frame); inner.pack(anchor="w")
    tk.Label(inner, text="Voxels:", width=10, anchor="w").pack(side=tk.LEFT)
    min_vox_var = tk.StringVar(value="20")
    tk.Entry(inner, textvariable=min_vox_var, width=8).pack(side=tk.LEFT)
    tk.Label(mv_frame,
             text="Regions smaller than this are still saved in the label "
                  "volume but won't generate an .obj/.glb.",
             fg="grey", wraplength=520, justify=tk.LEFT).pack(anchor="w")

    # Output options
    out_frame = tk.LabelFrame(body, text="Output options", padx=10, pady=6)
    out_frame.pack(fill=tk.X, **pad)
    save_nifti_var = tk.BooleanVar(value=ANTS_AVAILABLE)
    tk.Checkbutton(
        out_frame,
        text="Save difference map as .nii.gz  (requires antspyx"
             + ("  ✓ available" if ANTS_AVAILABLE else "  ✗ not installed") + ")",
        variable=save_nifti_var,
        state=tk.NORMAL if ANTS_AVAILABLE else tk.DISABLED,
    ).pack(anchor="w")
    bake_web_var = tk.BooleanVar(value=TRIMESH_AVAILABLE)
    tk.Checkbutton(
        out_frame,
        text="Bake web .glb + viewer page for each pair  (requires trimesh"
             + ("  ✓ available" if TRIMESH_AVAILABLE else "  ✗ not installed") + ")",
        variable=bake_web_var,
        state=tk.NORMAL if TRIMESH_AVAILABLE else tk.DISABLED,
    ).pack(anchor="w")

    stretch_var = tk.BooleanVar(value=False)
    tk.Checkbutton(
        out_frame,
        text="Per-pair contrast stretch  (rescale colour gradient to each "
             "pair's actual signed-diff range)",
        variable=stretch_var,
    ).pack(anchor="w", padx=20)
    tk.Label(
        out_frame,
        text=(
            "Off (default): colour endpoints always mean ±1.0 — cross-pair "
            "comparable.\n"
            "On: each pair's colour gradient is rescaled to span ±max|diff| "
            "on that pair's shells, so faint differences become visible "
            "at the cost of cross-pair comparability."
        ),
        fg="grey", justify=tk.LEFT, wraplength=520,
    ).pack(anchor="w", padx=20)

    result: dict = {"ok": False}

    def on_ok():
        # Spacing
        if use_default_sp.get():
            spacing = FORCE_SPACING
        else:
            try:
                spacing = (float(sp_z.get()), float(sp_y.get()), float(sp_x.get()))
            except ValueError:
                messagebox.showwarning("Bad spacing", "Spacing values must be numbers.",
                                       parent=dialog); return
        # Levels
        try:
            levels = sorted({float(x.strip())
                             for x in levels_var.get().split(",") if x.strip()})
            if not levels or any(l <= 0 or l >= 1 for l in levels):
                raise ValueError
        except ValueError:
            messagebox.showwarning("Bad levels",
                                   "Enter comma-separated numbers strictly between 0 and 1.",
                                   parent=dialog); return
        # Min voxels
        try:
            min_vox = int(min_vox_var.get())
            if min_vox < 0: raise ValueError
        except ValueError:
            messagebox.showwarning("Bad min voxels",
                                   "Min region size must be a non-negative integer.",
                                   parent=dialog); return

        result.update({
            "ok":          True,
            "spacing":     spacing,
            "levels":      levels,
            "min_voxels":  min_vox,
            "save_nifti":       save_nifti_var.get() and ANTS_AVAILABLE,
            "bake_web":         bake_web_var.get() and TRIMESH_AVAILABLE,
            "stretch_contrast": stretch_var.get(),
        })
        _unbind_wheel(); dialog.destroy()

    def on_cancel():
        _unbind_wheel(); dialog.destroy()

    tk.Button(btn_frame, text="Run",    width=12, command=on_ok).pack(side=tk.LEFT, padx=8)
    tk.Button(btn_frame, text="Cancel", width=12, command=on_cancel).pack(side=tk.LEFT, padx=8)

    dialog.wait_window()
    if not result.get("ok"):
        raise SystemExit("Parameter dialog cancelled.")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    root = tk.Tk()
    root.withdraw()

    # 1. KDE base folder
    print("Select the KDE output base folder...")
    messagebox.showinfo(
        "Select KDE output folder",
        "Pick the BASE folder produced by gene_expression_frequency_kde.py.\n\n"
        "It should contain one sub-folder per gene × timepoint group, each\n"
        "holding a {group}_kde_map.tif file.  Example:\n\n"
        "    KDE_outputs/\n"
        "        hoxa5a_2dpf/\n"
        "            hoxa5a_2dpf_kde_map.tif\n"
        "        hoxc6b_2dpf/\n"
        "            hoxc6b_2dpf_kde_map.tif\n"
        "        …",
    )
    base_dir = filedialog.askdirectory(title="Select KDE output base folder")
    if not base_dir:
        raise SystemExit("No folder selected.")
    print(f"KDE base folder: {base_dir}")

    # 2. Discover groups + enumerate pairs
    groups = find_kde_maps(base_dir)
    if not groups:
        raise SystemExit("No {group}/{group}_kde_map.tif files found in this folder.")
    print(f"\nDiscovered {len(groups)} gene × timepoint group(s):")
    for (gene, tp), p in sorted(groups.items()):
        print(f"  {gene:10s}  {tp:6s}  → {os.path.basename(p)}")

    pairs = enumerate_pairs(groups)
    if not pairs:
        raise SystemExit("Only one gene per timepoint — no pairs to compute.")

    # Print pair summary, grouped by timepoint
    by_tp: dict[str, list] = {}
    for tp, a, b in pairs:
        by_tp.setdefault(tp, []).append((a, b))
    print(f"\nPair plan ({len(pairs)} total):")
    for tp in sorted(by_tp.keys()):
        print(f"  {tp}: {len(by_tp[tp])} pair(s)")
        for a, b in by_tp[tp]:
            print(f"      {a} vs {b}")

    # 3. Output folder
    print("\nSelect output folder for pairwise results...")
    out_dir = filedialog.askdirectory(
        title="Select output folder  (one sub-folder per timepoint per pair)"
    )
    if not out_dir:
        raise SystemExit("No output folder selected.")
    os.makedirs(out_dir, exist_ok=True)
    print(f"Output folder: {out_dir}")

    # 4. Parameters
    params = ask_parameters_dialog(root, len(pairs))

    sp = params["spacing"]
    print(f"\n{'═' * 64}")
    print("Configuration")
    print("═" * 64)
    print(f"  Pairs to compute : {len(pairs)}")
    print(f"  Levels           : {params['levels']}")
    print(f"  Min region size  : {params['min_voxels']} voxels")
    print(f"  Voxel spacing    : Z={sp[0]}  Y={sp[1]}  X={sp[2]} {FORCE_UNIT}")
    print(f"  Save NIfTI       : {params['save_nifti']}")
    print(f"  Bake web         : {params['bake_web']}")
    print(f"  Per-pair stretch : {params['stretch_contrast']}")
    print()

    # 5. Process pairs
    pipeline_start = datetime.datetime.now()
    failures: list[str] = []
    for i, (tp, gene_a, gene_b) in enumerate(pairs, 1):
        print(f"\n{'═' * 64}")
        print(f"[{i}/{len(pairs)}]  {gene_a} vs {gene_b}  @ {tp}")
        print(f"{'═' * 64}")
        t_start = datetime.datetime.now()
        pair_dir = os.path.join(out_dir, tp, f"{gene_a}_vs_{gene_b}")
        try:
            summary = process_pair(
                gene_a, gene_b, tp,
                groups[(gene_a, tp)], groups[(gene_b, tp)],
                spacing          = sp,
                levels           = params["levels"],
                min_voxels       = params["min_voxels"],
                save_nifti_o     = params["save_nifti"],
                bake_web_o       = params["bake_web"],
                stretch_contrast = params["stretch_contrast"],
                pair_dir         = pair_dir,
            )
            elapsed = datetime.datetime.now() - t_start
            write_pair_log(os.path.join(pair_dir, "pairwise_log.txt"),
                           summary, elapsed)
            print(f"\n  Pair done in {elapsed}")
        except Exception as exc:
            import traceback
            print(f"\nERROR in {gene_a} vs {gene_b} @ {tp}: {exc}")
            traceback.print_exc()
            failures.append(f"{gene_a}_vs_{gene_b}_{tp}")

    # 6. Summary
    total_time = datetime.datetime.now() - pipeline_start
    n_ok = len(pairs) - len(failures)
    print(f"\n{'═' * 64}")
    print(f"Pipeline complete.  {n_ok}/{len(pairs)} pair(s) processed successfully.")
    print(f"Total runtime: {total_time}")
    if failures:
        print(f"Failed: {failures}")
    print(f"Output folder: {out_dir}")

    summary_msg = (
        f"{n_ok}/{len(pairs)} pair(s) processed successfully.\n\n"
        f"Output folder:\n{out_dir}\n\n"
        f"Total runtime: {total_time}"
    )
    if failures:
        summary_msg += f"\n\nFailed:\n" + "\n".join(f"  • {x}" for x in failures)
    messagebox.showinfo("Done", summary_msg)


if __name__ == "__main__":
    main()
