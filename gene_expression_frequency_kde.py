#!/usr/bin/env python3
"""
gene_expression_frequency_kde.py
─────────────────────────────────────────────────────────────────────────────
Stages 2 & 3 of the vagus atlas gene-expression analysis pipeline.

Stage 2 — Binary stacking and frequency mapping
  For each (gene, timepoint) group (auto-detected from filenames):
    1. Load each atlas-space warped .tif (float32, Z×Y×X).
    2. Apply anisotropic 3D Gaussian blur with σ₁ (µm → voxels per axis)
       to connect punctate HCR signal into coherent domains before thresholding.
       σ₁ = 0 skips this step.
    3. (Optional Pass 1) Compute a cohort-calibrated brightness anchor: the
       median of the {anchor_percentile}-th-percentile of foreground voxels
       across the top {top_fraction} of animals.  The threshold floor is
       α × anchor.  This prevents weak / noise-only samples from setting
       a per-image threshold inside the dirt floor.
    4. Threshold the foreground voxels with the chosen method (default:
       Triangle; alternatives: Otsu, Yen) and clamp the threshold up to the
       floor → binary mask (uint8, Z×Y×X).  Volumes whose real signal can't
       clear the floor end up with an empty binary and don't pollute the
       frequency map.
    5. Accumulate binary masks one-at-a-time into a float64 running sum,
       then divide by N → frequency map (float32, values 0–1).
       Value 1.0 = all N animals express at that atlas voxel.

Stage 3 — KDE smoothing and confidence contours
    5. Apply anisotropic 3D Gaussian to the frequency map with σ₂ (µm → voxels)
       → smoothed density estimate. Values remain ≈ 0–1 (frequency units),
       clipped to [0, 1] after smoothing.
    6. Extract isosurfaces at user-specified confidence levels using
       skimage.measure.marching_cubes.  Vertices are in physical coordinates
       (µm) via the spacing parameter.
    7. Save each isosurface as a Wavefront .obj file (vertices + normals).

Notes on sigma choices
  σ₁ (pre-Otsu): choose ≈ 1–3× HCR punctum radius in µm.
    Too small → Otsu sees isolated voxels / noise.
    Too large → merges spatially distinct expression domains.
    0 µm      → skip (use only if signal is already smooth/filled-in).

  σ₂ (KDE):    choose ≈ registration residual error, typically 1–5 µm.
    Too small → noisy/spiky isosurfaces.
    Too large → erodes spatial specificity of expression domains.
    0 µm      → skip (isosurfaces on raw frequency map — usually too noisy).

Confidence level interpretation
  An isosurface at level L encloses all atlas voxels where the smoothed
  frequency estimate ≥ L.  E.g. L = 0.75 → "expressed in ≥75% of animals."
  Nested contours from low→high levels read: outer envelope → core domain.

Gene + timepoint auto-detection
  Gene: last '__' segment of the stem, with trailing '_warped' stripped.
  Timepoint: a token like '2dpf', '3dpf', '24hpf' anywhere in the prefix
  (regex `\d+(?:hpf|dpf)`, case-insensitive).

      some_sample_2dpf__hoxa5a_warped.tif  →  gene='hoxa5a', timepoint='2dpf'
      → group_key='hoxa5a_2dpf'

  Files sharing the same group_key (gene + timepoint) are pooled.  Files with
  no detectable timepoint fall back to group_key=gene and are flagged in
  the console output so mixed-staging mistakes are visible.
  Files whose names don't match the {{anything}}__{{gene}}_warped pattern
  are flagged and skipped.

Outputs (written to user-selected folder, one sub-folder per group)
  {group_key}/
      {group_key}_frequency_map.tif      float32, (Z,Y,X), values 0–1
      {group_key}_kde_map.tif            float32, (Z,Y,X), values 0–1
      {group_key}_frequency_map.nii.gz   (optional, requires antspyx)
      {group_key}_kde_map.nii.gz         (optional, requires antspyx)
      {group_key}_binary_stack.tif       uint8, (N,Z,Y,X) — optional, large
      {group_key}_isosurface_p{L:.2f}.obj  one per confidence level (µm coords)
      web/                               (optional, requires trimesh)
          level_0p25.glb, level_0p50.glb, …  one .glb per confidence level
                                           (same level list used for the .obj
                                           isosurfaces — set in the dialog)
          manifest.json                  level → file map
          index.html                     drop-in <model-viewer> page with
                                           per-cutoff buttons (25% / 50% / 75% / …)
      {group_key}_run_log.txt

Dependencies
  pip install tifffile numpy scipy scikit-image
  pip install antspyx   # optional — needed only for NIfTI output
  pip install trimesh   # optional — needed only for web mesh ladder
"""

import os
import sys
import re
import json
import datetime
import warnings
import tkinter as tk
from tkinter import filedialog, messagebox
from collections import defaultdict
from pathlib import Path

import numpy as np
import tifffile
from scipy.ndimage import gaussian_filter
from skimage.filters import threshold_otsu, threshold_triangle, threshold_yen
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

# ── Default voxel spacing — must match vagus_groupwise_template_masked.py ─────
FORCE_SPACING = (0.9999284, 0.4549905, 0.4549905)   # (Z, Y, X) in µm
FORCE_UNIT    = "um"

# Voxels with intensity below this are treated as background (masked-out region)
# after the atlas warp.  Linear interpolation can produce near-zero values at
# mask edges, so a small positive epsilon avoids polluting the Otsu histogram.
BACKGROUND_EPS = 1e-4

# ── Thresholding configuration ────────────────────────────────────────────────
# Triangle is the default — it handles sparse HCR signal (small foreground
# population) much better than Otsu.  Yen sits between the two.
THRESHOLD_METHODS = {
    "triangle": threshold_triangle,
    "otsu":     threshold_otsu,
    "yen":      threshold_yen,
}
DEFAULT_THRESHOLD_METHOD = "triangle"

# Cohort-calibrated threshold floor.  For each gene-group, we estimate a
# brightness anchor from the BRIGHTEST animals so dim/noise-only samples
# can't pull the cohort threshold into the dirt floor.
ANCHOR_PERCENTILE   = 99.9   # per-animal "robust max" used to rank brightness
ANCHOR_TOP_FRACTION = 0.25   # use the top 25% (≥3) of animals to set the anchor
DEFAULT_FLOOR_ALPHA = 0.2    # floor = α × median(p99.9 of brightest animals)


# ─────────────────────────────────────────────────────────────────────────────
# Filename parsing
# ─────────────────────────────────────────────────────────────────────────────

TIMEPOINT_PATTERN = re.compile(r"(\d+(?:hpf|dpf))", re.IGNORECASE)


def detect_group(filepath: str) -> tuple[str, str | None, str] | None:
    """
    Parse an atlas-space warped TIFF name into (gene, timepoint, group_key).

    Expected stem:  {anything}__{gene_name}_warped
    Timepoint:      a token like 2dpf, 3dpf, 24hpf anywhere in {anything}
                    (case-insensitive; lowercased in output).

    Examples
    --------
    some_sample_2dpf__hoxa5a_warped.tif → ('hoxa5a', '2dpf', 'hoxa5a_2dpf')
    fishA__hoxc6b_warped.tif            → ('hoxc6b', None,   'hoxc6b')

    Returns None if the {{anything}}__{{gene}}_warped pattern is not found.
    """
    stem  = Path(filepath).stem                 # strip .tif
    parts = stem.rsplit("__", 1)                # split on last '__'
    if len(parts) != 2:
        return None
    prefix, suffix = parts
    if not suffix.endswith("_warped"):
        return None
    gene = suffix[: -len("_warped")]

    m = TIMEPOINT_PATTERN.search(prefix)
    timepoint = m.group(1).lower() if m else None
    group_key = f"{gene}_{timepoint}" if timepoint else gene
    return gene, timepoint, group_key


def group_by_gene_timepoint(
    filepaths: list[str],
) -> tuple[dict[str, list[str]], dict[str, tuple[str, str | None]], list[str]]:
    """
    Group filepaths by detected (gene, timepoint).

    Returns
    -------
    groups        : group_key → list[paths]
    group_info    : group_key → (gene, timepoint)
    unrecognised  : paths that didn't match the gene_warped suffix at all
    """
    groups:       dict[str, list[str]]              = defaultdict(list)
    group_info:   dict[str, tuple[str, str | None]] = {}
    unrecognised: list[str]                         = []
    for p in filepaths:
        parsed = detect_group(p)
        if parsed is None:
            unrecognised.append(p)
            continue
        gene, timepoint, key = parsed
        groups[key].append(p)
        group_info[key] = (gene, timepoint)
    return dict(groups), group_info, unrecognised


# ─────────────────────────────────────────────────────────────────────────────
# Sigma / spacing helpers
# ─────────────────────────────────────────────────────────────────────────────

def sigma_um_to_voxels(sigma_um: float, spacing: tuple[float, float, float]) -> tuple:
    """
    Convert an isotropic sigma in µm to a per-axis sigma in voxels.
    Accounts for anisotropic spacing so smoothing is isotropic in physical space.

    spacing = (z_um, y_um, x_um)
    returns  (sigma_z_vox, sigma_y_vox, sigma_x_vox)
    """
    return tuple(sigma_um / s for s in spacing)


# ─────────────────────────────────────────────────────────────────────────────
# Stage 2 helpers
# ─────────────────────────────────────────────────────────────────────────────

def load_atlas_vol(path: str) -> np.ndarray:
    """
    Load a single-channel atlas-space warped TIFF.
    Expected shape: (Z, Y, X) float32.
    Raises if dimensions are wrong.
    """
    arr = tifffile.imread(path)
    if arr.ndim == 4:
        # Shouldn't happen (Stage 1 saves single-channel), but handle gracefully.
        # Try to squeeze a length-1 axis or take channel 0.
        if arr.shape[0] == 1:
            arr = arr[0]
        elif arr.shape[-1] == 1:
            arr = arr[..., 0]
        else:
            raise ValueError(
                f"{Path(path).name}: expected 3D (Z,Y,X) volume, got shape {arr.shape}. "
                "If this is a multi-channel file, extract the gene channel first."
            )
    if arr.ndim != 3:
        raise ValueError(f"{Path(path).name}: expected 3D array, got ndim={arr.ndim}")
    return arr.astype(np.float32)


def _blur(vol: np.ndarray, sigma_vox: tuple | None) -> np.ndarray:
    """σ₁ blur helper shared by the binarisation and cohort-floor passes."""
    if sigma_vox is not None and any(s > 0 for s in sigma_vox):
        return gaussian_filter(vol.astype(np.float64), sigma=sigma_vox)
    return vol.astype(np.float64)


def binarise_volume(
    vol: np.ndarray,
    sigma_vox: tuple | None,
    method: str = DEFAULT_THRESHOLD_METHOD,
    floor: float | None = None,
) -> tuple[np.ndarray, float, float, bool]:
    """
    Optionally Gaussian-blur (anisotropic, sigma in voxels), threshold using
    the chosen method (Triangle / Otsu / Yen), optionally clamp the threshold
    up to a cohort-calibrated floor, then binarise.

    Parameters
    ----------
    vol       : (Z, Y, X) float32 — raw warped intensity
    sigma_vox : (σz, σy, σx) in voxels, or None to skip blurring
    method    : key into THRESHOLD_METHODS
    floor     : optional minimum threshold (in blurred-image units).  Per-image
                thresholds below this are raised up to it before binarising —
                volumes whose real signal doesn't reach the floor end up with
                an empty (or near-empty) binary mask.

    Returns
    -------
    binary           : uint8 (Z, Y, X)  — 1 = expression, 0 = background
    threshold_used   : float — the threshold actually applied (post-floor)
    signal_fraction  : float — fraction of foreground voxels passing threshold
    floor_applied    : bool  — True iff the floor was used (per-image threshold
                              would have been lower)
    """
    blurred = _blur(vol, sigma_vox)

    # Threshold methods need the foreground voxels only — including zero-padded
    # regions would skew Otsu/Triangle toward the background floor.
    fg_mask   = blurred > BACKGROUND_EPS
    fg_values = blurred[fg_mask]

    if fg_values.size < 50:
        return np.zeros(vol.shape, dtype=np.uint8), 0.0, 0.0, False

    threshold_fn = THRESHOLD_METHODS.get(method)
    if threshold_fn is None:
        raise ValueError(
            f"Unknown threshold method: {method!r}; "
            f"choose from {list(THRESHOLD_METHODS)}"
        )
    try:
        per_image_thresh = float(threshold_fn(fg_values))
    except Exception:
        # Methods can fail when all values are identical or the histogram
        # is pathological — treat the volume as empty.
        return np.zeros(vol.shape, dtype=np.uint8), 0.0, 0.0, False

    floor_applied = False
    if floor is not None and floor > per_image_thresh:
        threshold_used = float(floor)
        floor_applied  = True
    else:
        threshold_used = per_image_thresh

    binary = (blurred >= threshold_used).astype(np.uint8)
    binary[~fg_mask] = 0   # ensure background stays zero regardless of threshold

    n_signal  = int(binary.sum())
    n_fg      = int(fg_mask.sum())
    sig_frac  = n_signal / n_fg if n_fg > 0 else 0.0

    return binary, threshold_used, sig_frac, floor_applied


def compute_cohort_floor(
    filepaths:         list[str],
    sigma_vox:         tuple | None,
    alpha:             float,
    top_fraction:      float = ANCHOR_TOP_FRACTION,
    anchor_percentile: float = ANCHOR_PERCENTILE,
) -> tuple[float, np.ndarray]:
    """
    Pass 1: estimate a brightness anchor from the cohort's brightest animals.

    For each volume, compute the {anchor_percentile}th-percentile of its
    foreground (blurred) voxels — a robust "max" that's resistant to a
    handful of bright outliers.  Rank animals by that value, take the top
    `top_fraction` (≥ 3 animals when available), and let the floor be
    α × median of those anchors.

    Returns (floor, per_file_anchors).  per_file_anchors carries NaN for
    files that failed to load or were judged empty.
    """
    n = len(filepaths)
    anchors = np.full(n, np.nan, dtype=np.float64)

    print(f"  Pass 1/2 — cohort floor calibration  "
          f"(α={alpha}, top {int(top_fraction * 100)}%, "
          f"anchor=p{anchor_percentile})")
    for i, fp in enumerate(filepaths, 1):
        print(f"    [{i:>3}/{n}]  {Path(fp).name}", end="  ", flush=True)
        try:
            vol = load_atlas_vol(fp)
        except Exception as exc:
            print(f"ERROR: {exc}  — anchor skipped")
            continue
        blurred = _blur(vol, sigma_vox)
        fg = blurred[blurred > BACKGROUND_EPS]
        if fg.size < 50:
            print("(no foreground)")
            continue
        anchors[i - 1] = float(np.percentile(fg, anchor_percentile))
        print(f"p{anchor_percentile:.1f}={anchors[i-1]:.2f}")

    valid = anchors[~np.isnan(anchors)]
    if valid.size == 0:
        print("  No valid anchors — cohort floor disabled (0.0)")
        return 0.0, anchors

    valid_sorted = np.sort(valid)
    n_top = max(3, int(round(valid_sorted.size * top_fraction)))
    n_top = min(n_top, valid_sorted.size)
    top   = valid_sorted[-n_top:]
    anchor_value = float(np.median(top))
    floor = float(alpha * anchor_value)
    print(f"  Anchor (median of brightest {n_top}/{valid_sorted.size} animals "
          f"at p{anchor_percentile:.1f}): {anchor_value:.2f}")
    print(f"  Cohort floor = α × anchor = {alpha} × {anchor_value:.2f} = {floor:.2f}")
    return floor, anchors


def build_frequency_map(
    filepaths:      list[str],
    sigma_vox:      tuple | None,
    save_binaries:  bool,
    gene:           str,
    out_dir:        str,
    method:         str = DEFAULT_THRESHOLD_METHOD,
    use_floor:      bool = True,
    floor_alpha:    float = DEFAULT_FLOOR_ALPHA,
) -> tuple[np.ndarray, list[np.ndarray] | None, int, dict]:
    """
    Accumulate binary masks into a frequency map (float32, 0–1).

    When `use_floor` is True a Pass-1 sweep computes a cohort-calibrated
    threshold floor (`compute_cohort_floor`); Pass 2 then binarises each
    volume with the chosen method, clamping any per-image threshold up to
    the floor.

    Memory strategy: accumulate into a float64 running sum rather than
    stacking all binaries, unless the user requests the binary stack.

    Returns
    -------
    freq_map     : float32 (Z, Y, X), values 0–1
    binaries     : list[uint8] or None (only if save_binaries=True)
    n_used       : volumes that loaded successfully (denominator of freq_map)
    threshold_info : dict with keys
        method                 — threshold method used
        floor                  — cohort floor value (0.0 if disabled)
        cohort_anchors         — per-animal p99.9 anchors (NaN where skipped)
        per_image_thresholds   — actual threshold applied per animal
        floor_clamped_indices  — indices of animals whose threshold was clamped
        empty_binary_indices   — indices of animals whose binary came out empty
    """
    n = len(filepaths)

    # ── Pass 1: cohort-calibrated floor ──────────────────────────────────────
    floor: float | None
    anchors: np.ndarray
    if use_floor and floor_alpha > 0:
        floor_val, anchors = compute_cohort_floor(
            filepaths, sigma_vox, alpha=floor_alpha,
        )
        floor = floor_val if floor_val > 0 else None
        print()
    else:
        floor = None
        anchors = np.full(n, np.nan, dtype=np.float64)

    # ── Pass 2: binarise + accumulate ────────────────────────────────────────
    pass_label = "2/2" if floor is not None else "1/1"
    print(f"  Pass {pass_label} — {method} threshold + accumulation"
          + (f"  (floor={floor:.2f})" if floor is not None else ""))

    probe     = load_atlas_vol(filepaths[0])
    vol_shape = probe.shape
    accum     = np.zeros(vol_shape, dtype=np.float64)
    binaries  = [] if save_binaries else None

    per_image_thresholds  = np.full(n, np.nan, dtype=np.float64)
    floor_clamped_indices: list[int] = []
    empty_binary_indices:  list[int] = []
    skipped = 0

    for i, fp in enumerate(filepaths, 1):
        print(f"    [{i:>3}/{n}]  {Path(fp).name}", end="  ", flush=True)
        t0 = datetime.datetime.now()
        try:
            vol = load_atlas_vol(fp)
        except Exception as exc:
            print(f"ERROR: {exc}  — skipping")
            skipped += 1
            continue

        if vol.shape != vol_shape:
            print(f"ERROR: shape {vol.shape} ≠ expected {vol_shape}  — skipping")
            skipped += 1
            continue

        binary, thresh, sig_frac, floor_applied = binarise_volume(
            vol, sigma_vox, method=method, floor=floor,
        )
        per_image_thresholds[i - 1] = thresh
        if floor_applied:
            floor_clamped_indices.append(i - 1)
        if int(binary.sum()) == 0:
            empty_binary_indices.append(i - 1)

        accum += binary
        if save_binaries and binaries is not None:
            binaries.append(binary.copy())

        dt = datetime.datetime.now() - t0
        tag = "  [FLOOR]" if floor_applied else ""
        empty = "  [EMPTY]" if int(binary.sum()) == 0 else ""
        print(f"thresh={thresh:.2f}  signal={sig_frac*100:.2f}%  ({dt}){tag}{empty}")

    effective_n = n - skipped
    if effective_n == 0:
        raise RuntimeError(f"All {n} files for gene '{gene}' failed to load.")

    freq_map = (accum / effective_n).astype(np.float32)
    nz = freq_map[freq_map > 0]
    nz_mean = float(nz.mean()) if nz.size > 0 else 0.0
    print(f"    Frequency map: {effective_n}/{n} volumes used  "
          f"max={freq_map.max():.3f}  mean_nonzero={nz_mean:.3f}  "
          f"floor-clamped={len(floor_clamped_indices)}  "
          f"empty-binaries={len(empty_binary_indices)}")

    threshold_info = {
        "method":                  method,
        "floor":                   float(floor) if floor is not None else 0.0,
        "cohort_anchors":          anchors,
        "per_image_thresholds":    per_image_thresholds,
        "floor_clamped_indices":   floor_clamped_indices,
        "empty_binary_indices":    empty_binary_indices,
        "freq_map_max":            float(freq_map.max()),
        "freq_map_mean_nonzero":   nz_mean,
        # KDE-side fields are filled in by process_group once compute_kde_map
        # has run; default to NaN so write_run_log can detect "not yet set".
        "kde_map_max":             float("nan"),
        "kde_map_mean_nonzero":    float("nan"),
    }
    return freq_map, binaries, effective_n, threshold_info


# ─────────────────────────────────────────────────────────────────────────────
# Stage 3 helpers
# ─────────────────────────────────────────────────────────────────────────────

def compute_kde_map(
    freq_map: np.ndarray,
    sigma_vox: tuple | None,
) -> np.ndarray:
    """
    Smooth the frequency map with an anisotropic Gaussian kernel (σ₂).
    Values are clipped to [0, 1] to preserve the frequency interpretation.
    σ₂ = 0 / None → returns the raw frequency map unchanged.
    """
    if sigma_vox is None or all(s == 0 for s in sigma_vox):
        return freq_map.copy()

    kde = gaussian_filter(freq_map.astype(np.float64), sigma=sigma_vox)
    kde = np.clip(kde, 0.0, 1.0).astype(np.float32)
    return kde


def extract_isosurfaces(
    kde_map:  np.ndarray,
    levels:   list[float],
    spacing:  tuple[float, float, float],
) -> dict[float, tuple[np.ndarray, np.ndarray, np.ndarray] | None]:
    """
    Run marching_cubes at each confidence level on the KDE map.

    Parameters
    ----------
    kde_map : (Z, Y, X) float32
    levels  : list of float in (0, 1) — isosurface values
    spacing : (z_µm, y_µm, x_µm) — passed to marching_cubes for physical coords

    Returns
    -------
    dict mapping level → (verts, faces, normals) in µm, or None if level
    lies outside the data range or produces an empty surface.
    """
    surfaces = {}
    data_min = float(kde_map.min())
    data_max = float(kde_map.max())

    for level in levels:
        if level <= data_min or level >= data_max:
            print(f"    Level {level:.3f} outside data range "
                  f"[{data_min:.3f}, {data_max:.3f}] — skipping isosurface.")
            surfaces[level] = None
            continue
        try:
            verts, faces, normals, _ = marching_cubes(
                kde_map,
                level=level,
                spacing=spacing,      # returns vertices in µm directly
                allow_degenerate=False,
            )
            n_verts = len(verts)
            n_faces = len(faces)
            print(f"    Level {level:.3f}: {n_verts:,} vertices, {n_faces:,} faces")
            surfaces[level] = (verts, faces, normals)
        except (ValueError, RuntimeError) as exc:
            print(f"    Level {level:.3f}: marching_cubes failed ({exc}) — skipping.")
            surfaces[level] = None

    return surfaces


# ─────────────────────────────────────────────────────────────────────────────
# Output helpers
# ─────────────────────────────────────────────────────────────────────────────

def save_tif(arr: np.ndarray, path: str, spacing: tuple) -> None:
    """Save a (Z,Y,X) float32 or uint8 array as an ImageJ-compatible TIFF."""
    z_sp, y_sp, x_sp = spacing
    tifffile.imwrite(
        path,
        arr,
        imagej=True,
        resolution=(1.0 / x_sp, 1.0 / y_sp),
        metadata={"spacing": z_sp, "unit": FORCE_UNIT, "axes": "ZYX"},
    )


def save_binary_stack_tif(binaries: list[np.ndarray], path: str, spacing: tuple) -> None:
    """Save list of (Z,Y,X) uint8 binary masks as a (N,Z,Y,X) TIFF stack."""
    stack = np.stack(binaries, axis=0)          # (N, Z, Y, X)
    z_sp, y_sp, x_sp = spacing
    tifffile.imwrite(
        path,
        stack,
        imagej=True,
        resolution=(1.0 / x_sp, 1.0 / y_sp),
        metadata={"spacing": z_sp, "unit": FORCE_UNIT, "axes": "TZYX"},
    )


def save_nifti(arr: np.ndarray, path: str, spacing: tuple) -> None:
    """Save (Z,Y,X) volume as NIfTI using antspyx (if available)."""
    if not ANTS_AVAILABLE:
        warnings.warn("antspyx not available — NIfTI output skipped.", stacklevel=2)
        return
    img = ants.from_numpy(arr.astype(np.float32), spacing=list(spacing))
    ants.image_write(img, path)


def save_obj(
    verts:    np.ndarray,
    faces:    np.ndarray,
    normals:  np.ndarray,
    path:     str,
    gene:     str,
    level:    float,
    spacing:  tuple,
) -> None:
    """
    Write an isosurface as a Wavefront OBJ file.

    Vertices are already in physical coordinates (µm) because marching_cubes
    was called with the spacing parameter.

    OBJ axis convention used here:
      axis 0 (Z µm) → OBJ Y  (depth / superior-inferior)
      axis 1 (Y µm) → OBJ Z  (dorsal-ventral)
      axis 2 (X µm) → OBJ X  (left-right)
    This places the volume in a right-handed coordinate system compatible with
    most 3D viewers (Blender, MeshLab, 3D Slicer).

    Normals follow the same remapping.
    """
    with open(path, "w") as f:
        f.write(f"# Gene expression consensus isosurface\n")
        f.write(f"# Gene   : {gene}\n")
        f.write(f"# Level  : {level:.4f}  "
                f"(~{level*100:.0f}% of animals express at each enclosed voxel)\n")
        f.write(f"# Spacing: Z={spacing[0]:.6f} Y={spacing[1]:.6f} "
                f"X={spacing[2]:.6f} µm\n")
        f.write(f"# Vertices in physical coordinates (µm)\n")
        f.write(f"# Vertex count : {len(verts)}\n")
        f.write(f"# Face count   : {len(faces)}\n\n")
        f.write(f"o {gene}_p{level:.2f}\n\n")

        # Remap: array (z, y, x) → OBJ (x, z, y) so the model
        # stands upright in standard 3-D viewers.
        for v in verts:
            f.write(f"v {v[2]:.4f} {v[0]:.4f} {v[1]:.4f}\n")

        f.write("\n")
        for n in normals:
            f.write(f"vn {n[2]:.4f} {n[0]:.4f} {n[1]:.4f}\n")

        f.write("\n")
        # Faces: 1-indexed, include vertex-normal index (same index = per-vertex normal)
        for face in faces:
            a, b, c = face[0] + 1, face[1] + 1, face[2] + 1
            f.write(f"f {a}//{a} {b}//{b} {c}//{c}\n")


def bake_web_mesh_ladder(
    kde_map:   np.ndarray,
    spacing:   tuple,
    group_key: str,
    out_dir:   str,
    levels:    list[float],
) -> list[dict]:
    """
    Mesh the KDE map at each confidence level in `levels` and write each as a
    glTF Binary (.glb) into out_dir/web/, plus a manifest.json that lists
    which levels actually produced a surface.

    Vertex remap matches save_obj (array (z,y,x) µm → mesh (x, z, y) µm) so the
    model sits Y-up in <model-viewer>, three.js, and Blender.

    Filenames use the same  '0p25'  convention as the OBJ outputs so the
    cumulative-probability cutoff is readable at a glance:
        level_0p25.glb  level_0p50.glb  level_0p75.glb  level_0p90.glb

    Returns the list of manifest entries (one per attempted level).
    """
    web_dir = os.path.join(out_dir, "web")
    os.makedirs(web_dir, exist_ok=True)

    # Clean up any stale level_*.glb files from previous runs (different
    # level sets would otherwise pile up in the same folder).
    for f in os.listdir(web_dir):
        if f.startswith("level_") and f.endswith(".glb"):
            try:
                os.remove(os.path.join(web_dir, f))
            except OSError:
                pass

    data_min = float(kde_map.min())
    data_max = float(kde_map.max())

    entries: list[dict] = []
    print(f"\n  Baking web meshes — {len(levels)} cumulative-probability cutoff(s)")

    for level in sorted(set(levels)):
        level_str = f"{level:.2f}".replace(".", "p")     # 0.25 → '0p25'
        out_name  = f"level_{level_str}.glb"
        out_path  = os.path.join(web_dir, out_name)

        if level <= data_min or level >= data_max:
            print(f"    p={level:.2f}: skipped (outside data range "
                  f"[{data_min:.3f}, {data_max:.3f}])")
            entries.append({"level": level, "file": None,
                            "n_verts": 0, "n_faces": 0})
            continue

        try:
            verts, faces, normals, _ = marching_cubes(
                kde_map, level=level, spacing=spacing, allow_degenerate=False,
            )
        except (ValueError, RuntimeError) as exc:
            print(f"    p={level:.2f}: marching_cubes failed ({exc})")
            entries.append({"level": level, "file": None,
                            "n_verts": 0, "n_faces": 0})
            continue

        # Axis remap to mesh-viewer Y-up convention (matches save_obj):
        # array axes (z, y, x) µm  →  mesh axes (x_µm, z_µm, y_µm)
        verts_xyz   = np.stack([verts[:, 2],   verts[:, 0],   verts[:, 1]],   axis=1)
        normals_xyz = np.stack([normals[:, 2], normals[:, 0], normals[:, 1]], axis=1)

        mesh = trimesh.Trimesh(
            vertices=verts_xyz.astype(np.float32),
            faces=faces.astype(np.uint32),
            vertex_normals=normals_xyz.astype(np.float32),
            process=False,
        )
        mesh.export(out_path, file_type="glb")

        size_kb = os.path.getsize(out_path) / 1024
        print(f"    p={level:.2f}: {len(verts):>8,} verts  "
              f"{len(faces):>8,} faces  {size_kb:>7.0f} KB  →  {out_name}")
        entries.append({"level": level, "file": out_name,
                        "n_verts": int(len(verts)), "n_faces": int(len(faces))})

    manifest = {
        "group_key":          group_key,
        "spacing_um":         {"z": spacing[0], "y": spacing[1], "x": spacing[2]},
        "axis_order_in_mesh": "x_um, z_um, y_um  (Y-up; matches save_obj)",
        "data_range":         {"min": data_min, "max": data_max},
        "levels":             entries,
    }
    manifest_path = os.path.join(web_dir, "manifest.json")
    with open(manifest_path, "w") as f:
        json.dump(manifest, f, indent=2)
    print(f"  Saved web manifest → web/manifest.json")

    write_web_viewer_html(web_dir, group_key)
    return entries


WEB_VIEWER_HTML = """<!doctype html>
<html lang="en">
<head>
  <meta charset="utf-8">
  <title>__GROUP__ confidence isosurface</title>
  <script type="module"
    src="https://ajax.googleapis.com/ajax/libs/model-viewer/3.5.0/model-viewer.min.js">
  </script>
  <style>
    :root { color-scheme: dark; }
    body { font-family: system-ui, sans-serif; margin: 0; padding: 20px;
           background: #111; color: #eee; }
    h1 { font-weight: 500; margin: 0 0 6px; font-size: 1.2rem; }
    .subtitle { color: #888; font-size: 0.9rem; margin-bottom: 14px; }
    model-viewer { width: 100%; height: 70vh; background: #111;
                   border-radius: 6px; }
    .levels { margin-top: 14px; display: flex; flex-wrap: wrap; gap: 8px;
              align-items: center; }
    .levels .label { color: #aaa; margin-right: 6px; font-size: 0.95rem; }
    .levels button {
      background: #1d1d1d; color: #ccc; border: 1px solid #333;
      padding: 8px 14px; font-size: 1rem; font-family: inherit;
      border-radius: 4px; cursor: pointer; transition: all 0.12s ease;
      font-variant-numeric: tabular-nums;
    }
    .levels button:hover { background: #262626; border-color: #555; color: #fff; }
    .levels button.active {
      background: #f5b042; color: #111; border-color: #f5b042; font-weight: 600;
    }
    .levels button.unavailable {
      opacity: 0.35; cursor: not-allowed;
    }
    .meta { margin-top: 12px; color: #888; font-size: 0.85rem; }
  </style>
</head>
<body>
  <h1 id="title">__GROUP__</h1>
  <div class="subtitle">
    Cumulative-probability isosurface — each button shows the surface
    enclosing voxels where ≥ N% of animals express.
  </div>
  <model-viewer id="mv" alt="confidence isosurface"
                camera-controls auto-rotate exposure="1.1"
                shadow-intensity="0"></model-viewer>
  <div class="levels">
    <span class="label">Cutoff:</span>
    <div id="buttons" style="display: flex; flex-wrap: wrap; gap: 8px;"></div>
  </div>
  <div class="meta" id="meta"></div>
  <script>
  (async () => {
    const buttons = document.getElementById("buttons");
    const meta    = document.getElementById("meta");
    const mv      = document.getElementById("mv");

    const manifest = await (await fetch("manifest.json")).json();
    const all = manifest.levels;
    const available = all.filter(L => L.file);
    if (available.length === 0) {
      meta.textContent = "No isosurfaces were produced for this group.";
      return;
    }

    const select = (entry, btn) => {
      buttons.querySelectorAll("button").forEach(b => b.classList.remove("active"));
      btn.classList.add("active");
      mv.src = entry.file;
      meta.textContent =
        `Cutoff ≥ ${(entry.level * 100).toFixed(0)}%  ·  ` +
        `${entry.n_verts.toLocaleString()} vertices  ·  ` +
        `${entry.n_faces.toLocaleString()} faces`;
    };

    // Render in ascending level order
    const sorted = [...all].sort((a, b) => a.level - b.level);
    let middleBtn = null;
    sorted.forEach((L, i) => {
      const btn = document.createElement("button");
      btn.textContent = `${Math.round(L.level * 100)}%`;
      if (!L.file) {
        btn.classList.add("unavailable");
        btn.disabled = true;
        btn.title = "Outside data range — no surface produced";
      } else {
        btn.addEventListener("click", () => select(L, btn));
        if (middleBtn === null) middleBtn = btn;  // remember first available
      }
      buttons.appendChild(btn);
    });

    // Auto-select the median available level
    const avail = sorted.filter(L => L.file);
    if (avail.length) {
      const pickIdx = Math.floor(avail.length / 2);
      const pick = avail[pickIdx];
      const pickBtn = [...buttons.children].find(b => b.textContent === `${Math.round(pick.level * 100)}%`);
      if (pickBtn) select(pick, pickBtn);
    }
  })();
  </script>
</body>
</html>
"""


def write_web_viewer_html(web_dir: str, group_key: str) -> None:
    """Write a drop-in <model-viewer> page that drives a slider over the .glb ladder."""
    html = WEB_VIEWER_HTML.replace("__GROUP__", group_key)
    path = os.path.join(web_dir, "index.html")
    with open(path, "w") as f:
        f.write(html)
    print(f"  Saved web viewer    → web/index.html")


def write_run_log(
    path:           str,
    group_key:      str,
    gene:           str,
    timepoint:      str | None,
    filepaths:      list[str],
    spacing:        tuple,
    sigma1_um:      float,
    sigma2_um:      float,
    levels:         list[float],
    n_used:         int,
    surfaces:       dict,
    elapsed:        datetime.timedelta,
    threshold_info: dict,
) -> None:
    with open(path, "w") as f:
        f.write(f"Gene expression frequency + KDE run log\n")
        f.write("=" * 60 + "\n")
        f.write(f"Group key        : {group_key}\n")
        f.write(f"Gene             : {gene}\n")
        f.write(f"Timepoint        : {timepoint if timepoint else '(not detected)'}\n")
        f.write(f"Date             : {datetime.datetime.now():%Y-%m-%d %H:%M:%S}\n")
        f.write(f"Total runtime    : {elapsed}\n\n")
        f.write(f"Input volumes    : {len(filepaths)} selected, {n_used} used\n")
        f.write(f"Voxel spacing    : Z={spacing[0]} Y={spacing[1]} X={spacing[2]} µm\n")
        f.write(f"Pre-threshold σ₁ : {sigma1_um} µm  "
                f"→ voxels {tuple(round(s,3) for s in sigma_um_to_voxels(sigma1_um, spacing))}\n")
        f.write(f"KDE σ₂           : {sigma2_um} µm  "
                f"→ voxels {tuple(round(s,3) for s in sigma_um_to_voxels(sigma2_um, spacing))}\n")
        f.write(f"Threshold method : {threshold_info['method']}\n")
        floor = threshold_info["floor"]
        if floor > 0:
            f.write(f"Cohort floor     : {floor:.3f}  "
                    f"(α × median p{ANCHOR_PERCENTILE:.1f} of brightest "
                    f"{int(ANCHOR_TOP_FRACTION * 100)}% of animals)\n")
        else:
            f.write(f"Cohort floor     : disabled\n")
        f.write(f"Confidence levels: {levels}\n\n")

        # Stage 2 / 3 headline numbers — the "did this cohort produce
        # high-consensus voxels?" answer in one place.
        clamped = set(threshold_info["floor_clamped_indices"])
        empty   = set(threshold_info["empty_binary_indices"])
        f.write("Stage 2 / 3 summary:\n")
        f.write(f"  Frequency map max         : {threshold_info['freq_map_max']:.3f}  "
                f"(highest fraction of animals overlapping at any single voxel, "
                f"pre-KDE)\n")
        f.write(f"  Frequency map mean (>0)   : {threshold_info['freq_map_mean_nonzero']:.3f}\n")
        kde_max = threshold_info["kde_map_max"]
        kde_mean_nz = threshold_info["kde_map_mean_nonzero"]
        if not np.isnan(kde_max):
            f.write(f"  KDE map max               : {kde_max:.3f}  "
                    f"(this is the ceiling on isosurface levels that can be drawn)\n")
            f.write(f"  KDE map mean (>0)         : {kde_mean_nz:.3f}\n")
        f.write(f"  Floor-clamped animals     : {len(clamped)}/{n_used}"
                + (f"  (indices: {sorted(clamped)})" if clamped else "") + "\n")
        f.write(f"  Empty binaries            : {len(empty)}/{n_used}"
                + (f"  (indices: {sorted(empty)})" if empty else "") + "\n")
        if not np.isnan(kde_max):
            unreachable = [lv for lv in levels if lv >= kde_max]
            if unreachable:
                f.write(f"  Levels above KDE max      : {unreachable}\n")
                f.write( "    These will NOT produce an isosurface (no voxel reaches "
                         "that fraction of cohort consensus).  Try increasing σ₂ "
                         "(KDE smoothing), lowering the floor α, or pooling more "
                         "animals.\n")
        f.write("\n")

        # Per-animal threshold table
        thresholds = threshold_info["per_image_thresholds"]
        anchors    = threshold_info["cohort_anchors"]
        f.write("Per-animal thresholds:\n")
        f.write(f"  {'idx':>3}  {'p'+str(ANCHOR_PERCENTILE):>10s}  "
                f"{'threshold':>10s}  flags  file\n")
        for i, fp in enumerate(filepaths):
            a = anchors[i] if i < len(anchors) else float("nan")
            t = thresholds[i] if i < len(thresholds) else float("nan")
            flags = []
            if i in clamped: flags.append("FLOOR")
            if i in empty:   flags.append("EMPTY")
            flag_str = ",".join(flags) if flags else "-"
            a_str = f"{a:>10.2f}" if not np.isnan(a) else f"{'NaN':>10s}"
            t_str = f"{t:>10.2f}" if not np.isnan(t) else f"{'NaN':>10s}"
            f.write(f"  {i:>3d}  {a_str}  {t_str}  {flag_str:>6s}  "
                    f"{os.path.basename(fp)}\n")
        f.write("\n")

        f.write("Isosurface results:\n")
        for lv, surf in surfaces.items():
            if surf is not None:
                v, fa, _ = surf
                f.write(f"  p{lv:.3f}: {len(v):,} vertices, {len(fa):,} faces\n")
            else:
                reason = "outside data range"
                if not np.isnan(kde_max) and lv >= kde_max:
                    reason = f"level ≥ KDE max ({kde_max:.3f})"
                f.write(f"  p{lv:.3f}: no surface ({reason})\n")
        f.write("\nInput files:\n")
        for fp in filepaths:
            f.write(f"  {fp}\n")


# ─────────────────────────────────────────────────────────────────────────────
# Parameter dialog
# ─────────────────────────────────────────────────────────────────────────────

def ask_parameters_dialog(parent, group_keys: list[str]) -> dict:
    """
    Single comprehensive dialog for all pipeline parameters.
    Returns a dict of validated parameters, or raises SystemExit on cancel.
    """
    dialog = tk.Toplevel(parent)
    dialog.title("Pipeline Parameters  (Stage 2 + 3)")
    dialog.grab_set()

    # Resizable + scrollable so the OK/Cancel buttons stay reachable on
    # small screens.  Initial size targets ~90% of screen height and is
    # clamped to leave a margin around the edges.
    dialog.resizable(True, True)
    screen_w = dialog.winfo_screenwidth()
    screen_h = dialog.winfo_screenheight()
    init_w   = min(720, max(620, screen_w - 80))
    init_h   = min(int(screen_h * 0.9), 1000)
    max_w    = min(900, screen_w - 40)
    max_h    = int(screen_h * 0.95)
    dialog.geometry(f"{init_w}x{init_h}")
    dialog.minsize(620, 360)
    dialog.maxsize(max_w, max_h)

    # ── Button row pinned to the bottom (packed first with side=bottom so the
    #    scroll canvas above it can't push it off-screen) ────────────────────
    btn_frame = tk.Frame(dialog)
    btn_frame.pack(side="bottom", fill="x", pady=(6, 14))

    # ── Scrollable body ───────────────────────────────────────────────────────
    container = tk.Frame(dialog)
    container.pack(side="top", fill="both", expand=True)

    canvas    = tk.Canvas(container, borderwidth=0, highlightthickness=0)
    scrollbar = tk.Scrollbar(container, orient="vertical", command=canvas.yview)
    canvas.configure(yscrollcommand=scrollbar.set)
    scrollbar.pack(side="right", fill="y")
    canvas.pack(side="left", fill="both", expand=True)

    body    = tk.Frame(canvas)
    body_id = canvas.create_window((0, 0), window=body, anchor="nw")

    def _on_body_configure(_event):
        canvas.configure(scrollregion=canvas.bbox("all"))
    body.bind("<Configure>", _on_body_configure)

    def _on_canvas_configure(event):
        # Match inner-frame width to the canvas so content fills horizontally.
        canvas.itemconfig(body_id, width=event.width)
    canvas.bind("<Configure>", _on_canvas_configure)

    # Cross-platform mouse-wheel scrolling.  bind_all (not just on the canvas)
    # so the wheel works no matter where the pointer is inside the dialog.
    def _on_mousewheel(event):
        if getattr(event, "delta", 0):
            # Windows ±120/notch; macOS small per-notch values — direction-only.
            canvas.yview_scroll(-1 if event.delta > 0 else 1, "units")
        else:
            # X11: Button-4 = up, Button-5 = down
            canvas.yview_scroll(-1 if event.num == 4 else 1, "units")

    dialog.bind_all("<MouseWheel>", _on_mousewheel)
    dialog.bind_all("<Button-4>",   _on_mousewheel)
    dialog.bind_all("<Button-5>",   _on_mousewheel)

    def _unbind_wheel():
        for seq in ("<MouseWheel>", "<Button-4>", "<Button-5>"):
            try:
                dialog.unbind_all(seq)
            except Exception:
                pass

    pad = dict(padx=14, pady=4)

    # ── Group summary ─────────────────────────────────────────────────────────
    tk.Label(
        body,
        text=f"Detected {len(group_keys)} gene × timepoint group(s):\n"
             + ",  ".join(group_keys),
        font=("", 11, "bold"),
        justify=tk.LEFT, wraplength=520,
    ).pack(padx=pad["padx"], pady=(14, 2))

    # ── Section: Voxel spacing ────────────────────────────────────────────────
    sp_frame = tk.LabelFrame(body, text="Voxel spacing (µm)", padx=10, pady=6)
    sp_frame.pack(fill=tk.X, **pad)

    use_default_sp = tk.BooleanVar(value=True)
    tk.Checkbutton(
        sp_frame,
        text=f"Use default from registration script:  "
             f"Z={FORCE_SPACING[0]}  Y={FORCE_SPACING[1]}  X={FORCE_SPACING[2]}",
        variable=use_default_sp,
    ).pack(anchor="w")

    sp_override = tk.Frame(sp_frame)
    sp_override.pack(anchor="w", padx=18)
    sp_z = tk.StringVar(value=str(FORCE_SPACING[0]))
    sp_y = tk.StringVar(value=str(FORCE_SPACING[1]))
    sp_x = tk.StringVar(value=str(FORCE_SPACING[2]))
    for label, var in [("Z:", sp_z), ("Y:", sp_y), ("X:", sp_x)]:
        tk.Label(sp_override, text=label, width=3).pack(side=tk.LEFT)
        tk.Entry(sp_override, textvariable=var, width=12).pack(side=tk.LEFT, padx=2)
    tk.Label(sp_override, text="  (only used when unchecked above)", fg="grey").pack(side=tk.LEFT)

    # ── Section: Stage 2 — Pre-threshold smoothing ───────────────────────────
    s2_frame = tk.LabelFrame(
        body,
        text="Stage 2 — Pre-threshold Gaussian smoothing  (σ₁)",
        padx=10, pady=6,
    )
    s2_frame.pack(fill=tk.X, **pad)

    s2_inner = tk.Frame(s2_frame)
    s2_inner.pack(anchor="w")
    tk.Label(s2_inner, text="σ₁ (µm):", width=10, anchor="w").pack(side=tk.LEFT)
    sigma1_var = tk.StringVar(value="2.0")
    tk.Entry(s2_inner, textvariable=sigma1_var, width=8).pack(side=tk.LEFT)
    tk.Label(
        s2_frame,
        text=(
            "Applied to each raw warped volume before thresholding.\n"
            "Connects punctate HCR signal into coherent domains.  "
            "0 = skip blurring.\n"
            "Recommendation for HCR: 1–3 µm  (≈ 1–3× punctum radius)."
        ),
        fg="grey", justify=tk.LEFT, wraplength=480,
    ).pack(anchor="w")

    # ── Section: Stage 2 — Thresholding (method + cohort floor) ──────────────
    th_frame = tk.LabelFrame(
        body,
        text="Stage 2 — Thresholding  (method + cohort floor)",
        padx=10, pady=6,
    )
    th_frame.pack(fill=tk.X, **pad)

    method_row = tk.Frame(th_frame); method_row.pack(anchor="w")
    tk.Label(method_row, text="Method:", width=10, anchor="w").pack(side=tk.LEFT)
    method_var = tk.StringVar(value=DEFAULT_THRESHOLD_METHOD)
    tk.OptionMenu(method_row, method_var, *THRESHOLD_METHODS.keys()).pack(side=tk.LEFT)
    tk.Label(method_row,
             text="  ← Triangle handles sparse / weak HCR signal better than Otsu",
             fg="grey").pack(side=tk.LEFT)

    use_floor_var = tk.BooleanVar(value=True)
    tk.Checkbutton(
        th_frame,
        text="Apply cohort-calibrated threshold floor (recommended for "
             "weakly expressed genes)",
        variable=use_floor_var,
    ).pack(anchor="w", pady=(6, 0))

    alpha_row = tk.Frame(th_frame); alpha_row.pack(anchor="w", padx=20)
    tk.Label(alpha_row, text="Floor α:", width=10, anchor="w").pack(side=tk.LEFT)
    floor_alpha_var = tk.StringVar(value=str(DEFAULT_FLOOR_ALPHA))
    tk.Entry(alpha_row, textvariable=floor_alpha_var, width=8).pack(side=tk.LEFT)
    tk.Label(
        alpha_row,
        text=f"  floor = α × median(p{ANCHOR_PERCENTILE:.1f} of brightest "
             f"{int(ANCHOR_TOP_FRACTION * 100)}% of animals)",
        fg="grey",
    ).pack(side=tk.LEFT)

    tk.Label(
        th_frame,
        text=(
            "The floor stops per-image thresholds from sliding into noise. "
            "Volumes whose real signal can't clear the floor end up with "
            "empty (or near-empty) binaries and stop polluting the "
            "frequency map.  Requires a cohort that contains at least "
            "some samples with real signal — if everything is noise, no "
            "per-animal method can save you."
        ),
        fg="grey", justify=tk.LEFT, wraplength=520,
    ).pack(anchor="w")

    # ── Section: Stage 3 — KDE smoothing ─────────────────────────────────────
    s3_frame = tk.LabelFrame(
        body,
        text="Stage 3 — KDE Gaussian smoothing of frequency map  (σ₂)",
        padx=10, pady=6,
    )
    s3_frame.pack(fill=tk.X, **pad)

    s3_inner = tk.Frame(s3_frame)
    s3_inner.pack(anchor="w")
    tk.Label(s3_inner, text="σ₂ (µm):", width=10, anchor="w").pack(side=tk.LEFT)
    sigma2_var = tk.StringVar(value="3.0")
    tk.Entry(s3_inner, textvariable=sigma2_var, width=8).pack(side=tk.LEFT)
    tk.Label(
        s3_frame,
        text=(
            "Applied to the frequency map before isosurface extraction.\n"
            "Smooths over residual registration error.  0 = skip.\n"
            "Recommendation: ≈ registration residual error (typically 1–5 µm)."
        ),
        fg="grey", justify=tk.LEFT, wraplength=480,
    ).pack(anchor="w")

    # ── Section: Confidence levels ────────────────────────────────────────────
    cl_frame = tk.LabelFrame(
        body,
        text="Confidence levels for isosurface extraction",
        padx=10, pady=6,
    )
    cl_frame.pack(fill=tk.X, **pad)

    level_mode = tk.StringVar(value="auto")

    # Auto row
    auto_row = tk.Frame(cl_frame)
    auto_row.pack(anchor="w", pady=2)
    tk.Radiobutton(auto_row, variable=level_mode, value="auto").pack(side=tk.LEFT)
    tk.Label(auto_row, text="N evenly-spaced levels — count:").pack(side=tk.LEFT)
    n_levels_var = tk.StringVar(value="4")
    tk.Entry(auto_row, textvariable=n_levels_var, width=5).pack(side=tk.LEFT, padx=4)
    tk.Label(auto_row, text="  from:").pack(side=tk.LEFT)
    level_lo_var = tk.StringVar(value="0.10")
    tk.Entry(auto_row, textvariable=level_lo_var, width=6).pack(side=tk.LEFT, padx=2)
    tk.Label(auto_row, text="to:").pack(side=tk.LEFT, padx=(4, 0))
    level_hi_var = tk.StringVar(value="0.90")
    tk.Entry(auto_row, textvariable=level_hi_var, width=6).pack(side=tk.LEFT, padx=2)

    # Custom row
    custom_row = tk.Frame(cl_frame)
    custom_row.pack(anchor="w", pady=2)
    tk.Radiobutton(custom_row, variable=level_mode, value="custom").pack(side=tk.LEFT)
    tk.Label(custom_row, text="Custom comma-separated levels:").pack(side=tk.LEFT)
    custom_levels_var = tk.StringVar(value="0.25, 0.50, 0.75, 0.90")
    tk.Entry(custom_row, textvariable=custom_levels_var, width=30).pack(side=tk.LEFT, padx=4)

    tk.Label(
        cl_frame,
        text=(
            "Level L = fraction of animals expressing at a voxel.\n"
            "Example: 0.75 → isosurface encloses all atlas voxels where ≥75% of "
            "animals showed expression (after KDE smoothing).\n"
            "Levels outside the KDE map's data range are skipped automatically."
        ),
        fg="grey", justify=tk.LEFT, wraplength=480,
    ).pack(anchor="w")

    # ── Section: Output options ───────────────────────────────────────────────
    out_frame = tk.LabelFrame(body, text="Output options", padx=10, pady=6)
    out_frame.pack(fill=tk.X, **pad)

    save_nifti_var   = tk.BooleanVar(value=ANTS_AVAILABLE)
    save_binaries_var = tk.BooleanVar(value=False)

    nifti_cb = tk.Checkbutton(
        out_frame,
        text="Save NIfTI (.nii.gz) for frequency map and KDE map  "
             "(requires antspyx" + ("  ✓ available" if ANTS_AVAILABLE else "  ✗ not installed") + ")",
        variable=save_nifti_var,
        state=tk.NORMAL if ANTS_AVAILABLE else tk.DISABLED,
    )
    nifti_cb.pack(anchor="w")

    tk.Checkbutton(
        out_frame,
        text="Save binary stack .tif  (large file — N × Z × Y × X uint8)",
        variable=save_binaries_var,
    ).pack(anchor="w")

    bake_web_var = tk.BooleanVar(value=False)
    tk.Checkbutton(
        out_frame,
        text="Bake web mesh ladder (.glb every 0.05) into web/ subfolder  "
             "(requires trimesh"
             + ("  ✓ available" if TRIMESH_AVAILABLE else "  ✗ not installed") + ")",
        variable=bake_web_var,
        state=tk.NORMAL if TRIMESH_AVAILABLE else tk.DISABLED,
    ).pack(anchor="w")

    # ── OK / Cancel ───────────────────────────────────────────────────────────
    result: dict = {"ok": False}

    def on_ok():
        # Spacing
        if use_default_sp.get():
            spacing = FORCE_SPACING
        else:
            try:
                spacing = (float(sp_z.get()), float(sp_y.get()), float(sp_x.get()))
            except ValueError:
                messagebox.showwarning("Bad spacing", "Spacing values must be numbers.", parent=dialog)
                return

        # Sigmas
        try:
            s1 = float(sigma1_var.get())
            s2 = float(sigma2_var.get())
            if s1 < 0 or s2 < 0:
                raise ValueError("negative sigma")
        except ValueError:
            messagebox.showwarning("Bad sigma", "σ₁ and σ₂ must be non-negative numbers.", parent=dialog)
            return

        # Confidence levels
        if level_mode.get() == "auto":
            try:
                n_lv = int(n_levels_var.get())
                lo   = float(level_lo_var.get())
                hi   = float(level_hi_var.get())
                if n_lv < 1 or lo >= hi or lo < 0 or hi > 1:
                    raise ValueError
                levels = list(np.linspace(lo, hi, n_lv).round(4))
            except ValueError:
                messagebox.showwarning(
                    "Bad level parameters",
                    "N must be ≥ 1; from/to must be in (0, 1) with from < to.",
                    parent=dialog,
                )
                return
        else:
            try:
                levels = sorted({float(x.strip()) for x in custom_levels_var.get().split(",") if x.strip()})
                if not levels or any(l <= 0 or l >= 1 for l in levels):
                    raise ValueError
            except ValueError:
                messagebox.showwarning(
                    "Bad custom levels",
                    "Enter comma-separated numbers strictly between 0 and 1.",
                    parent=dialog,
                )
                return

        # Thresholding params
        method = method_var.get()
        if method not in THRESHOLD_METHODS:
            messagebox.showwarning(
                "Bad method",
                f"Unknown threshold method: {method!r}.",
                parent=dialog,
            )
            return
        try:
            f_alpha = float(floor_alpha_var.get())
            if f_alpha < 0:
                raise ValueError
        except ValueError:
            messagebox.showwarning(
                "Bad floor α",
                "Floor α must be a non-negative number.",
                parent=dialog,
            )
            return

        result.update({
            "ok":               True,
            "spacing":          spacing,
            "sigma1_um":        s1,
            "sigma2_um":        s2,
            "levels":           levels,
            "save_nifti":       save_nifti_var.get() and ANTS_AVAILABLE,
            "save_binaries":    save_binaries_var.get(),
            "bake_web":         bake_web_var.get() and TRIMESH_AVAILABLE,
            "threshold_method": method,
            "use_floor":        use_floor_var.get(),
            "floor_alpha":      f_alpha,
        })
        _unbind_wheel()
        dialog.destroy()

    def on_cancel():
        _unbind_wheel()
        dialog.destroy()

    tk.Button(btn_frame, text="Run", width=12, command=on_ok).pack(side=tk.LEFT, padx=8)
    tk.Button(btn_frame, text="Cancel", width=12, command=on_cancel).pack(side=tk.LEFT, padx=8)

    dialog.wait_window()
    if not result.get("ok"):
        raise SystemExit("Parameter dialog cancelled.")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# Per-group processing  (group = gene × timepoint)
# ─────────────────────────────────────────────────────────────────────────────

def process_group(
    group_key:    str,
    gene:         str,
    timepoint:    str | None,
    filepaths:    list[str],
    params:       dict,
    base_out_dir: str,
) -> None:
    """Run Stages 2 & 3 for a single gene × timepoint group."""

    spacing       = params["spacing"]
    sigma1_um     = params["sigma1_um"]
    sigma2_um     = params["sigma2_um"]
    levels        = params["levels"]
    do_save_nifti = params["save_nifti"]
    save_binaries = params["save_binaries"]
    do_bake_web   = params["bake_web"]
    threshold_method = params["threshold_method"]
    use_floor        = params["use_floor"]
    floor_alpha      = params["floor_alpha"]

    # Sigma in voxels (anisotropic conversion)
    sigma1_vox = sigma_um_to_voxels(sigma1_um, spacing) if sigma1_um > 0 else None
    sigma2_vox = sigma_um_to_voxels(sigma2_um, spacing) if sigma2_um > 0 else None

    # Per-group output sub-folder
    group_dir = os.path.join(base_out_dir, group_key)
    os.makedirs(group_dir, exist_ok=True)

    group_start = datetime.datetime.now()
    print(f"\n{'═' * 64}")
    tp_str = timepoint if timepoint else "(no timepoint)"
    print(f"Group: {group_key}   gene={gene}   stage={tp_str}   "
          f"({len(filepaths)} volume(s))")
    print(f"  σ₁={sigma1_um} µm → voxels {tuple(round(s,3) for s in sigma1_vox) if sigma1_vox else 'skip'}")
    print(f"  σ₂={sigma2_um} µm → voxels {tuple(round(s,3) for s in sigma2_vox) if sigma2_vox else 'skip'}")
    print(f"  Levels: {levels}")
    print(f"  Output: {group_dir}")

    # ── Stage 2: binary stacking → frequency map ──────────────────────────────
    print(f"\n  Stage 2 — binarisation + frequency map "
          f"(method={threshold_method}, floor={'on' if use_floor else 'off'})")
    freq_map, binaries, n_used, threshold_info = build_frequency_map(
        filepaths, sigma1_vox, save_binaries, group_key, group_dir,
        method=threshold_method, use_floor=use_floor, floor_alpha=floor_alpha,
    )

    freq_path = os.path.join(group_dir, f"{group_key}_frequency_map.tif")
    save_tif(freq_map, freq_path, spacing)
    print(f"\n  Saved frequency map → {os.path.basename(freq_path)}")

    if do_save_nifti:
        save_nifti(freq_map, freq_path.replace(".tif", ".nii.gz"), spacing)
        print(f"  Saved frequency map → {group_key}_frequency_map.nii.gz")

    if save_binaries and binaries:
        bin_path = os.path.join(group_dir, f"{group_key}_binary_stack.tif")
        save_binary_stack_tif(binaries, bin_path, spacing)
        print(f"  Saved binary stack  → {os.path.basename(bin_path)}")

    # ── Stage 3: KDE → confidence contours ───────────────────────────────────
    print(f"\n  Stage 3 — KDE smoothing + isosurface extraction")

    kde_map = compute_kde_map(freq_map, sigma2_vox)
    kde_nz = kde_map[kde_map > 0]
    kde_nz_mean = float(kde_nz.mean()) if kde_nz.size > 0 else 0.0
    threshold_info["kde_map_max"]          = float(kde_map.max())
    threshold_info["kde_map_mean_nonzero"] = kde_nz_mean
    print(f"  KDE map: min={kde_map.min():.4f}  max={kde_map.max():.4f}  "
          f"mean_nonzero={kde_nz_mean:.4f}")

    kde_path = os.path.join(group_dir, f"{group_key}_kde_map.tif")
    save_tif(kde_map, kde_path, spacing)
    print(f"  Saved KDE map       → {os.path.basename(kde_path)}")

    if do_save_nifti:
        save_nifti(kde_map, kde_path.replace(".tif", ".nii.gz"), spacing)
        print(f"  Saved KDE map       → {group_key}_kde_map.nii.gz")

    print(f"\n  Extracting isosurfaces at {len(levels)} level(s)...")
    surfaces = extract_isosurfaces(kde_map, levels, spacing)

    for level, surf in surfaces.items():
        if surf is None:
            continue
        verts, faces, normals = surf
        level_str  = f"{level:.2f}".replace(".", "p")   # e.g. "0.75" → "0p75"
        obj_path   = os.path.join(group_dir, f"{group_key}_isosurface_{level_str}.obj")
        save_obj(verts, faces, normals, obj_path, group_key, level, spacing)
        print(f"  Saved isosurface    → {os.path.basename(obj_path)}")

    # ── Optional: bake web mesh ladder ────────────────────────────────────────
    if do_bake_web:
        bake_web_mesh_ladder(kde_map, spacing, group_key, group_dir, levels)

    # ── Run log ───────────────────────────────────────────────────────────────
    elapsed  = datetime.datetime.now() - group_start
    log_path = os.path.join(group_dir, f"{group_key}_run_log.txt")
    write_run_log(
        log_path, group_key, gene, timepoint, filepaths, spacing,
        sigma1_um, sigma2_um, levels, n_used, surfaces, elapsed,
        threshold_info,
    )
    print(f"  Saved run log       → {os.path.basename(log_path)}")
    print(f"\n  Group '{group_key}' done in {elapsed}")


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    root = tk.Tk()
    root.withdraw()

    # ── 1. Select atlas-space warped TIFFs ────────────────────────────────────
    print("Select atlas-space warped gene-channel TIFFs...")
    messagebox.showinfo(
        "Select warped gene TIFFs",
        "Select all atlas-space warped TIFFs you want to process.\n\n"
        "Files must follow the naming convention produced by\n"
        "apply_gene_channel_transforms.py:\n\n"
        "    {sample}__{gene_name}_warped.tif\n\n"
        "Files are grouped by  gene × timepoint.  Timepoint is auto-detected\n"
        "as any  2dpf / 3dpf / 24hpf  token in {sample}.  Example:\n\n"
        "    fish03_2dpf_masked_padded__hoxa5a_warped.tif\n"
        "    → group 'hoxa5a_2dpf'\n\n"
        "You can mix genes, stages, and experiments freely.",
    )
    tif_paths = filedialog.askopenfilenames(
        title="Select atlas-space warped TIFFs  (multi-select, any folders)",
        filetypes=[("TIFF", "*.tif"), ("TIFF", "*.tiff"), ("All files", "*")],
    )
    if not tif_paths:
        raise SystemExit("No files selected.")
    tif_paths = list(tif_paths)
    print(f"{len(tif_paths)} file(s) selected.")

    # ── 2. Detect gene × timepoint groups ─────────────────────────────────────
    groups, group_info, unrecognised = group_by_gene_timepoint(tif_paths)

    if unrecognised:
        msg = (
            f"{len(unrecognised)} file(s) could not be matched to a gene name\n"
            "(expected pattern: {{sample}}__{{gene}}_warped.tif) and will be skipped:\n\n"
            + "\n".join(f"  • {Path(p).name}" for p in unrecognised[:10])
            + ("\n  …" if len(unrecognised) > 10 else "")
        )
        messagebox.showwarning("Unrecognised filenames", msg)

    if not groups:
        raise SystemExit("No recognisable gene-expression TIFFs found.")

    # Flag groups with no detected timepoint so accidental mixed-staging shows up.
    no_tp_keys = [k for k, (_, tp) in group_info.items() if tp is None]
    if no_tp_keys:
        warn = (
            "The following group(s) had no detectable timepoint token in their\n"
            "filenames (looked for patterns like 2dpf, 3dpf, 24hpf).  They will\n"
            "still be processed, but all samples in each group will be pooled\n"
            "regardless of stage — double-check this is what you intended:\n\n"
            + "\n".join(f"  • {k}  ({len(groups[k])} file(s))" for k in no_tp_keys)
        )
        print("WARNING: " + warn)
        messagebox.showwarning("Missing timepoint", warn)

    print(f"\nDetected {len(groups)} gene × timepoint group(s):")
    for key, paths in sorted(groups.items()):
        gene, tp = group_info[key]
        tp_str   = tp if tp else "(no timepoint)"
        print(f"  {key:25s}  gene={gene:12s}  stage={tp_str:10s}  n={len(paths)}")

    # ── 3. Select output folder ───────────────────────────────────────────────
    print("\nSelect output folder...")
    out_dir = filedialog.askdirectory(
        title="Select output folder  (one sub-folder per gene × timepoint will be created)"
    )
    if not out_dir:
        raise SystemExit("No output folder selected.")
    os.makedirs(out_dir, exist_ok=True)
    print(f"Output folder: {out_dir}")

    # ── 4. Parameter dialog ───────────────────────────────────────────────────
    params = ask_parameters_dialog(root, sorted(groups.keys()))

    # ── Print full configuration ──────────────────────────────────────────────
    sp = params["spacing"]
    print(f"\n{'═' * 64}")
    print("Configuration")
    print("═" * 64)
    print(f"  Groups           : {sorted(groups.keys())}")
    print(f"  Total volumes    : {sum(len(v) for v in groups.values())}")
    print(f"  Output folder    : {out_dir}")
    print(f"  Voxel spacing    : Z={sp[0]}  Y={sp[1]}  X={sp[2]} {FORCE_UNIT}")
    print(f"  σ₁ (pre-threshold): {params['sigma1_um']} µm")
    print(f"  σ₂ (KDE)         : {params['sigma2_um']} µm")
    print(f"  Threshold method : {params['threshold_method']}")
    print(f"  Cohort floor     : "
          + (f"α={params['floor_alpha']}" if params['use_floor'] else "disabled"))
    print(f"  Confidence levels: {params['levels']}")
    print(f"  Save NIfTI       : {params['save_nifti']}")
    print(f"  Save binaries    : {params['save_binaries']}")
    print(f"  Bake web ladder  : {params['bake_web']}")
    print()

    # ── 5. Process each group ─────────────────────────────────────────────────
    pipeline_start = datetime.datetime.now()
    failed_groups  = []

    for key in sorted(groups.keys()):
        gene, timepoint = group_info[key]
        try:
            process_group(key, gene, timepoint,
                          sorted(groups[key]), params, out_dir)
        except Exception as exc:
            import traceback
            print(f"\nERROR processing group '{key}': {exc}")
            traceback.print_exc()
            failed_groups.append(key)

    # ── Summary ───────────────────────────────────────────────────────────────
    total_time = datetime.datetime.now() - pipeline_start
    n_ok       = len(groups) - len(failed_groups)

    print(f"\n{'═' * 64}")
    print(f"Pipeline complete.  {n_ok}/{len(groups)} group(s) processed successfully.")
    print(f"Total runtime: {total_time}")
    if failed_groups:
        print(f"Failed groups: {failed_groups}")
    print(f"Output folder: {out_dir}")

    summary = (
        f"{n_ok}/{len(groups)} group(s) processed successfully.\n\n"
        f"Output folder:\n{out_dir}\n\n"
        f"Total runtime: {total_time}"
    )
    if failed_groups:
        summary += f"\n\nFailed: {', '.join(failed_groups)}"
    messagebox.showinfo("Done", summary)


if __name__ == "__main__":
    main()
