#!/usr/bin/env python3
"""
apply_gene_channel_transforms.py
─────────────────────────────────────────────────────────────────────────────
Applies the per-image composed transforms (from vagus_groupwise_template_masked.py)
to gene-expression channels of masked-and-padded 4D TIFFs, sorted by
(gene × timepoint).  Each input image may contain multiple genes in
different channels (e.g. a dual-HCR stain); this script extracts and warps
each gene's channel separately, producing one warped volume per (image, gene)
that feeds directly into gene_expression_frequency_kde.py.

Workflow
  1. Multi-add INPUT DIRECTORIES (one askdirectory dialog, repeated until
     you cancel).  Both masked_padded TIFFs and *_transform_NN.{nii.gz,mat}
     files are discovered recursively inside these directories — the two
     file kinds can live in the same folder or in completely separate ones.
  2. Select the atlas reference volume.
  3. Select the output folder.
  4. Type the list of gene names to search for, comma-separated
     (e.g. "hoxc6b, hoxa5a").  Matching is case-insensitive and respects
     token boundaries (underscore / hyphen / space).
  5. The script scans every discovered TIFF and lists every distinct
     (gene, timepoint) combination it found.  Timepoints are auto-detected
     as 2dpf / 3dpf / 24hpf style tokens.  A dialog asks for the 0-based
     channel index for each combination (channels may legitimately differ
     between timepoints if the imaging protocol changed).
  6. Options dialog (interpolator, spacing override, NIfTI toggle).
  7. For each TIFF the script applies its transforms ONCE PER (gene, timepoint)
     combo present in its filename, extracting the assigned channel each pass.

Filename convention
  Input TIFF stem must contain every gene it stains plus exactly one
  timepoint token, e.g.

      20251209_Hoxc6b_Hoxa5a_3dpf_isl1GFPcaax_lif__1_488-..._masked_padded.tif

  Outputs (gene name lowercased to match the user-typed list):
      {stem}__hoxc6b_warped.tif    (channel for hoxc6b extracted and warped)
      {stem}__hoxa5a_warped.tif    (channel for hoxa5a extracted and warped)

  Downstream gene_expression_frequency_kde.py reads the timepoint back out
  of {stem} and groups outputs as e.g. hoxc6b_3dpf, hoxa5a_3dpf.

Transform matching
  Transform files whose names begin with {tiff_stem}_transform_NN are
  associated with that TIFF and applied in ascending order (00 → 01 → 02),
  matching the composed_per_image list in the registration script's final pass.

Axis convention (must match vagus_groupwise_template_masked.py)
  load_image_array() in the registration script normalises every 4D TIFF to
  (C, Z, Y, X) using the heuristic:
      channel_axis = 0 if raw.shape[0] <= 4 else 1
  This script replicates that heuristic so channel indices entered by the
  user refer to the same channels used during registration.

Voxel spacing
  Default FORCE_SPACING = (0.9999284, 0.4549905, 0.4549905) µm  (Z, Y, X),
  matching vagus_groupwise_template_masked.py.  Override via the GUI if
  your data differs.

Dependencies
  pip install antspyx tifffile numpy
"""

import os
import re
import sys
import datetime
import tkinter as tk
from tkinter import filedialog, messagebox, simpledialog
from pathlib import Path

import ants
import numpy as np
import tifffile


# ── Voxel spacing — must match vagus_groupwise_template_masked.py ─────────────
# Change these only if your data was acquired at different spacing.
FORCE_SPACING = (0.9999284, 0.4549905, 0.4549905)   # (Z, Y, X) in microns
FORCE_UNIT    = "um"

# Detects 2dpf / 3dpf / 24hpf etc., case-insensitive. Must match the regex
# used in gene_expression_frequency_kde.py for the downstream group_key to
# be consistent.
TIMEPOINT_PATTERN = re.compile(r"(\d+(?:hpf|dpf))", re.IGNORECASE)

# Only TIFFs whose stem ends in this suffix are treated as input candidates.
# Filters out raw / partly-processed intermediates and previously-warped
# outputs that happen to share a directory.  Change this if your inputs use
# a different convention.
INPUT_TIFF_SUFFIX = "_masked_padded"


# ─────────────────────────────────────────────────────────────────────────────
# GUI helpers  (style mirrors vagus_groupwise_template_masked.py)
# ─────────────────────────────────────────────────────────────────────────────

def ask_directories(title: str, intro: str) -> list[str]:
    """
    Repeatedly prompt for a directory, collecting one per dialog, until the
    user cancels or declines to add more.  At least one directory is required.
    """
    messagebox.showinfo(title, intro)
    dirs: list[str] = []
    while True:
        d = filedialog.askdirectory(
            title=(f"{title}  [{len(dirs)} added so far — Cancel to finish]"
                   if dirs else title),
            mustexist=True,
        )
        if not d:
            break
        d = os.path.abspath(d)
        if d in dirs:
            messagebox.showwarning("Duplicate", f"Already added:\n  {d}")
            continue
        dirs.append(d)
        if not messagebox.askyesno(
            "Add another?",
            f"Added:\n  {d}\n\nAdd another directory?  "
            "(Cancel/No to finish; you can also add transform-only or "
            "TIFF-only directories — both are scanned together.)",
        ):
            break
    if not dirs:
        raise SystemExit(f"{title}: no directories selected.")
    return dirs


def ask_gene_list(parent) -> list[str]:
    """
    Prompt for a comma-separated list of gene names to search for.
    Returns lowercased names.
    """
    s = simpledialog.askstring(
        "Gene list",
        "Enter the gene names to search for in TIFF filenames, comma-separated.\n"
        "Matching is case-insensitive and respects token boundaries\n"
        "(underscore / hyphen / space).\n\n"
        "Example:  hoxc6b, hoxa5a",
        parent=parent,
    )
    if not s:
        raise SystemExit("No genes specified.")
    genes = [g.strip().lower() for g in s.split(",") if g.strip()]
    if not genes:
        raise SystemExit("No genes specified.")
    return genes


def detect_combos(stem: str, gene_list: list[str]) -> list[tuple[str, str]]:
    """
    Find all (gene, timepoint) combinations referenced by a TIFF stem.

    Gene names match case-insensitively against tokens delimited by
    underscore / hyphen / space / start-or-end-of-string, so 'hoxa5'
    will NOT spuriously match inside 'hoxa5a'.

    Timepoint is the first 2dpf / 3dpf / 24hpf token in the stem.
    Returns [] if no timepoint or no gene matches.
    """
    tp = TIMEPOINT_PATTERN.search(stem)
    if not tp:
        return []
    timepoint = tp.group(1).lower()

    s = stem.lower()
    alt = "|".join(re.escape(g) for g in gene_list)
    if not alt:
        return []
    # Non-consuming token boundaries so adjacent gene tokens (e.g.
    # "_Hoxc6b_Hoxa5a_") both match — using `[_\-\s]` as a consumed boundary
    # would eat the underscore the second match needs.  `\w` includes
    # underscore in Python, so we hand-roll the alphanumeric class.
    pat = re.compile(r"(?<![A-Za-z0-9])(" + alt + r")(?![A-Za-z0-9])")
    found = sorted({m.group(1) for m in pat.finditer(s)})
    return [(g, timepoint) for g in found]


def ask_combo_channels(
    parent,
    combo_summary: dict[tuple[str, str], int],
    n_channels: int,
) -> dict[tuple[str, str], int]:
    """
    Show every detected (gene, timepoint) combination and collect a channel
    index per combo.  combo_summary maps combo → file count, displayed for
    user reassurance.
    """
    dialog = tk.Toplevel(parent)
    dialog.title("Channel assignment per gene × timepoint")
    dialog.grab_set()
    dialog.resizable(False, False)

    tk.Label(
        dialog,
        text=(
            f"Detected {len(combo_summary)} (gene × timepoint) combination(s) "
            f"across the scanned TIFFs.\n"
            f"Probed channel count from the first TIFF:  {n_channels}  "
            f"(indices 0 – {n_channels - 1}).\n\n"
            "Enter the 0-based channel index that holds each gene in each "
            "timepoint group.  If the imaging protocol was the same across "
            "timepoints you'll repeat the same number; if it changed, enter "
            "the correct channel for each row."
        ),
        justify=tk.LEFT, wraplength=560,
    ).pack(padx=18, pady=(14, 8))

    header = tk.Frame(dialog)
    header.pack(fill=tk.X, padx=18)
    tk.Label(header, text="Gene",      width=14, anchor="w", font=("", 10, "bold")).pack(side=tk.LEFT)
    tk.Label(header, text="Timepoint", width=12, anchor="w", font=("", 10, "bold")).pack(side=tk.LEFT)
    tk.Label(header, text="# files",   width=10, anchor="w", font=("", 10, "bold")).pack(side=tk.LEFT)
    tk.Label(header, text="Channel idx", width=12, anchor="w", font=("", 10, "bold")).pack(side=tk.LEFT)

    entries: dict[tuple[str, str], tk.StringVar] = {}
    for combo in sorted(combo_summary.keys()):
        gene, tp = combo
        row = tk.Frame(dialog)
        row.pack(fill=tk.X, padx=18, pady=2)
        tk.Label(row, text=gene, width=14, anchor="w").pack(side=tk.LEFT)
        tk.Label(row, text=tp,   width=12, anchor="w").pack(side=tk.LEFT)
        tk.Label(row, text=str(combo_summary[combo]), width=10, anchor="w", fg="grey").pack(side=tk.LEFT)
        var = tk.StringVar()
        entries[combo] = var
        tk.Entry(row, textvariable=var, width=8).pack(side=tk.LEFT)

    result: dict = {"ok": False}

    def on_ok():
        out: dict[tuple[str, str], int] = {}
        for combo, var in entries.items():
            raw = var.get().strip()
            if not raw:
                messagebox.showwarning(
                    "Missing channel",
                    f"No channel entered for {combo[0]} @ {combo[1]}.",
                    parent=dialog,
                )
                return
            try:
                ch = int(raw)
            except ValueError:
                messagebox.showwarning(
                    "Bad input",
                    f"Channel for {combo[0]} @ {combo[1]} must be an integer.",
                    parent=dialog,
                )
                return
            if not (0 <= ch < n_channels):
                messagebox.showwarning(
                    "Out of range",
                    f"Channel for {combo[0]} @ {combo[1]} must be in "
                    f"0–{n_channels - 1}.",
                    parent=dialog,
                )
                return
            out[combo] = ch
        result["channels"] = out
        result["ok"] = True
        dialog.destroy()

    def on_cancel():
        dialog.destroy()

    btn = tk.Frame(dialog)
    btn.pack(pady=(12, 16))
    tk.Button(btn, text="OK",     width=10, command=on_ok).pack(side=tk.LEFT, padx=6)
    tk.Button(btn, text="Cancel", width=10, command=on_cancel).pack(side=tk.LEFT, padx=6)

    dialog.wait_window()
    if not result.get("ok"):
        raise SystemExit("Channel assignment cancelled.")
    return result["channels"]


# ─────────────────────────────────────────────────────────────────────────────
# Directory scanning
# ─────────────────────────────────────────────────────────────────────────────

_TRANSFORM_FILE_RE = re.compile(r"_transform_\d+\.(?:nii\.gz|mat)$")


def collect_tiffs_from_dirs(dirs: list[str]) -> list[str]:
    """
    Recursively collect candidate input TIFFs from the given directories.

    Filters applied:
      • Skip macOS resource-fork sidecars (filenames starting with '._').
      • Keep only files whose stem ends in INPUT_TIFF_SUFFIX (default
        '_masked_padded'), which excludes raw / partly-processed
        intermediates, registration templates, and previously-warped outputs.
    """
    out: list[str] = []
    seen: set[str] = set()
    suffix_lc = INPUT_TIFF_SUFFIX.lower()
    wanted_endings = (suffix_lc + ".tif", suffix_lc + ".tiff")
    for d in dirs:
        for root, _, files in os.walk(d):
            for f in files:
                if f.startswith("._"):
                    continue
                f_lc = f.lower()
                if not f_lc.endswith(wanted_endings):
                    continue
                full = os.path.join(root, f)
                if full not in seen:
                    seen.add(full)
                    out.append(full)
    out.sort()
    return out


def collect_transforms_from_dirs(dirs: list[str]) -> list[str]:
    """Recursively collect *_transform_NN.{nii.gz,mat} files from the dirs,
    skipping macOS resource-fork sidecars (filenames starting with '._')."""
    out: list[str] = []
    seen: set[str] = set()
    for d in dirs:
        for root, _, files in os.walk(d):
            for f in files:
                if f.startswith("._"):
                    continue
                if _TRANSFORM_FILE_RE.search(f):
                    full = os.path.join(root, f)
                    if full not in seen:
                        seen.add(full)
                        out.append(full)
    out.sort()
    return out


def ask_options_dialog(parent) -> dict:
    """
    Modal dialog for interpolator, NIfTI output toggle, and spacing override.
    Returns a dict of options.
    """
    dialog = tk.Toplevel(parent)
    dialog.title("Transform Options")
    dialog.grab_set()
    dialog.resizable(False, False)

    tk.Label(dialog, text="Transform application options:",
             font=("", 12, "bold")).pack(padx=18, pady=(14, 4))

    # Interpolator
    interp_frame = tk.Frame(dialog)
    interp_frame.pack(fill=tk.X, padx=18, pady=6)
    tk.Label(interp_frame, text="Interpolator:", width=20, anchor="w").pack(side=tk.LEFT)
    interp_var = tk.StringVar(value="linear")
    interp_menu = tk.OptionMenu(interp_frame, interp_var,
                                "linear", "nearestNeighbor", "bSpline", "gaussian")
    interp_menu.config(width=16)
    interp_menu.pack(side=tk.LEFT)
    tk.Label(interp_frame,
             text="  ← 'linear' matches the registration script's final pass",
             fg="grey").pack(side=tk.LEFT)

    # Spacing override
    spacing_frame = tk.LabelFrame(dialog, text="Voxel spacing  (Z, Y, X)  in microns",
                                  padx=10, pady=6)
    spacing_frame.pack(fill=tk.X, padx=18, pady=8)
    tk.Label(spacing_frame,
             text=f"Default (from registration script): "
                  f"{FORCE_SPACING[0]}, {FORCE_SPACING[1]}, {FORCE_SPACING[2]}",
             fg="grey").pack(anchor="w")
    override_var = tk.BooleanVar(value=False)
    tk.Checkbutton(spacing_frame, text="Override spacing:", variable=override_var).pack(anchor="w")

    sp_entry_frame = tk.Frame(spacing_frame)
    sp_entry_frame.pack(anchor="w", padx=20)
    sp_z_var = tk.StringVar(value=str(FORCE_SPACING[0]))
    sp_y_var = tk.StringVar(value=str(FORCE_SPACING[1]))
    sp_x_var = tk.StringVar(value=str(FORCE_SPACING[2]))
    for label, var in [("Z:", sp_z_var), ("Y:", sp_y_var), ("X:", sp_x_var)]:
        tk.Label(sp_entry_frame, text=label, width=3).pack(side=tk.LEFT)
        tk.Entry(sp_entry_frame, textvariable=var, width=12).pack(side=tk.LEFT, padx=2)

    # NIfTI output toggle
    nifti_frame = tk.Frame(dialog)
    nifti_frame.pack(fill=tk.X, padx=18, pady=(2, 0))
    save_nifti_var = tk.BooleanVar(value=False)
    tk.Checkbutton(
        nifti_frame,
        text="Also save .nii.gz  (preserves spacing natively; doubles disk usage)",
        variable=save_nifti_var,
    ).pack(anchor="w")

    result: dict = {"ok": False}

    def on_ok():
        spacing = FORCE_SPACING
        if override_var.get():
            try:
                spacing = (float(sp_z_var.get()), float(sp_y_var.get()), float(sp_x_var.get()))
            except ValueError:
                messagebox.showwarning("Bad spacing",
                                       "Spacing values must be numbers.", parent=dialog)
                return
        result.update({
            "ok":           True,
            "interpolator": interp_var.get(),
            "spacing":      spacing,
            "save_nifti":   save_nifti_var.get(),
        })
        dialog.destroy()

    def on_cancel():
        dialog.destroy()

    btn_frame = tk.Frame(dialog)
    btn_frame.pack(pady=(4, 14))
    tk.Button(btn_frame, text="OK",     width=10, command=on_ok).pack(side=tk.LEFT, padx=6)
    tk.Button(btn_frame, text="Cancel", width=10, command=on_cancel).pack(side=tk.LEFT, padx=6)

    dialog.wait_window()
    if not result.get("ok"):
        raise SystemExit("Options dialog cancelled.")
    return result


# ─────────────────────────────────────────────────────────────────────────────
# Axis normalisation  (mirrors load_image_array in registration script)
# ─────────────────────────────────────────────────────────────────────────────

def normalise_to_czyx(arr: np.ndarray) -> np.ndarray:
    """
    Replicate the registration script's axis normalisation.

    Rule:  if arr.shape[0] <= 4  → already (C, Z, Y, X)
           else                  → (Z, C, Y, X)  → move axis 1 to 0

    Returns (C, Z, Y, X) float32.
    """
    if arr.ndim != 4:
        raise ValueError(f"Expected 4D array, got ndim={arr.ndim}, shape={arr.shape}")
    img = arr.astype(np.float32)
    if img.shape[0] > 4:                  # (Z, C, Y, X) → (C, Z, Y, X)
        img = np.moveaxis(img, 1, 0)
    return img                            # (C, Z, Y, X)


def probe_n_channels(tif_path: str) -> int:
    """Return the number of channels in a 4D TIFF using the registration script's heuristic."""
    arr = tifffile.imread(tif_path)
    if arr.ndim != 4:
        raise ValueError(f"{tif_path}: expected 4D TIFF, got shape {arr.shape}")
    channel_axis = 0 if arr.shape[0] <= 4 else 1
    return arr.shape[channel_axis]


# ─────────────────────────────────────────────────────────────────────────────
# Transform matching
# ─────────────────────────────────────────────────────────────────────────────

def match_transforms(
    tif_path: str,
    all_transform_paths: list[str],
    duplicate_log: list[str] | None = None,
) -> list[str]:
    """
    Find all transform files (from the user-selected pool) that belong to
    this TIFF.  A transform belongs to the TIFF when its filename is:
        {tiff_stem}_transform_NN.nii.gz   or
        {tiff_stem}_transform_NN.mat

    Returns the matched paths sorted ASCENDING by NN, matching the order
    used in composed_per_image in the registration script's final pass:
        _transform_00  = forward warp field  (ANTs 1Warp)
        _transform_01  = affine              (ANTs 0GenericAffine)
        _transform_02  = shape-update field  (appended last)

    If multiple files match the same _NN index (e.g. duplicates across
    multiple registration-run folders), only the first is kept and the
    duplicates are reported via duplicate_log if provided.
    """
    stem    = Path(tif_path).stem
    pattern = re.compile(
        r"^" + re.escape(stem) + r"_transform_(\d+)\.(nii\.gz|mat)$"
    )
    by_index: dict[int, list[str]] = {}
    for tp in all_transform_paths:
        m = pattern.match(Path(tp).name)
        if m:
            idx = int(m.group(1))
            by_index.setdefault(idx, []).append(tp)

    chosen: list[tuple[int, str]] = []
    for idx in sorted(by_index.keys()):
        candidates = by_index[idx]
        chosen.append((idx, candidates[0]))
        if len(candidates) > 1 and duplicate_log is not None:
            duplicate_log.append(
                f"{Path(tif_path).name}  transform_{idx:02d}: "
                f"{len(candidates)} candidates; using\n"
                f"    {candidates[0]}\n"
                f"  shadowed: "
                + "; ".join(candidates[1:])
            )
    return [p for _, p in chosen]


# ─────────────────────────────────────────────────────────────────────────────
# Reference loading
# ─────────────────────────────────────────────────────────────────────────────

def load_reference(ref_path: str, spacing: tuple) -> ants.ANTsImage:
    """
    Load the atlas template as the ANTs fixed grid.

    The registration script built the fixed grid as:
        native_fixed = ants.from_numpy(np.zeros(native_shape), spacing=native_spacing)
    Using the actual template image here is equivalent (apply_transforms
    only reads the grid / spacing from fixed, not its intensities) and has
    the benefit that the output volumes are spatially aligned to the template
    for direct overlay in napari / ITK-SNAP.
    """
    suffix = Path(ref_path).suffix.lower()
    if suffix in (".nii", ".gz"):
        ref = ants.image_read(ref_path)
    elif suffix in (".tif", ".tiff"):
        arr = tifffile.imread(ref_path)
        # If multichannel take channel 0 (neuron / alignment channel)
        if arr.ndim == 4:
            arr = normalise_to_czyx(arr)[0]    # first channel, (Z, Y, X)
        ref = ants.from_numpy(arr.astype(np.float32), spacing=list(spacing))
    else:
        raise ValueError(f"Unsupported reference format '{suffix}' — use .tif or .nii(.gz)")
    return ref


# ─────────────────────────────────────────────────────────────────────────────
# Core transform application
# ─────────────────────────────────────────────────────────────────────────────

def warp_channel(
    channel_vol: np.ndarray,       # (Z, Y, X) float32
    transform_paths: list[str],
    reference: ants.ANTsImage,
    interpolator: str,
    spacing: tuple,
) -> np.ndarray:
    """Apply the composed ANTs transform list to one 3D channel volume."""
    moving = ants.from_numpy(channel_vol.copy(), spacing=list(spacing))
    warped = ants.apply_transforms(
        fixed=reference,
        moving=moving,
        transformlist=transform_paths,
        interpolator=interpolator,
        whichtoinvert=[False] * len(transform_paths),
    )
    return warped.numpy().astype(np.float32)


# ─────────────────────────────────────────────────────────────────────────────
# Output saving
# ─────────────────────────────────────────────────────────────────────────────

def save_warped(
    warped: np.ndarray,
    out_stem: str,
    output_dir: str,
    spacing: tuple,
    save_nifti: bool = False,
) -> None:
    """
    Save the warped volume as an ImageJ-compatible TIFF with voxel spacing
    embedded in the metadata.  Optionally also save as .nii.gz (preserves
    spacing natively and is the format downstream ANTs tools expect).
    """
    z_sp, y_sp, x_sp = spacing
    tif_out = os.path.join(output_dir, f"{out_stem}.tif")
    tifffile.imwrite(
        tif_out,
        warped,
        imagej=True,
        resolution=(1.0 / x_sp, 1.0 / y_sp),
        metadata={"spacing": z_sp, "unit": FORCE_UNIT, "axes": "ZYX"},
    )
    print(f"      → TIFF  : {os.path.basename(tif_out)}")

    if save_nifti:
        nii_out = os.path.join(output_dir, f"{out_stem}.nii.gz")
        img = ants.from_numpy(warped.astype(np.float32), spacing=list(spacing))
        ants.image_write(img, nii_out)
        print(f"      → NIfTI : {os.path.basename(nii_out)}")


# ─────────────────────────────────────────────────────────────────────────────
# Main
# ─────────────────────────────────────────────────────────────────────────────

def main():
    root = tk.Tk()
    root.withdraw()

    # ── 1a. TIFF directories ──────────────────────────────────────────────────
    tif_dirs = ask_directories(
        "Select TIFF directories",
        "Add one or more directories that contain your masked_padded TIFFs.\n\n"
        f"Only TIFFs whose stem ends in '{INPUT_TIFF_SUFFIX}' are considered "
        "inputs (everything else — raw stacks, intermediates, previously-"
        "warped outputs — is silently skipped).\n\n"
        "Click Cancel in the directory picker when you're done adding.",
    )
    print(f"\nTIFF directories ({len(tif_dirs)}):")
    for d in tif_dirs:
        print(f"  {d}")

    tif_paths = collect_tiffs_from_dirs(tif_dirs)
    print(f"\nDiscovered {len(tif_paths)} candidate TIFF(s).")
    if not tif_paths:
        raise SystemExit("No TIFFs found in the selected directories.")

    # ── 1b. Transform directories ─────────────────────────────────────────────
    xform_dirs = ask_directories(
        "Select transform directories",
        "Now add the directories that contain the *_transform_00/01/02 files\n"
        "produced by vagus_groupwise_template_masked.py.\n\n"
        "Pick ONE canonical registration-run folder per timepoint — if you "
        "point at multiple folders that all contain transforms for the same "
        "image, the script will warn about duplicates and use the first one "
        "it finds, which is probably not what you want.\n\n"
        "Click Cancel in the directory picker when you're done adding.",
    )
    print(f"\nTransform directories ({len(xform_dirs)}):")
    for d in xform_dirs:
        print(f"  {d}")

    transform_paths = collect_transforms_from_dirs(xform_dirs)
    print(f"Discovered {len(transform_paths)} transform file(s).")
    if not transform_paths:
        raise SystemExit("No *_transform_NN.{nii.gz,mat} files found in the selected directories.")

    # ── 2. Reference atlas ────────────────────────────────────────────────────
    print("\nSelect reference atlas volume...")
    ref_path = filedialog.askopenfilename(
        title="Select atlas reference volume (.tif or .nii.gz)",
        filetypes=[("TIFF", "*.tif"), ("TIFF", "*.tiff"), ("NIfTI", "*.nii"), ("All files", "*")],
    )
    if not ref_path:
        raise SystemExit("No reference volume selected.")
    print(f"Reference: {ref_path}")

    # ── 3. Output folder ──────────────────────────────────────────────────────
    print("\nSelect output folder...")
    output_dir = filedialog.askdirectory(title="Select output folder for warped gene volumes")
    if not output_dir:
        raise SystemExit("No output folder selected.")
    os.makedirs(output_dir, exist_ok=True)
    print(f"Output folder: {output_dir}")

    # ── 4. Gene list and combo detection ──────────────────────────────────────
    gene_list = ask_gene_list(root)
    print(f"\nSearching for genes: {gene_list}")

    combo_files: dict[tuple[str, str], list[str]] = {}
    tifs_with_no_combo: list[str] = []
    for tp in tif_paths:
        stem   = Path(tp).stem
        combos = detect_combos(stem, gene_list)
        if not combos:
            tifs_with_no_combo.append(tp)
            continue
        for c in combos:
            combo_files.setdefault(c, []).append(tp)

    if tifs_with_no_combo:
        warn = (
            f"{len(tifs_with_no_combo)} TIFF(s) had no detectable "
            "(gene, timepoint) match and will be skipped:\n\n"
            + "\n".join(f"  • {os.path.basename(p)}"
                        for p in tifs_with_no_combo[:10])
            + ("\n  …" if len(tifs_with_no_combo) > 10 else "")
        )
        print("WARNING: " + warn)
        messagebox.showwarning("No gene/timepoint detected", warn)

    if not combo_files:
        raise SystemExit("ERROR: No (gene, timepoint) combinations detected in any TIFF.")

    print(f"\nDetected {len(combo_files)} (gene × timepoint) combination(s):")
    for combo, files in sorted(combo_files.items()):
        print(f"  {combo[0]:12s}  {combo[1]:8s}  → {len(files)} file(s)")

    # ── 5. Channel assignment + options ───────────────────────────────────────
    n_channels = probe_n_channels(tif_paths[0])
    combo_summary = {c: len(fs) for c, fs in combo_files.items()}
    channel_for_combo = ask_combo_channels(root, combo_summary, n_channels)
    options = ask_options_dialog(root)

    spacing      = options["spacing"]
    interpolator = options["interpolator"]
    save_nifti   = options["save_nifti"]

    # ── Print configuration ───────────────────────────────────────────────────
    print(f"\n{'═' * 64}")
    print("Configuration")
    print("═" * 64)
    print(f"  TIFF directories  : {len(tif_dirs)}")
    print(f"  Transform dirs    : {len(xform_dirs)}")
    print(f"  TIFFs discovered  : {len(tif_paths)}")
    print(f"  Transforms pool   : {len(transform_paths)} files")
    print(f"  Reference         : {os.path.basename(ref_path)}")
    print(f"  Output folder     : {output_dir}")
    print(f"  Genes searched    : {gene_list}")
    print(f"  Combos detected   : {len(combo_files)}")
    for combo, ch in sorted(channel_for_combo.items()):
        print(f"      {combo[0]:12s}  {combo[1]:8s} → channel {ch}")
    print(f"  Axis convention   : shape[0] <= 4 → C,Z,Y,X  else  Z,C,Y,X  (matches reg. script)")
    print(f"  Voxel spacing     : Z={spacing[0]}, Y={spacing[1]}, X={spacing[2]} {FORCE_UNIT}")
    print(f"  Interpolator      : {interpolator}")
    print(f"  Save NIfTI        : {save_nifti}")
    print(f"  Transform order   : ascending (00 → 01 → 02, matching reg. script final pass)")
    print()

    # ── Load reference ────────────────────────────────────────────────────────
    print("Loading reference atlas …")
    reference = load_reference(ref_path, spacing)
    print(f"  Shape: {reference.shape}   Spacing: {reference.spacing}\n")

    # ── Build per-TIFF work list (only TIFFs with combos AND transforms) ──────
    work:           list[tuple[str, list[str], list[tuple[str, str]]]] = []
    no_xform:       list[str] = []
    duplicate_log:  list[str] = []
    for tp in tif_paths:
        stem   = Path(tp).stem
        combos = detect_combos(stem, gene_list)
        if not combos:
            continue
        transforms = match_transforms(tp, transform_paths, duplicate_log)
        if not transforms:
            no_xform.append(tp)
            continue
        work.append((tp, transforms, combos))

    if no_xform:
        msg = (
            f"{len(no_xform)} TIFF(s) with detected combos had no matching "
            "transform files and will be skipped:\n\n"
            + "\n".join(f"  • {os.path.basename(p)}" for p in no_xform[:10])
            + ("\n  …" if len(no_xform) > 10 else "")
        )
        print("WARNING: " + msg)
        messagebox.showwarning("Unmatched TIFFs", msg)

    if duplicate_log:
        head = duplicate_log[:6]
        more = len(duplicate_log) - len(head)
        msg = (
            f"{len(duplicate_log)} TIFF(s) had multiple candidate transform "
            "files at the same _NN index — most likely because more than one "
            "registration-run folder is in the transform-directory pool.\n"
            "The first match in scan order was used for each; the others "
            "were ignored.  If that's wrong, re-run with only ONE registration "
            "folder per timepoint.\n\nExamples:\n\n"
            + "\n".join(f"  • {e}" for e in head)
            + (f"\n  … and {more} more" if more > 0 else "")
        )
        print("WARNING: " + msg)
        messagebox.showwarning("Duplicate transforms", msg)

    if not work:
        raise SystemExit("ERROR: No TIFFs survived combo + transform matching. Nothing to do.")

    total_planned = sum(len(combos) for _, _, combos in work)
    print(f"Planned: {total_planned} warps across {len(work)} TIFF(s). Starting…\n")

    # ── Process ───────────────────────────────────────────────────────────────
    failed:     list[str] = []
    start_time = datetime.datetime.now()

    for file_idx, (tif_path, transforms, combos) in enumerate(work, 1):
        t_file_start = datetime.datetime.now()
        print(f"{'─' * 64}")
        print(f"[{file_idx}/{len(work)}]  {os.path.basename(tif_path)}")
        print(f"  Combos in this file: "
              + ", ".join(f"{g}@{tp}→ch{channel_for_combo[(g, tp)]}"
                          for g, tp in combos))
        print(f"  Transforms ({len(transforms)}):")
        for t in transforms:
            print(f"    {os.path.basename(t)}")

        # Load and axis-normalise to (C, Z, Y, X)
        try:
            raw  = tifffile.imread(tif_path)
            czyx = normalise_to_czyx(raw)
        except Exception as exc:
            print(f"  ERROR reading TIFF: {exc}  — skipping.")
            failed.append(os.path.basename(tif_path))
            continue

        print(f"  Raw shape: {raw.shape}  →  normalised (C,Z,Y,X): {czyx.shape}")

        # One warp per (gene, timepoint) combo present in this image
        for gene, tp in combos:
            ch_idx = channel_for_combo[(gene, tp)]
            print(f"\n  {gene} @ {tp}  → channel {ch_idx}")
            try:
                if ch_idx >= czyx.shape[0]:
                    raise IndexError(
                        f"channel {ch_idx} out of range — this TIFF has "
                        f"only {czyx.shape[0]} channels"
                    )
                vol = czyx[ch_idx]    # (Z, Y, X)
                print(f"    Extracted  shape={vol.shape}  "
                      f"min={vol.min():.1f}  max={vol.max():.1f}  mean={vol.mean():.2f}")

                warped = warp_channel(vol, transforms, reference, interpolator, spacing)
                print(f"    Warped     shape={warped.shape}  "
                      f"min={warped.min():.1f}  max={warped.max():.1f}")

                # Output filename:  {tiff_stem}__{gene}_warped.tif
                # Downstream KDE script recovers timepoint from {tiff_stem}.
                out_stem = f"{Path(tif_path).stem}__{gene}_warped"
                save_warped(warped, out_stem, output_dir, spacing, save_nifti)

            except Exception as exc:
                import traceback
                print(f"    ERROR: {exc}")
                traceback.print_exc()
                failed.append(f"{os.path.basename(tif_path)}  {gene}@{tp} (ch{ch_idx})")

        elapsed = datetime.datetime.now() - t_file_start
        print(f"\n  File done in {elapsed}")

    # ── Summary ───────────────────────────────────────────────────────────────
    total_time = datetime.datetime.now() - start_time
    total_ok   = total_planned - len(failed)

    print(f"\n{'═' * 64}")
    print(f"Finished.  {total_ok}/{total_planned} channel volume(s) warped successfully.")
    print(f"Total runtime: {total_time}")
    if failed:
        print(f"\nFailed ({len(failed)}):")
        for f in failed:
            print(f"  ✗  {f}")
    print(f"\nOutput folder: {output_dir}")

    summary = (
        f"{total_ok}/{total_planned} channel volumes warped successfully.\n\n"
        f"Output folder:\n{output_dir}\n\n"
        f"Total runtime: {total_time}"
    )
    if failed:
        summary += f"\n\nFailed ({len(failed)}):\n" + "\n".join(f"  • {f}" for f in failed)
    messagebox.showinfo("Done", summary)


if __name__ == "__main__":
    main()
