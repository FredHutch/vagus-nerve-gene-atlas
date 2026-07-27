#!/Users/vsikora/mamba/envs/napari-env/bin/python
"""
vagus_centroid_pad.py

Cross-experiment centroid-guided Z padding for vagus summary volume.

Workflow:
1. User selects one or more source directories (one at a time, loop until done)
2. User selects a single output directory for all padded files
3. Discovers _holefilled.{tif,tiff,h5,hdf5} / _masked.tif pairs across ALL
   source directories.  Both mask formats are supported transparently:
       • _holefilled.tif   — output of vagus_regionprops_filter_holefill_and_mask.py
       • _holefilled.h5    — output of the original vagus_holefill_and_mask.py
   The Z centroid is computed from whichever mask file is present, but only
   the paired _masked.tif is padded and saved.
4. Determines target Z depth = longest stack across all experiments
5. Pads each _masked.tif to target Z, anchored by centroid so the vagus sits
   at a consistent relative Z position across all specimens
6. Saves padded TIFFs to output directory, prefixed with source directory name
   to prevent filename collisions across experiments

macOS resource-fork sidecars (filenames starting with '._') are skipped at
both the mask-discovery and TIFF-matching steps.

Output naming convention:
    {source_dir_name}__{base_name}_masked_padded.tif
    (double underscore separates source prefix from filename)

Dependencies:
    pip install h5py numpy scipy tifffile
    (all should already be in your napari-env)
"""

import h5py
import numpy as np
from scipy.ndimage import center_of_mass
from pathlib import Path
import tifffile
import tkinter as tk
from tkinter import filedialog, messagebox
import sys


# ── Configuration ─────────────────────────────────────────────────────────────

H5_DATASET_PATH     = "exported_data"           # legacy HDF5 mask format
MASK_SUFFIX         = "_holefilled"             # identifies mask files (used for centroid only)
MASK_EXTENSIONS     = [".tif", ".tiff", ".h5", ".hdf5"]   # search order; .tif first
TIFF_SUFFIX         = "_masked"                 # identifies paired TIFF files (the actual output)
TIFF_EXTENSIONS     = [".tif", ".tiff"]
SEG_SUFFIX_TO_STRIP = "_Simple Segmentation"    # stripped by holefill script when naming TIFFs


# ── Directory selection ────────────────────────────────────────────────────────

def select_directories() -> list:
    """Loop, letting user add source directories one at a time until done."""
    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)

    directories = []
    while True:
        directory = filedialog.askdirectory(
            title=f"Select source directory ({len(directories)} selected so far"
                  " — cancel when done)"
        )
        if not directory:
            if not directories:
                messagebox.showerror(
                    "No directories selected",
                    "Please select at least one directory."
                )
                continue
            break
        p = Path(directory)
        if p in directories:
            messagebox.showwarning("Duplicate", f"Already added:\n{p}")
        else:
            directories.append(p)
            print(f"  Added: {p}")
            again = messagebox.askyesno(
                "Add another?",
                f"{len(directories)} director(ies) selected.\n"
                "Add another source directory?"
            )
            if not again:
                break

    root.destroy()
    return directories


def select_output_directory() -> Path:
    """Let user select a single output directory."""
    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    directory = filedialog.askdirectory(
        title="Select output directory for padded TIFFs"
    )
    root.destroy()
    if not directory:
        print("No output directory selected. Exiting.")
        sys.exit(0)
    return Path(directory)


# ── File discovery ─────────────────────────────────────────────────────────────

def find_pairs(source_dirs: list) -> list:
    """
    Scan all source directories for mask files matching *_holefilled.*
    (any of the extensions in MASK_EXTENSIONS).  For each mask, look for a
    matching _masked.tif in the same directory.  Warns but does not skip
    files missing a TIFF — they are flagged later.

    macOS '._' resource-fork sidecars are filtered out at every step.
    """
    records = []

    for src_dir in source_dirs:
        # Collect mask candidates across all supported extensions, dedup by
        # base_name (so we don't double-count when both .tif and .h5 exist
        # for the same acquisition — prefer the first MASK_EXTENSIONS entry).
        mask_files_by_base: dict[str, Path] = {}
        for ext in MASK_EXTENSIONS:
            for f in sorted(src_dir.glob(f"*{ext}")):
                if f.name.startswith("._"):
                    continue
                if MASK_SUFFIX not in f.stem:
                    continue
                base_name = f.stem.replace(MASK_SUFFIX, "")
                # First match wins (extension priority order)
                if base_name not in mask_files_by_base:
                    mask_files_by_base[base_name] = f

        if not mask_files_by_base:
            print(f"  WARNING: No *{MASK_SUFFIX}.{{tif,tiff,h5,hdf5}} files "
                  f"found in {src_dir.name}")
            continue

        for base_name, mask_path in sorted(mask_files_by_base.items()):
            # The holefill script also stripped "_Simple Segmentation" when
            # naming the masked TIFF, so look for the shorter stem.
            tiff_base = base_name.replace(SEG_SUFFIX_TO_STRIP, "")

            tiff_path = None
            for ext in TIFF_EXTENSIONS:
                candidate = src_dir / (tiff_base + TIFF_SUFFIX + ext)
                if candidate.exists() and not candidate.name.startswith("._"):
                    tiff_path = candidate
                    break

            records.append({
                "src_dir":    src_dir,
                "src_prefix": src_dir.name,
                "base_name":  base_name,
                "mask_path":  mask_path,    # .tif/.tiff/.h5/.hdf5
                "tiff_path":  tiff_path,    # None if not found
            })

    return records


# ── Loading ────────────────────────────────────────────────────────────────────

def load_mask(mask_path: Path) -> np.ndarray:
    """
    Load a hole-filled mask from either format and return a boolean (Z, Y, X)
    array.  Dispatches on extension:
        .tif / .tiff  →  tifffile.imread (output of vagus_regionprops_…)
        .h5  / .hdf5  →  h5py read of the 'exported_data' dataset
                          (output of vagus_holefill_and_mask.py)
    """
    suffix = mask_path.suffix.lower()
    if suffix in (".tif", ".tiff"):
        data = tifffile.imread(str(mask_path))
    elif suffix in (".h5", ".hdf5"):
        with h5py.File(mask_path, "r") as f:
            if H5_DATASET_PATH not in f:
                raise KeyError(
                    f"Dataset '{H5_DATASET_PATH}' not found in {mask_path.name}. "
                    f"Available: {list(f.keys())}"
                )
            data = f[H5_DATASET_PATH][:]
    else:
        raise ValueError(f"Unsupported mask extension '{suffix}' "
                         f"for {mask_path.name}")
    return data.squeeze().astype(bool)


def get_z_centroid(mask: np.ndarray) -> float:
    """Return the Z centroid of the binary mask."""
    if not mask.any():
        raise ValueError("Mask is empty — no vagus voxels found.")
    z_centroid, _, _ = center_of_mass(mask)
    return z_centroid


# ── Padding ────────────────────────────────────────────────────────────────────

def compute_padding(current_z: int, z_centroid: float, target_z: int) -> tuple:
    """
    Distribute padding above and below proportionally to centroid position,
    so the vagus sits at a consistent relative Z across all specimens.
    Returns (pad_above, pad_below).
    """
    total_pad = max(0, target_z - current_z)
    if total_pad == 0:
        return 0, 0
    fraction_above = z_centroid / current_z
    pad_above = round(total_pad * fraction_above)
    pad_below = total_pad - pad_above
    return pad_above, pad_below


def pad_tiff_data(raw: np.ndarray, pad_above: int, pad_below: int) -> np.ndarray:
    """Pad a (Z, C, Y, X) array with zero slices above and below in Z."""
    if raw.ndim != 4:
        raise ValueError(f"Expected 4D array (Z, C, Y, X), got shape {raw.shape}")
    return np.pad(
        raw,
        pad_width=((pad_above, pad_below), (0, 0), (0, 0), (0, 0)),
        mode="constant",
        constant_values=0,
    )


# ── Saving ─────────────────────────────────────────────────────────────────────

def save_tiff(data: np.ndarray, out_path: Path, dtype):
    tifffile.imwrite(str(out_path), data.astype(dtype), imagej=True)


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    print("=== Cross-Experiment Vagus Centroid-Guided Z Padding ===\n")

    # 1. Select source directories
    print("Select source directories (cancel dialog when done adding):\n")
    source_dirs = select_directories()
    print(f"\n{len(source_dirs)} source director(ies) selected:")
    for d in source_dirs:
        print(f"  {d}")

    # 2. Select output directory
    print("\nNow select the output directory for padded TIFFs:")
    out_dir = select_output_directory()
    out_dir.mkdir(parents=True, exist_ok=True)
    print(f"Output directory: {out_dir}\n")

    # 3. Discover pairs
    print("Scanning for _holefilled.{tif,tiff,h5,hdf5} / _masked.tif pairs...\n")
    records = find_pairs(source_dirs)

    if not records:
        print("No valid files found. Exiting.")
        sys.exit(1)

    print(f"Found {len(records)} mask(s) across all experiments.\n")

    # 4. Pass 1 — load masks, compute centroids and Z depths
    print("Pass 1: Loading masks and computing Z centroids...\n")
    loaded = []

    for r in records:
        print(f"  [{r['src_prefix']}]  {r['mask_path'].name}")
        try:
            mask       = load_mask(r["mask_path"])
            z_centroid = get_z_centroid(mask)
            r["z_depth"]    = mask.shape[0]
            r["z_centroid"] = z_centroid
            tiff_note = (
                f"TIFF: {r['tiff_path'].name}"
                if r["tiff_path"]
                else "WARNING: no matching _masked TIFF — will be skipped"
            )
            print(f"    Shape: {mask.shape}  |  Z centroid: {z_centroid:.2f}  |  {tiff_note}")
            loaded.append(r)
        except Exception as e:
            print(f"    ERROR: {e}")

    if not loaded:
        print("\nNo files loaded successfully. Exiting.")
        sys.exit(1)

    # 5. Determine target Z depth across ALL experiments
    target_z = max(r["z_depth"] for r in loaded)
    print(f"\nTarget Z depth (longest stack across all experiments): {target_z} slices\n")

    # 6. Pass 2 — pad TIFFs and save
    print("Pass 2: Padding and saving TIFFs...\n")
    print(f"{'Source':<28} {'Base name':<42} {'Z':>4} {'Ctr':>6} {'↑':>4} {'↓':>4}  Status")
    print("-" * 105)

    for r in loaded:
        prefix     = r["src_prefix"]
        base_name  = r["base_name"]
        z_centroid = r["z_centroid"]
        current_z  = r["z_depth"]
        tiff_path  = r["tiff_path"]

        pad_above, pad_below = compute_padding(current_z, z_centroid, target_z)

        if not tiff_path:
            print(
                f"{prefix:<28} {base_name:<42} {current_z:>4} "
                f"{z_centroid:>6.1f} {pad_above:>4} {pad_below:>4}  "
                "SKIPPED — no _masked TIFF found"
            )
            continue

        out_tiff_name = f"{prefix}__{base_name}{TIFF_SUFFIX}_padded.tif"
        out_tiff_path = out_dir / out_tiff_name

        try:
            raw_tiff    = tifffile.imread(str(tiff_path))
            padded_tiff = pad_tiff_data(raw_tiff, pad_above, pad_below)
            assert padded_tiff.shape[0] == target_z, \
                f"Padding error: expected {target_z}, got {padded_tiff.shape[0]}"
            save_tiff(padded_tiff, out_tiff_path, raw_tiff.dtype)
            status = f"saved  →  {out_tiff_name}"
        except Exception as e:
            status = f"ERROR: {e}"

        print(
            f"{prefix:<28} {base_name:<42} {current_z:>4} "
            f"{z_centroid:>6.1f} {pad_above:>4} {pad_below:>4}  {status}"
        )

    print(f"\n=== Done ===")
    print(f"All padded TIFFs saved to: {out_dir}")
    print(f"Target Z depth applied:    {target_z} slices")
    print(f"Output files prefixed:     {{source_dir_name}}__{{filename}}")


if __name__ == "__main__":
    main()
