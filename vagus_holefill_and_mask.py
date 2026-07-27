#!/Users/vsikora/mamba/envs/napari-env/bin/python
"""
vagus_holefill_and_mask.py

Workflow:
1. User selects a directory of ilastik-output HDF5 segmentation files
2. Extracts the vagus mask (label == 1, i.e. class index 0)
3. Applies binary closing to fill minor holes
4. Saves hole-filled mask as _holefilled.h5 in the same directory
5. Optionally finds matching 4D .tif raw images and applies the mask (AND)
   saving masked TIFFs as _masked.tif in the same directory

Dependencies:
    pip install h5py numpy scikit-image tifffile tkinter
"""

import h5py
import numpy as np
import tifffile
from skimage.morphology import closing, ball
from pathlib import Path
import tkinter as tk
from tkinter import filedialog
import sys


# ── Configuration ─────────────────────────────────────────────────────────────

# Internal HDF5 dataset path — default for ilastik Simple Segmentation exports
H5_DATASET_PATH = "exported_data"

# Binary closing radius in voxels — increase for larger holes
CLOSING_RADIUS = 3

# Vagus label value in ilastik output (class 1 = index 0 in ilastik's 1-based labeling)
VAGUS_LABEL_VALUE = 1

# Set to True to also apply the mask to matching raw .tif files
APPLY_MASK_TO_RAW = True

# How to match raw TIFFs to segmentation files:
# e.g. "2_488-0.5-3_561-3-5_638-3-5.tif" matches
#      "2_488-0.5-3_561-3-5_638-3-5_Simple Segmentation.h5"
# The script strips everything from "_Simple Segmentation" onward to find the base name
SEG_SUFFIX_TO_STRIP = "_Simple Segmentation"  # adjust if your naming differs


# ── Directory selection ────────────────────────────────────────────────────────

def select_directory() -> Path:
    root = tk.Tk()
    root.withdraw()
    root.attributes("-topmost", True)
    directory = filedialog.askdirectory(title="Select directory containing ilastik HDF5 segmentation files")
    root.destroy()
    if not directory:
        print("No directory selected. Exiting.")
        sys.exit(0)
    return Path(directory)


# ── Core processing ────────────────────────────────────────────────────────────

def load_segmentation(h5_path: Path) -> np.ndarray:
    """Load ilastik Simple Segmentation from HDF5, return squeezed uint32 array."""
    with h5py.File(h5_path, "r") as f:
        if H5_DATASET_PATH not in f:
            available = list(f.keys())
            raise KeyError(f"Dataset '{H5_DATASET_PATH}' not found in {h5_path.name}. "
                           f"Available keys: {available}")
        data = f[H5_DATASET_PATH][:]
    return data.squeeze()  # drop singleton T or C dims -> (Z, Y, X)


def extract_vagus_mask(seg: np.ndarray) -> np.ndarray:
    """Extract binary mask for the vagus label."""
    return (seg == VAGUS_LABEL_VALUE)


def fill_holes(binary_mask: np.ndarray, radius: int = CLOSING_RADIUS) -> np.ndarray:
    """Apply 3D binary closing to fill minor holes in the mask."""
    structuring_element = ball(radius)
    return closing(binary_mask, structuring_element)


def save_holefilled_h5(filled_mask: np.ndarray, out_path: Path):
    """Save the filled binary mask as uint8 HDF5."""
    with h5py.File(out_path, "w") as f:
        f.create_dataset(
            H5_DATASET_PATH,
            data=filled_mask.astype(np.uint8),
            compression="gzip",
            compression_opts=4,
        )


def find_matching_tiff(seg_path: Path, tiff_dir: Path) -> Path | None:
    """
    Try to find the raw TIFF matching a segmentation file.
    Strips SEG_SUFFIX_TO_STRIP from the stem to recover the base acquisition name.
    """
    stem = seg_path.stem  # e.g. "2_488-0.5-3_Simple Segmentation"
    if SEG_SUFFIX_TO_STRIP in stem:
        base_name = stem.split(SEG_SUFFIX_TO_STRIP)[0]
    else:
        base_name = stem

    # Try common TIFF extensions
    for ext in [".tif", ".tiff"]:
        candidate = tiff_dir / (base_name + ext)
        if candidate.exists():
            return candidate

    return None


def apply_mask_to_tiff(tiff_path: Path, filled_mask: np.ndarray, out_path: Path):
    """
    Load a 4D TIFF (C, Z, Y, X) or (Z, Y, X), apply binary AND with the vagus mask,
    and save result.
    """
    raw = tifffile.imread(str(tiff_path))
    print(f"    Raw TIFF shape: {raw.shape}, dtype: {raw.dtype}")

    mask_3d = filled_mask.astype(bool)

    if raw.ndim == 4:
        # Axis order is (Z, C, Y, X) — broadcast mask across C axis
        # mask_3d is (Z, Y, X), expand to (Z, 1, Y, X) to broadcast over C
        if raw.shape[0] == mask_3d.shape[0] and raw.shape[2:] == mask_3d.shape[1:]:
            masked = raw * mask_3d[:, np.newaxis, :, :]
        else:
            raise ValueError(
                f"Shape mismatch: mask {mask_3d.shape} vs TIFF {raw.shape}. "
                "Expected TIFF shape (Z, C, Y, X)."
            )
    elif raw.ndim == 3:
        if raw.shape != mask_3d.shape:
            raise ValueError(
                f"Shape mismatch: mask {mask_3d.shape} vs TIFF {raw.shape}"
            )
        masked = raw * mask_3d
    else:
        raise ValueError(f"Unexpected TIFF dimensionality: {raw.ndim}D")

    tifffile.imwrite(str(out_path), masked.astype(raw.dtype), imagej=True)


# ── Main ───────────────────────────────────────────────────────────────────────

def main():
    print("=== Vagus Hole-Fill & Mask Script ===\n")

    seg_dir = select_directory()
    print(f"Selected directory: {seg_dir}\n")

    h5_files = sorted(seg_dir.glob("*.h5")) + sorted(seg_dir.glob("*.hdf5"))

    if not h5_files:
        print("No .h5 or .hdf5 files found in selected directory. Exiting.")
        sys.exit(0)

    print(f"Found {len(h5_files)} HDF5 file(s) to process.\n")

    for h5_path in h5_files:
        print(f"Processing: {h5_path.name}")

        # 1. Load segmentation
        try:
            seg = load_segmentation(h5_path)
        except Exception as e:
            print(f"  ERROR loading {h5_path.name}: {e}\n")
            continue

        print(f"  Segmentation shape: {seg.shape}, dtype: {seg.dtype}")
        print(f"  Unique labels found: {np.unique(seg)}")

        # 2. Extract vagus binary mask
        mask = extract_vagus_mask(seg)
        voxel_count = mask.sum()
        print(f"  Vagus voxels before closing: {voxel_count:,}")

        if voxel_count == 0:
            print(f"  WARNING: No voxels found with label {VAGUS_LABEL_VALUE}. "
                  "Check VAGUS_LABEL_VALUE in config.\n")
            continue

        # 3. Fill holes with binary closing
        print(f"  Applying binary closing (radius={CLOSING_RADIUS} voxels)...")
        filled = fill_holes(mask)
        filled_count = filled.sum()
        print(f"  Vagus voxels after closing:  {filled_count:,} "
              f"(+{filled_count - voxel_count:,} filled)")

        # 4. Save hole-filled HDF5
        out_h5 = seg_dir / (h5_path.stem + "_holefilled.h5")
        save_holefilled_h5(filled, out_h5)
        print(f"  Saved: {out_h5.name}")

        # 5. Optionally apply mask to matching raw TIFF
        if APPLY_MASK_TO_RAW:
            tiff_path = find_matching_tiff(h5_path, seg_dir)
            if tiff_path:
                out_tiff = seg_dir / (tiff_path.stem + "_masked.tif")
                print(f"  Applying mask to: {tiff_path.name}")
                try:
                    apply_mask_to_tiff(tiff_path, filled, out_tiff)
                    print(f"  Saved masked TIFF: {out_tiff.name}")
                except Exception as e:
                    print(f"  ERROR applying mask: {e}")
            else:
                print(f"  No matching TIFF found for {h5_path.name} "
                      f"(expected base name after stripping '{SEG_SUFFIX_TO_STRIP}')")

        print()

    print("=== Done ===")


if __name__ == "__main__":
    main()
