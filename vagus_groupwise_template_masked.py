#!/Users/vsikora/mamba/envs/napari-env/bin/python
"""
vagus_groupwise_template_masked.py

Builds a groupwise iterative average template from multichannel 3D TIFF stacks
using ANTsPy — the same approach used to construct unbiased brain atlases
(ANTs, MNI152, Waxholm, Gubra, etc.).

Variant of vagus_groupwise_template.py with two changes targeting the
"bright halo / cloud around the consensus" artifact:

  1. FOREGROUND-MASKED REGISTRATION. A binary mask is derived from the union
     of all input alignment-channel nonzero regions (i.e. "wherever any
     specimen has vagus tissue"), dilated by 5 voxels for slack, and passed
     to every ants.registration() call as the fixed-image mask. ANTs then
     computes its similarity metric and SyN gradient only over foreground
     voxels instead of being polluted by mass zero-vs-zero matches. This
     focuses the optimizer on actual tissue alignment and typically tightens
     edge agreement across specimens.

  2. LINEAR INTERPOLATION in the final apply pass (was bSpline). bSpline
     overshoots at sharp edges by ~5-10%, which across N warped specimens
     accumulates into a faint positive halo just outside the consensus
     boundary. Linear interpolation is artifact-free at the cost of slight
     fine-structure blurring — fine tradeoff for nucleus-scale registration.

Design notes:
  - SINGLE-PROCESS, SERIAL. No multiprocessing Pool, no worker spawning.
    Slower per-iteration than a parallel version, but immune to the
    macOS / multiprocessing failure modes (stray SIGINT to workers,
    BrokenProcessPool, etc.) that can wedge a long run mid-flight.
  - ITK uses every CPU core for each individual registration's internal
    threading, so each registration is as fast as it can be on this hardware.
  - Registration is performed at a DOWNSAMPLED resolution for speed.
  - The final multichannel template is built at NATIVE resolution by
    applying the downsampled transforms to full-resolution images via
    linear interpolation. Transforms are in physical units (microns),
    so they apply correctly across resolutions.

Approach (mirrors ANTs antsMultivariateTemplateConstruction2.sh):
  For each iteration:
    1. Register every image to the current template, restricted to the
       foreground mask (one image at a time)
    2. Average all warped images → new template candidate
    3. Apply shape update: average the deformation fields, invert, and warp
       the template back toward unbiased average space
    4. Updated template becomes the fixed target for the next iteration

  After the final iteration:
    - For each image, load at FULL resolution
    - Apply (last iteration's transforms + shape update field) with linear
      interpolation to every channel, accumulating into a running mean
    - Result is the multichannel template at native resolution
    - Per-image composed transforms are saved for later use (e.g. label warping)

Registration type guide:
    Rigid    — rotation + translation only. Fast. Same-prep specimens.
    Affine   — adds scaling + shear. Good first-pass or quick template.
    SyN      — non-linear diffeomorphic. Recommended for atlas work.
    SyNCC    — SyN with cross-correlation metric. Best quality, slowest.

Per-iteration registration:
    The user-selected reg_type is applied every iteration. ANTsPy's SyN/SyNCC
    presets internally chain Rigid → Affine → deformable on every call, so the
    linear warm-up happens inside each iteration automatically. This matches
    the canonical antsMultivariateTemplateConstruction2.sh behavior (uniform
    transformation type across template-update iterations).

Template sharpening:
    After averaging the warped images at each iteration, the template is
    Laplacian-sharpened via ants.iMath(..., "Sharpen") (ITK's
    LaplacianSharpeningImageFilter). This counters the blurring effect of
    averaging imperfectly-aligned content — without it, the template trends
    progressively blurrier across iterations. Mirrors the ANTs script's
    SHARPENMETHOD=1 default, applied inside its summarizeimageset call.

Output:
    {output_name}.tif              — multichannel template (Z,C,Y,X) at NATIVE res
    {output_name}_intermediates/   — single-channel template per iteration
                                     (at downsampled registration resolution)
    {output_name}_transforms/      — per-image composed forward transforms
                                     (affine + warp + shape-update field, sorted)
    antspylog_run{N}.txt           — full run log

Dependencies:
    pip install antspyx tifffile numpy scikit-image scipy
"""

import os
import shutil
import tempfile
import datetime
import numpy as np
import tifffile
import tkinter as tk
from tkinter import filedialog, simpledialog, messagebox
from skimage.transform import downscale_local_mean
from scipy.ndimage import binary_dilation
import ants


# ── Performance ────────────────────────────────────────────────────────────────
# Single-process: give ITK every available core for its internal threading,
# so each individual registration runs as fast as the hardware allows.
os.environ["ITK_GLOBAL_DEFAULT_NUMBER_OF_THREADS"] = str(os.cpu_count())


# ── Voxel spacing configuration ───────────────────────────────────────────────
# FORCE_SPACING: hardcoded (Z, Y, X) voxel spacing in your imaging units.
# Set to None to fall back to (1.0, 1.0, 1.0) — i.e. treat axes as voxel units.
# (TIFF metadata is not consulted; spacing is too often stripped during
# preprocessing for that to be a reliable source.)
FORCE_SPACING = (0.9999284, 0.4549905, 0.4549905)  # (Z, Y, X) in microns
FORCE_UNIT    = "um"                                # written into output TIFF metadata

# ── Downsampling configuration ────────────────────────────────────────────────
# DOWNSAMPLE_XY_DEFAULT sets the DEFAULT offered in the runtime dialog — the user can
# override per-run. Downsampling XY by 2x cuts per-registration time by ~4x.
# Z is never downsampled (already coarser than XY in confocal stacks).
# The downsampled grid is used ONLY for the iteration loop; the final
# multichannel template is built at native resolution. With foreground
# masking (this script), higher-resolution registration is more affordable
# than it used to be because the metric only runs over tissue voxels.
DOWNSAMPLE_XY_DEFAULT = 2

# ── Foreground mask configuration ─────────────────────────────────────────────
# The mask is derived automatically from the union of all input alignment-channel
# nonzero regions (i.e. "wherever any specimen has tissue"), then dilated to
# give the optimizer slack at the foreground edge. Increase if you suspect
# real tissue extends past the initial union; decrease for tighter masks.
MASK_DILATION_VOXELS = 5


# ── GUI helpers ────────────────────────────────────────────────────────────────

def ask_choice(parent, title, prompt, choices, default=0):
    """Radio-button dialog returning the index of the chosen option."""
    dialog = tk.Toplevel(parent)
    dialog.title(title)
    dialog.grab_set()
    dialog.resizable(False, False)

    tk.Label(dialog, text=prompt, justify=tk.LEFT, wraplength=460).pack(
        padx=16, pady=(14, 6)
    )

    var = tk.IntVar(value=default)
    for i, (label, desc) in enumerate(choices):
        frame = tk.Frame(dialog)
        frame.pack(anchor="w", padx=20, pady=2)
        tk.Radiobutton(frame, variable=var, value=i).pack(side=tk.LEFT)
        tk.Label(frame, text=f"{label}  —  {desc}", justify=tk.LEFT).pack(side=tk.LEFT)

    result = [default]

    def on_ok():
        result[0] = var.get()
        dialog.destroy()

    tk.Button(dialog, text="OK", width=10, command=on_ok).pack(pady=(8, 14))
    dialog.wait_window()
    return result[0]


# ── Image loading ──────────────────────────────────────────────────────────────

def load_image_array(path, alignment_channel, downsample_xy):
    """
    Load a single 4D TIFF, axis-normalise to (C, Z, Y, X) float32, apply
    99th-percentile normalisation to the alignment channel only, and optionally
    XY-downsample. Used both for the iteration loop (downsampled) and the
    final pass (native resolution).
    """
    raw = tifffile.imread(path)
    if raw.ndim != 4:
        raise ValueError(
            f"Expected 4D (Z,C,Y,X) stack, got shape {raw.shape} for {path}"
        )
    # First dim <= 4 → (C,Z,Y,X); else (Z,C,Y,X)
    channel_axis = 0 if raw.shape[0] <= 4 else 1
    img = raw.astype(np.float32)
    if channel_axis == 1:
        img = np.moveaxis(img, 1, 0)  # → (C, Z, Y, X)

    # Percentile normalisation of alignment channel only
    ch = img[alignment_channel]
    nonzero = ch[ch > 0]
    if nonzero.size > 0:
        p99 = np.percentile(nonzero, 99)
        if p99 > 0:
            img[alignment_channel] = np.clip(ch / p99, 0, 1)

    if downsample_xy > 1:
        img = downscale_local_mean(
            img, factors=(1, 1, downsample_xy, downsample_xy)
        ).astype(np.float32)

    return img


# ── ANTs image helper ──────────────────────────────────────────────────────────

def to_ants(np_array, spacing):
    """Convert (Z, Y, X) float32 numpy array to ANTs image with spacing."""
    return ants.from_numpy(np_array.copy(), spacing=spacing)


# ── Shape update ──────────────────────────────────────────────────────────────

def shape_update(template, transforms_list, gradient_step):
    """
    Compute the average deformation field from all forward transforms, scale
    by -gradient_step, and warp the template by that field. Keeps the template
    geometrically unbiased — not drifting toward any one specimen.

    Returns (updated_template, field_path_or_None). field_path is the temp
    file holding the displacement field, needed by the final pass so it can
    compose this shape update with each per-image transform without
    re-registering. Returns None for affine/rigid (no displacement fields).
    """
    disp_fields = [
        t for t_list in transforms_list for t in t_list
        if t.endswith(".nii.gz") or t.endswith(".nii")
    ]

    if not disp_fields:
        return template, None

    field_arrays = [ants.image_read(p).numpy() for p in disp_fields]
    avg_field_np = np.mean(np.stack(field_arrays, axis=0), axis=0)
    avg_field_np *= -gradient_step

    avg_field_img = ants.from_numpy(
        avg_field_np,
        origin=template.origin,
        spacing=template.spacing,
        direction=template.direction,
        has_components=True,
    )

    fd, tmp_field = tempfile.mkstemp(suffix=".nii.gz", prefix="ants_shape_update_")
    os.close(fd)
    ants.image_write(avg_field_img, tmp_field)

    updated = ants.apply_transforms(
        fixed=template,
        moving=template,
        transformlist=[tmp_field],
        interpolator="linear",
    )

    return updated, tmp_field


# ── Cleanup of accumulated ANTs temp files ────────────────────────────────────

def cleanup_iteration_transforms(transforms_list):
    """
    Delete per-image transform files (and matching inverse warps) from a
    completed iteration. ANTs writes warp.nii.gz / inverseWarp.nii.gz /
    affine.mat into $TMPDIR per registration and never cleans them up itself.
    Without this, a long run accumulates ~125 MB per registration per iteration
    and eventually fills the temp filesystem — at which point ANTs's C code
    silently fails to write further transforms (printing to stderr but not
    raising), and the script either crashes later in tempfile.mkstemp or
    builds a corrupt template from missing displacement fields.

    Safe to call with None or an empty list.
    """
    if not transforms_list:
        return
    for tlist in transforms_list:
        for tfile in tlist:
            if os.path.exists(tfile):
                try:
                    os.remove(tfile)
                except OSError:
                    pass
            # If this is a forward warp, also delete the matching inverse warp
            # that ANTs wrote alongside it (not part of fwdtransforms, so it
            # wouldn't otherwise be cleaned up).
            for fwd_suffix, inv_suffix in (
                ("1Warp.nii.gz", "1InverseWarp.nii.gz"),
                ("1Warp.nii",    "1InverseWarp.nii"),
            ):
                if tfile.endswith(fwd_suffix):
                    inv = tfile[: -len(fwd_suffix)] + inv_suffix
                    if os.path.exists(inv):
                        try:
                            os.remove(inv)
                        except OSError:
                            pass
                    break


# ── TIFF saving helper ────────────────────────────────────────────────────────

def save_template_tiff(
    np_array_czyx, path, original_dtype, x_spacing, y_spacing, z_spacing, unit
):
    """Rescale intensities per channel, convert to original dtype, save as ImageJ TIFF."""
    out = np_array_czyx.copy()
    for c in range(out.shape[0]):
        ch = np.clip(out[c], 0, None)
        if ch.max() > 0:
            if np.issubdtype(original_dtype, np.integer):
                ch = ch / ch.max() * np.iinfo(original_dtype).max
            else:
                ch = ch / ch.max()
        out[c] = ch
    output_array = np.moveaxis(out, 0, 1)  # (C,Z,Y,X) → (Z,C,Y,X)
    os.makedirs(os.path.dirname(path) or ".", exist_ok=True)
    tifffile.imwrite(
        path,
        output_array.astype(original_dtype),
        imagej=True,
        resolution=(1.0 / x_spacing, 1.0 / y_spacing),
        metadata={"spacing": z_spacing, "unit": unit, "axes": "ZCYX"},
    )


# ── Main ──────────────────────────────────────────────────────────────────────

def main():
    root = tk.Tk()
    root.withdraw()

    # ── File selection ─────────────────────────────────────────────────────────
    print("Select input TIFFs for groupwise template construction...")
    image_paths = filedialog.askopenfilenames(
        title="Select padded masked TIFF files",
        filetypes=[("TIFF files", "*.tif *.tiff")],
    )
    if not image_paths:
        raise SystemExit("No images selected.")
    image_paths = list(image_paths)
    if len(image_paths) < 3:
        messagebox.showerror(
            "Too few images",
            "Groupwise registration requires at least 3 images.\n"
            "Fewer than 3 produces a template biased toward very few specimens.",
        )
        raise SystemExit("At least 3 images required.")
    print(f"{len(image_paths)} images selected.\n")

    print("Select output file location and name...")
    output_template_path = filedialog.asksaveasfilename(
        title="Save groupwise template as",
        defaultextension=".tif",
        filetypes=[("TIFF files", "*.tif")],
    )
    if not output_template_path:
        raise SystemExit("No output path specified.")

    intermediates_dir = os.path.splitext(output_template_path)[0] + "_intermediates"
    os.makedirs(intermediates_dir, exist_ok=True)
    print(f"Intermediate templates will be saved to: {intermediates_dir}\n")

    # ── Native voxel spacing ──────────────────────────────────────────────────
    # Registration spacing is computed AFTER the downsample dialog below.
    if FORCE_SPACING is not None:
        native_spacing = FORCE_SPACING
        unit           = FORCE_UNIT
        spacing_source = "forced"
    else:
        native_spacing = (1.0, 1.0, 1.0)
        unit           = ""
        spacing_source = "default (1, 1, 1)"
    z_spacing, y_spacing_native, x_spacing_native = native_spacing
    print(f"Native voxel spacing ({spacing_source}): "
          f"Z={z_spacing}, Y={y_spacing_native}, X={x_spacing_native} {unit}\n")

    # ── Registration parameters ────────────────────────────────────────────────
    reg_type_idx = ask_choice(
        root,
        "Registration Type",
        "Select registration type (applied every iteration):\n"
        "(ANTsPy's SyN/SyNCC presets internally chain Rigid → Affine → deformable "
        "on every call, so the linear warm-up happens inside each iteration. For "
        "atlas-quality groupwise registration, SyN or SyNCC is strongly recommended.)",
        choices=[
            ("Rigid",  "rotation + translation only — very fast, minimal shape correction"),
            ("Affine", "adds scaling + shear — good quick template or pre-alignment"),
            ("SyN",    "non-linear diffeomorphic — recommended for atlas building"),
            ("SyNCC",  "SyN + cross-correlation metric — best quality, slowest"),
        ],
        default=2,  # SyN
    )
    reg_types = ["Rigid", "Affine", "SyN", "SyNCC"]
    reg_type  = reg_types[reg_type_idx]

    # ── Downsampling for registration ─────────────────────────────────────────
    # With foreground masking, ANTs computes the metric only over tissue
    # voxels, so higher-resolution registration is much less expensive than
    # without a mask. User chooses the tradeoff.
    ds_choices    = [
        ("1×  (native)", "slowest, most precise — full registration resolution"),
        ("2×",           "recommended — ~4× faster, minimal quality loss at nucleus scale"),
        ("4×",           "fastest — ~16× faster, loses fine detail"),
    ]
    ds_factors    = [1, 2, 4]
    ds_default_ix = ds_factors.index(DOWNSAMPLE_XY_DEFAULT) if DOWNSAMPLE_XY_DEFAULT in ds_factors else 1
    ds_idx = ask_choice(
        root,
        "Registration Resolution",
        "How aggressively to downsample XY for registration?\n"
        "(Output template is always built at native resolution regardless of choice.)",
        choices=ds_choices,
        default=ds_default_ix,
    )
    downsample_xy = ds_factors[ds_idx]

    n_iterations = simpledialog.askinteger(
        "Iterations",
        "Number of groupwise iterations (chosen reg type applied every iteration):\n\n"
        "  3 — recommended for well-pre-aligned input (centroid-padded, masked)\n"
        "  4 — ANTs default; safe for moderately-aligned input\n"
        "  5+ — diminishing returns; rarely useful and can over-fit\n",
        minvalue=1,
        maxvalue=10,
        initialvalue=3,
        parent=root,
    )
    if n_iterations is None:
        raise SystemExit("No iteration count specified.")

    gradient_step = simpledialog.askfloat(
        "Shape Update Step",
        "Gradient step for shape update (default 0.2):\n\n"
        "Controls how aggressively the template moves at each iteration.\n"
        "0.2 is standard. Reduce to 0.1 if template looks unstable.",
        minvalue=0.05,
        maxvalue=0.5,
        initialvalue=0.2,
        parent=root,
    )
    if gradient_step is None:
        gradient_step = 0.2

    # ── Channel selection ──────────────────────────────────────────────────────
    _probe     = tifffile.imread(image_paths[0])
    _ch_axis   = 0 if _probe.shape[0] <= 4 else 1
    n_ch_probe = _probe.shape[_ch_axis]

    alignment_channel = simpledialog.askinteger(
        "Alignment Channel",
        f"Images have {n_ch_probe} channel(s) (0–{n_ch_probe - 1}).\n"
        "Enter channel index to use for registration\n"
        "(typically the channel with the clearest structural signal):",
        minvalue=0,
        maxvalue=n_ch_probe - 1,
        initialvalue=0,
        parent=root,
    )
    if alignment_channel is None:
        raise SystemExit("No alignment channel selected.")

    # ── Registration spacing (depends on user-chosen downsample factor) ───────
    if downsample_xy > 1:
        reg_spacing = (z_spacing, y_spacing_native * downsample_xy,
                       x_spacing_native * downsample_xy)
    else:
        reg_spacing = native_spacing
    _, y_spacing_reg, x_spacing_reg = reg_spacing

    print(f"\nParameters:")
    print(f"  Registration type:       {reg_type} (every iteration)")
    print(f"  Iterations:              {n_iterations}")
    print(f"  Gradient step:           {gradient_step}")
    print(f"  Alignment channel:       {alignment_channel}")
    print(f"  Intensity norm:          99th-percentile (alignment channel)")
    print(f"  XY downsampling for reg: {downsample_xy}x {'(disabled — native resolution)' if downsample_xy == 1 else ''}")
    if downsample_xy > 1:
        print(f"  Registration spacing:    Z={z_spacing}, Y={y_spacing_reg}, X={x_spacing_reg} {unit}")
    print(f"  Foreground mask:         derived from input union, dilated {MASK_DILATION_VOXELS} voxels")
    print(f"  Final template output:   NATIVE resolution, LINEAR interpolation")
    print(f"  Mode:                    single-process, serial")
    print(f"  ITK threads:             {os.cpu_count()} per registration\n")

    # ── Temp-space sanity check ──────────────────────────────────────────────
    # Each SyN registration writes ~120-140 MB of warp files to $TMPDIR at a
    # (89, 256, 256) downsampled volume; native resolution is ~4x larger.
    # Script keeps two iterations' worth of transforms in flight (current +
    # previous, before cleanup runs). Warn if free space is close to the
    # estimate so the user can free disk before a 5-hour run runs out.
    tmpdir = tempfile.gettempdir()
    free_gb = shutil.disk_usage(tmpdir).free / 1e9
    # Per-reg estimate scales as (1/downsample)^2 because the warp field grid
    # follows the input grid. ~125 MB baseline at downsample 2x.
    per_reg_mb = 125 * (2 / downsample_xy) ** 2
    peak_gb    = (per_reg_mb / 1024) * len(image_paths) * 2  # 2 iters' peak
    print(f"Temp-space check ($TMPDIR = {tmpdir}):")
    print(f"  Available:         {free_gb:.1f} GB")
    print(f"  Estimated peak:    ~{peak_gb:.1f} GB ({len(image_paths)} reg × ~{per_reg_mb:.0f} MB × 2 iters)")
    if free_gb < peak_gb * 1.5:
        print(f"  WARNING: free space is close to (or below) the estimated peak need.")
        print(f"           Free up disk space (Trash, snapshots, large files) before running,")
        print(f"           or you'll hit 'No space left on device' mid-run.\n")
    else:
        print(f"  OK: ~{free_gb / peak_gb:.1f}x headroom above estimated peak.\n")

    # ── Load images at chosen registration resolution ─────────────────────────
    print(f"Loading images ({'native' if downsample_xy == 1 else f'XY downsampled {downsample_xy}x'} for registration)...")
    images_ds = []
    for p in image_paths:
        img = load_image_array(p, alignment_channel, downsample_xy)
        images_ds.append(img)
        print(f"  Loaded: {os.path.basename(p)}  shape={img.shape}")
    n_channels     = images_ds[0].shape[0]
    original_dtype = tifffile.imread(image_paths[0]).dtype
    print(f"  {n_channels} channel(s) detected.\n")

    # ── Initialise template as voxel-wise mean of alignment-channel images ────
    print("Initialising template as voxel-wise mean of alignment-channel images...")
    align_np_stack = np.stack([img[alignment_channel] for img in images_ds], axis=0)
    template = to_ants(np.mean(align_np_stack, axis=0), reg_spacing)
    del align_np_stack  # not needed after init
    print(f"  Template shape: {template.shape}")

    # ── Derive foreground mask from the initial template ──────────────────────
    # The initial template is the voxel-wise mean of all alignment-channel
    # inputs. Since each input is already masked (zero outside tissue), the
    # template's nonzero region IS the union of every specimen's tissue —
    # exactly the region we want ANTs to focus its similarity metric on.
    # Dilation gives the optimizer slack to find edges that sit just outside
    # the initial union. Mask is reused across iterations; the union envelope
    # stays valid even as the template sharpens inside it.
    print("Deriving foreground mask from initial template union...")
    fixed_mask_np = (template.numpy() > 1e-4).astype(np.uint8)
    fixed_mask_np = binary_dilation(
        fixed_mask_np, iterations=MASK_DILATION_VOXELS
    ).astype(np.uint8)
    fixed_mask = ants.from_numpy(
        fixed_mask_np.astype(np.float32), spacing=reg_spacing
    )
    mask_n_vox   = int(fixed_mask_np.sum())
    mask_total   = int(fixed_mask_np.size)
    mask_pct     = 100.0 * mask_n_vox / mask_total
    print(f"  Foreground mask: {mask_n_vox:,} / {mask_total:,} voxels ({mask_pct:.1f}%)\n")

    # ── Groupwise iterative registration (SERIAL) ─────────────────────────────
    # No outer-loop type schedule: ANTsPy's reg_type preset already includes
    # Rigid + Affine warm-up internally before the deformable stage, so the
    # user-chosen reg_type is applied uniformly every iteration — matching
    # antsMultivariateTemplateConstruction2.sh's behavior.
    print(f"Starting groupwise registration ({n_iterations} iteration(s))")
    print(f"  Registration type:    {reg_type} (every iteration — internal Rigid+Affine warm-up per call)")
    print(f"  Foreground masking:   on (mask_all_stages=True)")
    print(f"  Template sharpening:  Laplacian (ants.iMath 'Sharpen') after each iteration's average")
    print(f"  Mode:                 serial, one image at a time\n")
    start_time = datetime.datetime.now()

    last_transforms_list    = None
    last_shape_update_field = None

    for iteration in range(1, n_iterations + 1):
        print(f"{'='*60}")
        print(f"  Iteration {iteration} / {n_iterations}  [{reg_type}]")
        print(f"{'='*60}")

        template_np   = template.numpy()
        template_iter = ants.from_numpy(template_np, spacing=reg_spacing)

        warped_arrays   = []
        transforms_list = []
        iter_start = datetime.datetime.now()

        for i, img in enumerate(images_ds):
            base = os.path.basename(image_paths[i])
            print(f"  [{i+1:>2}/{len(images_ds)}] {base}  ...", end=" ", flush=True)
            t0 = datetime.datetime.now()

            moving = ants.from_numpy(img[alignment_channel].copy(), spacing=reg_spacing)
            reg = ants.registration(
                fixed=template_iter,
                moving=moving,
                type_of_transform=reg_type,
                mask=fixed_mask,
                mask_all_stages=True,
                verbose=False,
            )

            # Sanity check: ANTs's C library prints write errors to stderr but
            # doesn't raise. If $TMPDIR is full, fwdtransforms will list paths
            # that don't exist on disk, and shape_update will silently average
            # garbage. Abort here with a clear diagnostic instead.
            missing = [f for f in reg["fwdtransforms"] if not os.path.exists(f)]
            if missing:
                raise RuntimeError(
                    f"\n\nRegistration for {base} returned without raising, but its "
                    f"transform file(s) are missing on disk:\n  "
                    + "\n  ".join(missing)
                    + "\n\nThis almost always means $TMPDIR is full. Check with "
                    f"`df -h {tempfile.gettempdir()}` — if free space is low, clear "
                    "the temp directory or free up disk space before re-running. "
                    "Aborting before a corrupt template gets built."
                )

            warped_arrays.append(reg["warpedmovout"].numpy())
            transforms_list.append(reg["fwdtransforms"])

            print(f"done in {datetime.datetime.now() - t0}")

        # Average warped alignment-channel images → new template candidate
        print(f"  Averaging {len(warped_arrays)} warped images...")
        avg_np       = np.mean(np.stack(warped_arrays, axis=0), axis=0)
        avg_template = to_ants(avg_np, reg_spacing)

        # Laplacian sharpening to counter the blurring effect of averaging
        # imperfectly-aligned content. Mirrors antsMultivariateTemplateConstruction2.sh
        # which sharpens every iteration via summarizeimageset (SHARPENMETHOD=1).
        print("  Sharpening averaged template (Laplacian)...")
        avg_template = ants.iMath(avg_template, "Sharpen")

        # Shape update — keeps template geometrically unbiased
        print("  Applying shape update (unbiasing)...")
        new_template, field_path = shape_update(
            avg_template, transforms_list, gradient_step
        )
        template = new_template

        # Discard the previous iteration's shape-update field AND its per-image
        # transform files; the latest iteration has superseded them. Without this
        # cleanup, each iteration leaves ~125 MB per registration in $TMPDIR
        # (forward warp + inverse warp + affine) and a long run will fill the
        # temp filesystem. The current iteration's transforms (transforms_list)
        # are still needed: this iteration's shape_update has already consumed
        # them, but the FINAL pass needs them for transform composition, which
        # is why we always preserve the most-recent set in last_transforms_list.
        if last_shape_update_field and last_shape_update_field != field_path:
            try:
                os.remove(last_shape_update_field)
            except OSError:
                pass
        cleanup_iteration_transforms(last_transforms_list)
        last_shape_update_field = field_path
        last_transforms_list    = transforms_list

        # Save single-channel intermediate at downsampled (registration) resolution
        intermediate_np   = template.numpy()[np.newaxis, ...]  # (1, Z, Y, X)
        intermediate_path = os.path.join(
            intermediates_dir,
            f"iteration_{iteration:02d}_{reg_type}.tif",
        )
        save_template_tiff(
            intermediate_np, intermediate_path,
            original_dtype, x_spacing_reg, y_spacing_reg, z_spacing, unit,
        )
        iter_elapsed = datetime.datetime.now() - iter_start
        total_elapsed = datetime.datetime.now() - start_time
        print(f"  Intermediate template saved: {os.path.basename(intermediate_path)}")
        print(f"  Iteration {iteration} took {iter_elapsed}. Total elapsed: {total_elapsed}\n")

    # Free downsampled image memory before loading full-res in the final pass
    del images_ds

    # ── Final pass: build NATIVE-resolution multichannel template ─────────────
    # The transforms found at downsampled resolution are in physical units
    # (microns), so they apply correctly to full-resolution images. We
    # accumulate a running mean one image at a time to avoid holding 53+
    # full-resolution stacks in memory simultaneously.
    print(f"{'='*60}")
    print("Final pass: applying transforms at NATIVE resolution (linear)...")
    print(f"{'='*60}")

    # Probe native shape from the first image so we know the output grid size.
    print("  Probing native image shape...")
    first_full   = load_image_array(image_paths[0], alignment_channel, downsample_xy=1)
    native_shape = first_full.shape[1:]  # (Z, Y, X)
    print(f"  Native shape (per channel): {native_shape}")
    print(f"  Native spacing: {native_spacing} {unit}")

    # Native-resolution fixed grid: zeros of the right shape, native spacing.
    # apply_transforms uses fixed only for its grid + spatial reference.
    native_fixed = ants.from_numpy(
        np.zeros(native_shape, dtype=np.float32),
        spacing=native_spacing,
    )

    # Compose each image's transforms with the final shape-update field.
    # apply_transforms list convention is "last applied first," so the order
    # [warp, affine, shape_update] means shape_update is applied to the
    # template_N grid point first, then iter-N affine, then iter-N warp —
    # i.e. fixed (template_N) → moving (image_i) in the right direction.
    composed_per_image = []
    for tlist in last_transforms_list:
        composed = list(tlist)
        if last_shape_update_field:
            composed = composed + [last_shape_update_field]
        composed_per_image.append(composed)

    # Accumulate in float64 for numerical stability across many images.
    multi_accum = np.zeros((n_channels, *native_shape), dtype=np.float64)
    final_start = datetime.datetime.now()

    # Reuse the first image's load (it's already in memory)
    for c in range(n_channels):
        moving_c = ants.from_numpy(first_full[c], spacing=native_spacing)
        warped_c = ants.apply_transforms(
            fixed=native_fixed,
            moving=moving_c,
            transformlist=composed_per_image[0],
            interpolator="linear",
        )
        multi_accum[c] += warped_c.numpy()
    print(f"  [ 1/{len(image_paths)}] {os.path.basename(image_paths[0])}  done")
    del first_full

    for i in range(1, len(image_paths)):
        img_path = image_paths[i]
        base     = os.path.basename(img_path)
        print(f"  [{i+1:>2}/{len(image_paths)}] {base}  ...", end=" ", flush=True)
        t0 = datetime.datetime.now()

        full_img = load_image_array(img_path, alignment_channel, downsample_xy=1)
        for c in range(n_channels):
            moving_c = ants.from_numpy(full_img[c], spacing=native_spacing)
            warped_c = ants.apply_transforms(
                fixed=native_fixed,
                moving=moving_c,
                transformlist=composed_per_image[i],
                interpolator="linear",
            )
            multi_accum[c] += warped_c.numpy()
        del full_img

        print(f"done in {datetime.datetime.now() - t0}")

    print(f"  Final pass took {datetime.datetime.now() - final_start}\n")

    template_multi = (multi_accum / len(image_paths)).astype(np.float32)
    del multi_accum

    # Per-channel Laplacian sharpening to match the per-iteration sharpening
    # applied to the alignment-channel template inside the loop. Each channel
    # is sharpened independently with the same ITK LaplacianSharpeningImageFilter.
    print("Sharpening final multichannel template (Laplacian, per channel)...")
    sharpened_channels = []
    for c in range(n_channels):
        ch_ants  = ants.from_numpy(template_multi[c], spacing=native_spacing)
        ch_sharp = ants.iMath(ch_ants, "Sharpen")
        sharpened_channels.append(ch_sharp.numpy())
    template_multi = np.stack(sharpened_channels, axis=0).astype(np.float32)
    del sharpened_channels

    # ── Save final multichannel template at NATIVE resolution ─────────────────
    print("Saving final multichannel template at native resolution...")
    save_template_tiff(
        template_multi, output_template_path,
        original_dtype, x_spacing_native, y_spacing_native, z_spacing, unit,
    )
    print(f"  Final template saved:        {output_template_path}")
    print(f"  Intermediate templates:      {intermediates_dir}")

    # ── Save per-image composed transforms ────────────────────────────────────
    transforms_dir = os.path.splitext(output_template_path)[0] + "_transforms"
    os.makedirs(transforms_dir, exist_ok=True)

    final_transforms = {
        image_paths[i]: composed_per_image[i] for i in range(len(image_paths))
    }
    for img_path, tform_list in final_transforms.items():
        base = os.path.splitext(os.path.basename(img_path))[0]
        for j, tform_file in enumerate(tform_list):
            ext      = ".mat" if tform_file.endswith(".mat") else ".nii.gz"
            out_name = f"{base}_transform_{j:02d}{ext}"
            out_path = os.path.join(transforms_dir, out_name)
            shutil.copy2(tform_file, out_path)
    print(f"  Per-image transforms saved:  {transforms_dir}")

    # Cleanup: shape update field has been copied into each image's transform
    # list, so the /tmp original is no longer needed.
    if last_shape_update_field and os.path.exists(last_shape_update_field):
        try:
            os.remove(last_shape_update_field)
        except OSError:
            pass

    # ── Run log ───────────────────────────────────────────────────────────────
    output_dir = os.path.dirname(output_template_path) or "."
    run_num    = 1
    while os.path.exists(os.path.join(output_dir, f"antspylog_run{run_num}.txt")):
        run_num += 1
    log_path   = os.path.join(output_dir, f"antspylog_run{run_num}.txt")
    total_time = datetime.datetime.now() - start_time

    with open(log_path, "w") as f:
        f.write("ANTsPy Groupwise Iterative Template Construction Log (serial, masked)\n")
        f.write("=" * 60 + "\n")
        f.write(f"Run:              {run_num}\n")
        f.write(f"Date:             {datetime.datetime.now().strftime('%Y-%m-%d %H:%M:%S')}\n")
        f.write(f"Total runtime:    {total_time}\n\n")
        f.write(f"Output template:   {output_template_path}\n")
        f.write(f"Intermediates dir: {intermediates_dir}\n")
        f.write(f"Transforms dir:    {transforms_dir}\n\n")
        f.write(f"Registration type:     {reg_type}  (applied every iteration)\n")
        f.write(f"Template sharpening:   Laplacian (ants.iMath 'Sharpen') per iteration + final\n")
        f.write(f"Foreground mask:       derived from initial template union, dilated {MASK_DILATION_VOXELS} voxels\n")
        f.write(f"Mask coverage:         {mask_n_vox:,} / {mask_total:,} voxels ({mask_pct:.1f}%)\n")
        f.write(f"Groupwise iterations:  {n_iterations}\n")
        f.write(f"Gradient step:         {gradient_step}\n")
        f.write(f"Alignment channel:     {alignment_channel}\n")
        f.write(f"Intensity normalised:  99th-percentile of non-zero voxels (alignment channel)\n")
        f.write(f"XY downsampling (reg): {downsample_xy}x{' (disabled — native resolution)' if downsample_xy == 1 else ''}\n")
        f.write(f"Output resolution:     NATIVE (transforms applied at full res via LINEAR)\n")
        f.write(f"Total channels:        {n_channels}\n")
        f.write(f"Voxel spacing:         Z={z_spacing}, Y={y_spacing_native}, X={x_spacing_native} {unit}  (native)\n")
        if downsample_xy > 1:
            f.write(f"Registration spacing:  Z={z_spacing}, Y={y_spacing_reg}, X={x_spacing_reg} {unit}\n")
        f.write(f"\nMode: single-process, serial. ITK threads per registration: {os.cpu_count()}\n\n")
        f.write(f"Input images ({len(image_paths)}):\n")
        for p in image_paths:
            f.write(f"  {p}\n")

    print(f"\n  Log saved:                   {log_path}")
    print(f"  Total runtime:               {total_time}\n")

    messagebox.showinfo(
        "Done",
        f"Groupwise template saved to:\n{output_template_path}\n\n"
        f"Intermediate templates:\n{intermediates_dir}\n\n"
        f"Per-image transforms:\n{transforms_dir}\n\n"
        f"Log:\n{log_path}\n\n"
        f"Total runtime: {total_time}",
    )


if __name__ == "__main__":
    main()
