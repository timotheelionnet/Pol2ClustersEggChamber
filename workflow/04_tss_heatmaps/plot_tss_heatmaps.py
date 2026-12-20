# filepath: 
#!/usr/bin/env python3
"""
CUT&Run comparison pipeline v4
- Multiple .bw files per comparison plotted side by side
- Differential track optional (--diff flag)
- Sorted by first sample in list
- Shared zMin/zMax across all samples
- Labels specified in config
- Configurable colormap for heatmap and separate colours for profile plot
- Profile line colours are auto-sampled from the heatmap colormap
- Heatmap coloring: white (min) -> per-sample colour (max)
"""

import os
import sys
import gzip
import subprocess
import tempfile
import numpy as np
import yaml
import argparse
import logging

logging.basicConfig(level=logging.INFO, format="%(asctime)s [%(levelname)s] %(message)s")
log = logging.getLogger(__name__)


# ── helpers ──────────────────────────────────────────────────────────────────

def run(cmd, logfile=None):
    """Run a shell command, optionally writing stdout+stderr to logfile."""
    log.info(f"Running: {cmd}")
    os.makedirs(os.path.dirname(logfile), exist_ok=True) if logfile else None
    with (open(logfile, "w") if logfile else open(os.devnull, "w")) as lf:
        result = subprocess.run(cmd, shell=True, stdout=lf, stderr=subprocess.STDOUT)
    if result.returncode != 0:
        raise RuntimeError(f"Command failed (rc={result.returncode}): {cmd}")


def ensure_dir(path):
    os.makedirs(path, exist_ok=True)


def colors_from_colormap(colormap_name, n):
    """
    Sample n evenly-spaced colours from a matplotlib colormap and return
    them as a list of hex strings (no quoting — used for --colorList).
    Samples from the range [0.2, 0.8] to avoid very light/dark extremes.
    """
    import matplotlib.pyplot as plt
    cmap = plt.get_cmap(colormap_name)
    positions = np.linspace(0.2, 0.8, n) if n > 1 else [0.5]
    hex_colors = []
    for pos in positions:
        r, g, b, _ = cmap(pos)
        hex_colors.append(f"#{int(r*255):02X}{int(g*255):02X}{int(b*255):02X}")
    return hex_colors


def get_per_sample_colormaps(profile_colors, n_samples, fallback_colormap="Blues"):
    """
    Returns a list of hex color strings (e.g. ['#7388B1', ...]), one per sample,
    to be used with deepTools --colorList white,<hex>.
    If profile_colors is not set, returns None (signals fallback to --colorMap).
    """
    if not profile_colors:
        return None

    colors = profile_colors
    if isinstance(colors, str):
        colors = colors.split()

    # pad or trim to n_samples
    if len(colors) < n_samples:
        colors = colors + [colors[-1]] * (n_samples - len(colors))
    colors = colors[:n_samples]

    validated = []
    for c in colors:
        try:
            import matplotlib.colors as mcolors
            mcolors.to_rgb(c)
            validated.append(c)
        except Exception as e:
            log.warning(f"  Could not parse color '{c}': {e}. Using #4575B4 fallback.")
            validated.append("#4575B4")
    return validated


def _colormap_args(per_sample_colors, fallback_colormap="RdBu_r"):
    """
    Build the colormap argument string for plotHeatmap.

    If per_sample_colors is a list of hex colors, emit:
        --colorList white,#7388B1 white,#7388B1 ...
    The comma separator avoids quoting issues and shell '#' comment interpretation
    when passed via shell=True subprocess.

    Otherwise fall back to:
        --colorMap <fallback_colormap>
    """
    if per_sample_colors:
        color_lists = " ".join(f"white,{c}" for c in per_sample_colors)
        return f"--colorList {color_lists}"
    else:
        return f"--colorMap {fallback_colormap}"


def _profile_color_args(comp, cfg_profile_colors, colormap, include_diff=False):
    """
    Build the --colors string for plotProfile.
    Priority:
      1. per-comparison 'profile_colors' key in config
      2. global profile_colors from config / CLI
      3. colours sampled evenly from the heatmap colormap (default)
    Colors are wrapped in double-quotes so '#' is not treated as a shell comment.
    """
    import matplotlib.colors as mcolors

    n_samples = len(comp["samples"])
    if include_diff:
        n_samples += 1

    colors = comp.get("profile_colors", None)
    if not colors:
        colors = cfg_profile_colors

    if colors:
        if isinstance(colors, str):
            colors = colors.split()
        if len(colors) < n_samples:
            colors = colors + [colors[-1]] * (n_samples - len(colors))
        colors = colors[:n_samples]
    else:
        log.info(f"  Sampling {n_samples} profile colours from colormap '{colormap}'")
        colors = colors_from_colormap(colormap, n_samples)

    rgb_strings = []
    for c in colors:
        try:
            r, g, b = mcolors.to_rgb(c)
            rgb_strings.append(f"#{int(r*255):02X}{int(g*255):02X}{int(b*255):02X}")
        except Exception:
            rgb_strings.append("blue")

    # Wrap each in double-quotes so the shell doesn't misinterpret #
    return " ".join(f'"{c}"' for c in rgb_strings)


def clamp_bigwig(bw_path, out_path, min_value=1e-6):
    """
    Read a bigwig file and replace all values < min_value with min_value.
    Writes the result to out_path. Requires pyBigWig.
    """
    try:
        import pyBigWig
    except ImportError:
        raise ImportError("pyBigWig is required. Install with: pip install pyBigWig")

    if os.path.exists(out_path):
        log.info(f"  skip (exists): {out_path}")
        return

    log.info(f"  Clamping negative values in {bw_path} -> {out_path}")
    with pyBigWig.open(bw_path) as bw_in:
        chroms = bw_in.chroms()
        with pyBigWig.open(out_path, "w") as bw_out:
            bw_out.addHeader(list(chroms.items()))
            for chrom, chrom_len in chroms.items():
                intervals = bw_in.intervals(chrom)
                if not intervals:
                    continue
                starts = [iv[0] for iv in intervals]
                ends   = [iv[1] for iv in intervals]
                values = [max(iv[2], min_value) if np.isfinite(iv[2]) else min_value
                          for iv in intervals]
                bw_out.addEntries(
                    [chrom] * len(starts), starts, ends=ends, values=values
                )
    log.info(f"  Done clamping: {out_path}")


def clamp_all_bigwigs(bw_dir, comparisons, clamped_dir, min_value=1e-6):
    """
    Clamp all bigwig files referenced in comparisons and return the
    path to the directory containing the clamped files.
    """
    ensure_dir(clamped_dir)
    seen = set()
    for comp in comparisons:
        for bw_name in comp["samples"]:
            if bw_name in seen:
                continue
            seen.add(bw_name)
            src = os.path.join(bw_dir, bw_name)
            dst = os.path.join(clamped_dir, bw_name)
            clamp_bigwig(src, dst, min_value=min_value)
    return clamped_dir


# ── per-comparison steps ─────────────────────────────────────────────────────

def bigwig_compare(comp, bw_dir, bin_size, results_dir):
    """Optional: subtract sample[1] from sample[0] to produce a diff track."""
    if len(comp["samples"]) < 2:
        log.warning(f"  {comp['prefix']}: need at least 2 samples for diff, skipping")
        return
    drug    = os.path.join(bw_dir, comp["samples"][0])
    control = os.path.join(bw_dir, comp["samples"][1])
    prefix  = comp["prefix"]
    out     = os.path.join(results_dir, f"{prefix}_diff.bw")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_bigwigCompare.log")
    if os.path.exists(out):
        log.info(f"  skip (exists): {out}"); return
    run(
        f"bigwigCompare -b1 {drug} -b2 {control} "
        f"--operation subtract --binSize {bin_size} -of bigwig -o {out}",
        logf
    )


def compute_matrix_all_samples(comp, bw_dir, tss_bed, bin_size,
                                upstream, downstream, results_dir, include_diff=False):
    """
    Compute matrix for all samples in the comparison.
    Sorted by first sample. Optionally prepend diff track.
    """
    prefix   = comp["prefix"]
    samples  = comp["samples"]
    bw_paths = " ".join(os.path.join(bw_dir, s) for s in samples)
    diff_bw  = os.path.join(results_dir, f"{prefix}_diff.bw")

    if include_diff and os.path.exists(diff_bw):
        bw_paths = f"{diff_bw} {bw_paths}"

    out_mat = os.path.join(results_dir, f"{prefix}_matrix.gz")
    out_reg = os.path.join(results_dir, f"{prefix}_sorted_regions.bed")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_computeMatrix.log")
    if os.path.exists(out_mat):
        log.info(f"  skip (exists): {out_mat}"); return
    run(
        f"computeMatrix reference-point --referencePoint TSS "
        f"-b {upstream} -a {downstream} "
        f"-R {tss_bed} -S {bw_paths} "
        f"--binSize {bin_size} --skipZeros "
        f"-o {out_mat} --outFileSortedRegions {out_reg}",
        logf
    )


def log2_transform(comp, results_dir, log_pseudocount=1.0, linear_percentile=99):
    """
    Signed log2 transform. Values are clamped to >= 0 after transformation
    to prevent negative values causing blue artifacts in white->color heatmaps.
    Also writes log2_range.txt and linear_range.txt.
    """
    prefix     = comp["prefix"]
    in_mat     = os.path.join(results_dir, f"{prefix}_matrix.gz")
    out_mat    = os.path.join(results_dir, f"{prefix}_matrix_log2.gz")
    out_range  = os.path.join(results_dir, f"{prefix}_log2_range.txt")
    out_linrng = os.path.join(results_dir, f"{prefix}_linear_range.txt")

    if os.path.exists(out_mat) and os.path.exists(out_range):
        log.info(f"  skip (exists): {out_mat}"); return

    pc = log_pseudocount
    values = []

    with gzip.open(in_mat, "rt") as fin, gzip.open(out_mat, "wt") as fout:
        for line in fin:
            if line.startswith("@") or line.startswith("#"):
                fout.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= 6:
                fout.write(line)
                continue
            row = []
            for x in parts[6:]:
                try:
                    val = float(x)
                    if np.isnan(val):
                        row.append(float("nan"))
                    elif val >= 0:
                        # clamp to 0 minimum: log2(0 + pc) is the floor
                        transformed = np.log2(val + pc)
                        row.append(max(transformed, 0.0))
                    else:
                        # negative bigwig values: treat as 0 after log2 transform
                        # to avoid blue artifacts in white->color colormaps
                        row.append(0.0)
                except Exception:
                    row.append(float("nan"))
            fout.write("\t".join(parts[:6] + [str(v) for v in row]) + "\n")
            values.extend(v for v in row if np.isfinite(v))

    if not values:
        log.warning(f"No finite values found in {in_mat} — check the matrix file!")

    # zMin is always 0 for white->color heatmaps, so only need zMax
    bound = float(np.percentile(values, 99)) if values else 1.0
    with open(out_range, "w") as f:
        f.write(f"0\t{bound}\n")
    log.info(f"  log2 range: 0 to {bound:.4f}")

    original_values = []
    with gzip.open(in_mat, "rt") as fin:
        for line in fin:
            if line.startswith("@") or line.startswith("#"):
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= 6:
                continue
            for x in parts[6:]:
                try:
                    val = float(x)
                    if np.isfinite(val) and val > 0:
                        original_values.append(val)
                except Exception:
                    pass

    bound_lin = float(np.percentile(original_values, linear_percentile)) if original_values else 1.0
    with open(out_linrng, "w") as f:
        f.write(f"0\t{bound_lin}\n")
    log.info(f"  linear range: 0 to {bound_lin:.4f} (percentile={linear_percentile})")


def _read_range(path):
    with open(path) as f:
        parts = f.read().strip().split()
    return float(parts[0]), float(parts[1])


def _sample_labels(comp, include_diff=False):
    """Build space-separated quoted sample labels for plotHeatmap."""
    labels = comp.get("labels", [s.replace(".bw", "") for s in comp["samples"]])
    if include_diff:
        labels = ["Diff"] + list(labels)
    return " ".join(f'"{l}"' for l in labels)


# ── plot functions ────────────────────────────────────────────────────────────

def plot_heatmap(comp, results_dir, sort_regions="descend", include_diff=False,
                 colormap="RdBu_r", per_sample_colors=None):
    prefix  = comp["prefix"]
    matrix  = os.path.join(results_dir, f"{prefix}_matrix_log2.gz")
    out_png = os.path.join(results_dir, f"{prefix}_heatmap.png")
    out_bed = os.path.join(results_dir, f"{prefix}_sorted_regions_heatmap.bed")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_plotHeatmap.log")
    rng     = os.path.join(results_dir, f"{prefix}_log2_range.txt")
    if os.path.exists(out_png):
        log.info(f"  skip (exists): {out_png}"); return
    _, zmax = _read_range(rng)
    zmin = 0
    labels = _sample_labels(comp, include_diff)
    cmap_arg = _colormap_args(per_sample_colors, colormap)
    run(
        f'plotHeatmap -m {matrix} -out {out_png} '
        f'{cmap_arg} --refPointLabel TSS '
        f'--samplesLabel {labels} '
        f'--regionsLabel "" '
        f'--sortRegions {sort_regions} '
        f'--zMin {zmin} --zMax {zmax} '
        f'--missingDataColor white '
        f'--outFileSortedRegions {out_bed}',
        logf
    )


def plot_heatmap_linear(comp, results_dir, include_diff=False, colormap="RdBu_r",
                        per_sample_colors=None):
    prefix  = comp["prefix"]
    matrix  = os.path.join(results_dir, f"{prefix}_matrix.gz")
    out_png = os.path.join(results_dir, f"{prefix}_heatmap_linear.png")
    out_bed = os.path.join(results_dir, f"{prefix}_sorted_regions_linear.bed")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_plotHeatmap_linear.log")
    rng     = os.path.join(results_dir, f"{prefix}_linear_range.txt")
    if os.path.exists(out_png):
        log.info(f"  skip (exists): {out_png}"); return
    _, bound_lin = _read_range(rng)
    zmax = max(bound_lin, 0)
    zmin = 0
    labels = _sample_labels(comp, include_diff)
    cmap_arg = _colormap_args(per_sample_colors, colormap)
    run(
        f'plotHeatmap -m {matrix} -out {out_png} '
        f'{cmap_arg} --refPointLabel TSS '
        f'--samplesLabel {labels} '
        f'--regionsLabel "" '
        f'--zMin {zmin} --zMax {zmax} '
        f'--sortRegions descend '
        f'--missingDataColor white '
        f'--outFileSortedRegions {out_bed}',
        logf
    )


def plot_profile(comp, results_dir, include_diff=False,
                 colormap="RdBu_r", profile_colors=None):
    """
    Plot profile. Line colours are sampled from the heatmap colormap by default,
    or overridden via profile_colors (config/CLI).
    Colors are passed as double-quoted hex strings to handle '#' safely in shell.
    """
    prefix  = comp["prefix"]
    matrix  = os.path.join(results_dir, f"{prefix}_matrix_log2.gz")
    out_png = os.path.join(results_dir, f"{prefix}_profile_log2.png")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_plotProfile.log")
    rng     = os.path.join(results_dir, f"{prefix}_log2_range.txt")
    if os.path.exists(out_png):
        log.info(f"  skip (exists): {out_png}"); return
    _, zmax = _read_range(rng)
    zmin = 0
    labels = _sample_labels(comp, include_diff)
    colors = _profile_color_args(comp, profile_colors, colormap, include_diff)
    run(
        f'plotProfile -m {matrix} -out {out_png} '
        f'--perGroup --refPointLabel TSS '
        f'--samplesLabel {labels} '
        f'--regionsLabel "" '
        f'--colors {colors} '
        f'--yMin {zmin} --yMax {zmax}',
        logf
    )


def get_topN_regions(comp, results_dir, top_n,
                     blacklist_names=None, blacklist_chroms=None):
    prefix   = comp["prefix"]
    full_bed = os.path.join(results_dir, f"{prefix}_sorted_regions_heatmap.bed")
    out_bed  = os.path.join(results_dir, f"{prefix}_top{top_n}_regions.bed")
    if os.path.exists(out_bed):
        log.info(f"  skip (exists): {out_bed}"); return

    blacklist_names  = blacklist_names  or set()
    blacklist_chroms = blacklist_chroms or set()

    out_dir = os.path.dirname(out_bed) or "."
    fd, tmp = tempfile.mkstemp(
        prefix=os.path.basename(out_bed) + ".", dir=out_dir, text=True
    )
    kept = 0
    skipped = 0
    try:
        with os.fdopen(fd, "w") as fout, open(full_bed) as fin:
            for line in fin:
                if not line.strip() or line.startswith("#"):
                    continue
                parts = line.split("\t")
                chrom = parts[0]
                name  = parts[3].strip() if len(parts) > 3 else ""
                if chrom in blacklist_chroms or name in blacklist_names:
                    skipped += 1
                    continue
                fout.write(line)
                kept += 1
                if kept >= top_n:
                    break
        os.replace(tmp, out_bed)
        log.info(f"  wrote {kept} top regions to {out_bed} (skipped {skipped} blacklisted)")
    except Exception:
        try: os.unlink(tmp)
        except Exception: pass
        raise


def compute_matrix_topN(comp, bw_dir, bin_size, upstream, downstream,
                         results_dir, top_n, skip_zeros=False, include_diff=False):
    prefix   = comp["prefix"]
    samples  = comp["samples"]
    bw_paths = " ".join(os.path.join(bw_dir, s) for s in samples)
    diff_bw  = os.path.join(results_dir, f"{prefix}_diff.bw")

    if include_diff and os.path.exists(diff_bw):
        bw_paths = f"{diff_bw} {bw_paths}"

    regions = os.path.join(results_dir, f"{prefix}_top{top_n}_regions.bed")
    out_mat = os.path.join(results_dir, f"{prefix}_matrix_top{top_n}.gz")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_computeMatrix_top{top_n}.log")
    if os.path.exists(out_mat):
        log.info(f"  skip (exists): {out_mat}"); return
    skip_flag = "--skipZeros" if skip_zeros else ""
    run(
        f"computeMatrix reference-point --referencePoint TSS "
        f"-b {upstream} -a {downstream} "
        f"-R {regions} -S {bw_paths} "
        f"--binSize {bin_size} {skip_flag} "
        f"-o {out_mat}",
        logf
    )


def log2_transform_topN(comp, results_dir, top_n, log_pseudocount=1.0):
    """
    Signed log2 transform for topN matrix.
    Values clamped to >= 0 to prevent blue artifacts in white->color colormaps.
    """
    prefix  = comp["prefix"]
    in_mat  = os.path.join(results_dir, f"{prefix}_matrix_top{top_n}.gz")
    out_mat = os.path.join(results_dir, f"{prefix}_matrix_top{top_n}_log2.gz")
    if os.path.exists(out_mat):
        log.info(f"  skip (exists): {out_mat}"); return

    pc = log_pseudocount
    with gzip.open(in_mat, "rt") as fin, gzip.open(out_mat, "wt") as fout:
        for line in fin:
            if line.startswith("@") or line.startswith("#"):
                fout.write(line)
                continue
            parts = line.rstrip("\n").split("\t")
            if len(parts) <= 6:
                fout.write(line)
                continue
            row = []
            for x in parts[6:]:
                try:
                    val = float(x)
                    if np.isnan(val):
                        row.append(float("nan"))
                    elif val >= 0:
                        transformed = np.log2(val + pc)
                        row.append(max(transformed, 0.0))
                    else:
                        # negative values -> 0 to avoid blue artifacts
                        row.append(0.0)
                except Exception:
                    row.append(float("nan"))
            fout.write("\t".join(parts[:6] + [str(v) for v in row]) + "\n")


def plot_heatmap_topN(comp, results_dir, top_n, include_diff=False,
                      colormap="RdBu_r", per_sample_colors=None):
    prefix  = comp["prefix"]
    matrix  = os.path.join(results_dir, f"{prefix}_matrix_top{top_n}_log2.gz")
    out_png = os.path.join(results_dir, f"{prefix}_heatmap_top{top_n}.png")
    out_bed = os.path.join(results_dir, f"{prefix}_sorted_regions_top{top_n}.bed")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_plotHeatmap_top{top_n}.log")
    rng     = os.path.join(results_dir, f"{prefix}_log2_range.txt")
    if os.path.exists(out_png):
        log.info(f"  skip (exists): {out_png}"); return
    _, zmax = _read_range(rng)
    zmin = 0
    labels = _sample_labels(comp, include_diff)
    cmap_arg = _colormap_args(per_sample_colors, colormap)
    run(
        f'plotHeatmap -m {matrix} -out {out_png} '
        f'{cmap_arg} --refPointLabel TSS '
        f'--samplesLabel {labels} '
        f'--regionsLabel "" '
        f'--sortRegions no '
        f'--zMin {zmin} --zMax {zmax} '
        f'--missingDataColor white '
        f'--outFileSortedRegions {out_bed} '
        f'--plotTitle "Top {top_n} [log2]"',
        logf
    )


def plot_heatmap_linear_topN(comp, results_dir, top_n, include_diff=False,
                              colormap="RdBu_r", per_sample_colors=None):
    prefix  = comp["prefix"]
    matrix  = os.path.join(results_dir, f"{prefix}_matrix_top{top_n}.gz")
    out_png = os.path.join(results_dir, f"{prefix}_heatmap_linear_top{top_n}.png")
    out_bed = os.path.join(results_dir, f"{prefix}_sorted_regions_linear_top{top_n}.bed")
    logf    = os.path.join(results_dir, "logs", f"{prefix}_plotHeatmap_linear_top{top_n}.log")
    rng     = os.path.join(results_dir, f"{prefix}_linear_range.txt")
    if os.path.exists(out_png):
        log.info(f"  skip (exists): {out_png}"); return
    _, bound_lin = _read_range(rng)
    zmax = max(bound_lin, 0)
    zmin = 0
    labels = _sample_labels(comp, include_diff)
    cmap_arg = _colormap_args(per_sample_colors, colormap)
    run(
        f'plotHeatmap -m {matrix} -out {out_png} '
        f'{cmap_arg} --refPointLabel TSS '
        f'--samplesLabel {labels} '
        f'--regionsLabel "" '
        f'--sortRegions no '
        f'--zMin {zmin} --zMax {zmax} '
        f'--missingDataColor white '
        f'--outFileSortedRegions {out_bed} '
        f'--plotTitle "Top {top_n} [linear]"',
        logf
    )


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(description="CUT&Run comparison pipeline v4")
    parser.add_argument("--config",    default="config.yaml", help="Path to config YAML")
    parser.add_argument("--results",   default="results",     help="Output directory")
    parser.add_argument("--clamp-min", type=float, default=1e-6,
                        help="Minimum value to replace negatives with (default: 1e-6)")
    parser.add_argument("--no-clamp",  action="store_true",
                        help="Skip bigwig clamping and use raw files as-is")
    parser.add_argument("--diff",      action="store_true",
                        help="Also compute and include diff track (sample[0] - sample[1])")
    parser.add_argument("--colormap",  default=None,
                        help="Fallback colormap for heatmaps if profile_colors is not set "
                             "(e.g. RdBu_r, Blues, viridis). "
                             "Overrides value in config. Default: RdBu_r")
    parser.add_argument("--profile-colors", default=None, nargs="+",
                        help="Colours for profile plot lines AND heatmap max colour, "
                             "one per sample (e.g. --profile-colors '#7388B1' '#7388B1'). "
                             "Overrides config. Heatmaps will go white -> this colour.")
    args = parser.parse_args()

    with open(args.config) as f:
        cfg = yaml.safe_load(f)

    bw_dir           = cfg["bw_dir"].rstrip("/")
    tss_bed          = cfg["tss_bed"]
    bin_size         = cfg["bin_size"]
    upstream         = cfg["upstream"]
    downstream       = cfg["downstream"]
    top_n            = int(cfg.get("top_n", 5000))
    sort_regions     = cfg.get("topN_sortRegions", "descend")
    skip_zeros       = cfg.get("topN_skipZeros", False)
    log_pseudocount  = float(cfg.get("log_pseudocount", 1.0))
    linear_percentile = float(cfg.get("linear_percentile", 99))
    results_dir      = args.results
    blacklist_names  = set(cfg.get("blacklist_names",  []))
    blacklist_chroms = set(cfg.get("blacklist_chroms", []))

    # fallback colormap (used only if profile_colors is not set)
    colormap = args.colormap or cfg.get("colormap", "RdBu_r")

    # profile line colours AND heatmap max colours: CLI > config > None
    profile_colors = args.profile_colors or cfg.get("profile_colors", None)
    log.info(f"Using profile colors: {profile_colors or f'auto-sampled from {colormap}'}")
    log.info(f"Linear heatmap zMax percentile: {linear_percentile}")

    ensure_dir(results_dir)
    ensure_dir(os.path.join(results_dir, "logs"))

    # ── clamp negatives in input bigwigs ─────────────────────────────────────
    if not args.no_clamp:
        clamped_dir = os.path.join(results_dir, "clamped_bigwigs")
        log.info(f"Clamping negative values (min={args.clamp_min}) -> {clamped_dir}")
        bw_dir = clamp_all_bigwigs(
            bw_dir, cfg["comparisons"], clamped_dir, min_value=args.clamp_min
        )
    # ─────────────────────────────────────────────────────────────────────────

    for comp in cfg["comparisons"]:
        prefix = comp["prefix"]
        log.info(f"=== Processing: {prefix} ===")

        n_samples = len(comp["samples"]) + (1 if args.diff else 0)

        # build per-sample color list for heatmaps (white,#RRGGBB via --colorList)
        per_sample_colors = get_per_sample_colormaps(
            profile_colors, n_samples, fallback_colormap=colormap
        )
        log.info(f"  Heatmap colors: {per_sample_colors or f'colormap={colormap}'}")

        # 1. optional diff track
        if args.diff:
            bigwig_compare(comp, bw_dir, bin_size, results_dir)

        # 2. compute full matrix (all samples, optional diff prepended)
        compute_matrix_all_samples(comp, bw_dir, tss_bed, bin_size,
                                   upstream, downstream, results_dir,
                                   include_diff=args.diff)

        # 3. log2 transform + range files
        log2_transform(comp, results_dir, log_pseudocount, linear_percentile)

        # 4. all-promoter plots
        plot_heatmap(comp, results_dir, sort_regions, include_diff=args.diff,
                     colormap=colormap, per_sample_colors=per_sample_colors)
        plot_heatmap_linear(comp, results_dir, include_diff=args.diff,
                            colormap=colormap, per_sample_colors=per_sample_colors)
        plot_profile(comp, results_dir, include_diff=args.diff,
                     colormap=colormap, profile_colors=profile_colors)

        # 5. top-N plots
        get_topN_regions(comp, results_dir, top_n,
                         blacklist_names=blacklist_names,
                         blacklist_chroms=blacklist_chroms)
        compute_matrix_topN(comp, bw_dir, bin_size, upstream, downstream,
                             results_dir, top_n, skip_zeros,
                             include_diff=args.diff)
        log2_transform_topN(comp, results_dir, top_n, log_pseudocount)
        plot_heatmap_topN(comp, results_dir, top_n, include_diff=args.diff,
                          colormap=colormap, per_sample_colors=per_sample_colors)
        plot_heatmap_linear_topN(comp, results_dir, top_n, include_diff=args.diff,
                                 colormap=colormap, per_sample_colors=per_sample_colors)

    log.info("All done.")


if __name__ == "__main__":
    main()