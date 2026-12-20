#!/usr/bin/env python3
"""
Re-plots PAF1_heatmap_linear_top5000.png from existing pipeline outputs,
with customisations:
    - Large Helvetica font (applied via SVG patching)
    - No "gene distance (bp)" x-axis label
    - No "Top 5000 [linear]" title
    - Single colour scale bar (leftmost one kept, extras removed)
    - Configurable plot height (--plot-height, default 12.6 cm)

Requires: deepTools (plotHeatmap), cairosvg (pip install cairosvg)
NO config.yaml needed — reads existing pipeline output files directly.
"""

import argparse
import os
import re
import subprocess
import sys
import xml.etree.ElementTree as ET


# ── helpers ──────────────────────────────────────────────────────────────────

def run(cmd):
    print(f"[RUN] {cmd}")
    result = subprocess.run(cmd, shell=True, capture_output=True, text=True)
    if result.returncode != 0:
        print(result.stdout)
        print(result.stderr)
        raise RuntimeError(f"Command failed (rc={result.returncode}): {cmd}")
    return result


def read_range(path):
    with open(path) as f:
        parts = f.read().strip().split()
    return float(parts[0]), float(parts[1])


def build_plotHeatmap_cmd(matrix, out_svg, zmin, zmax, color_arg,
                          labels, plot_height=12.6):
    """
    Build the plotHeatmap command.
    Font size is handled via SVG patching instead.
    Plot height uses the correct --heatmapHeight flag.
    """
    return (
        f'plotHeatmap -m {matrix} -out {out_svg} '
        f'{color_arg} --refPointLabel TSS '
        f'--samplesLabel {labels} '
        f'--regionsLabel "" '
        f'--sortRegions no '
        f'--zMin {zmin} --zMax {zmax} '
        f'--missingDataColor white '
        f'--plotTitle "" '
        f'--xAxisLabel "" '
        f'--heatmapHeight {plot_height} '
        f'--dpi 300'
    )


# ── SVG namespace helpers ─────────────────────────────────────────────────────

def register_namespaces(svg_path):
    """Register all namespaces found in the SVG so ET preserves them on write."""
    with open(svg_path, "r") as f:
        content = f.read()
    for m in re.finditer(r'xmlns:?(\w*)\s*=\s*["\']([^"\']+)["\']', content):
        prefix = m.group(1)
        uri    = m.group(2)
        ET.register_namespace(prefix if prefix else "", uri)


# ── SVG post-processing ───────────────────────────────────────────────────────

def set_font_helvetica(root):
    """Replace font-family with Helvetica everywhere in the SVG."""
    font_re = re.compile(r'font-family\s*:[^;}"\']+', re.IGNORECASE)
    for elem in root.iter():
        style = elem.get("style", "")
        if style:
            style = font_re.sub("font-family:Helvetica", style)
            elem.set("style", style)
        ff = elem.get("font-family", "")
        if ff:
            elem.set("font-family", "Helvetica")


def scale_font_sizes(root, scale_factor):
    """
    Scale ALL text element font sizes by scale_factor relative to their
    current size. This preserves the visual hierarchy (tick labels stay
    smaller than axis labels) while making everything proportionally larger.

    Reads the existing font-size from the style attribute (in pt or px),
    multiplies by scale_factor, and writes it back.
    Default deepTools font sizes are typically 8-10pt for ticks, 10-12pt
    for labels — scaling by 1.4 gives roughly 11-14pt and 14-17pt.
    """
    size_re = re.compile(r'font-size\s*:\s*([\d.]+)(pt|px|em)?', re.IGNORECASE)

    for elem in root.iter():
        if not elem.tag.endswith("text"):
            continue

        style = elem.get("style", "")

        # try to find existing font-size in style
        m = size_re.search(style) if style else None

        if m:
            old_size = float(m.group(1))
            unit     = m.group(2) or "pt"
            new_size = round(old_size * scale_factor, 2)
            style    = size_re.sub(f"font-size:{new_size}{unit}", style)
            elem.set("style", style)
        else:
            # no font-size found in style — check standalone attribute
            fs_attr = elem.get("font-size", "")
            m2 = re.match(r'([\d.]+)(pt|px|em)?', fs_attr) if fs_attr else None
            if m2:
                old_size = float(m2.group(1))
                unit     = m2.group(2) or "pt"
                new_size = round(old_size * scale_factor, 2)
                elem.set("font-size", f"{new_size}{unit}")
                # also write into style so cairosvg picks it up
                style = (style.rstrip(";") + f";font-size:{new_size}{unit}").lstrip(";")
                elem.set("style", style)
            # if no size info at all, leave it alone


def remove_extra_colorbars(root):
    """
    Keep only the first colorbar group; hide the rest.
    Colorbar groups are <g> elements that contain both a gradient-fill
    element AND text children (tick labels).
    Works regardless of SVG namespace.
    """
    colorbar_groups = []

    def has_gradient(g):
        for child in g.iter():
            for attr in ("fill", "style"):
                val = child.get(attr, "")
                if "url(#" in val:
                    return True
        return False

    def has_text(g):
        for child in g.iter():
            if child.tag.endswith("text"):
                return True
        return False

    for g in root.iter():
        if not g.tag.endswith("g"):
            continue
        if has_gradient(g) and has_text(g):
            colorbar_groups.append(g)

    if len(colorbar_groups) <= 1:
        print(f"  [SVG] Found {len(colorbar_groups)} colorbar group(s) — nothing to remove.")
        return

    print(f"  [SVG] Found {len(colorbar_groups)} colorbar groups — removing all but first.")
    for g in colorbar_groups[1:]:
        existing = g.get("style", "")
        g.set("style", (existing + ";display:none").lstrip(";"))


def remove_text_matching(root, patterns, label=""):
    """
    Remove <text> elements (any namespace) whose full text content
    matches any of the given compiled regex patterns.
    """
    parents = {child: parent for parent in root.iter() for child in parent}
    removed = 0
    for elem in list(root.iter()):
        if not elem.tag.endswith("text"):
            continue
        content = "".join(elem.itertext()).strip()
        for pat in patterns:
            if pat.search(content):
                parent = parents.get(elem)
                if parent is not None:
                    parent.remove(elem)
                    removed += 1
                break
    print(f"  [SVG] Removed {removed} {label} text node(s).")


def patch_svg(in_svg, out_svg, font_scale=1.4):
    """Apply all SVG patches and write to out_svg."""
    register_namespaces(in_svg)
    tree = ET.parse(in_svg)
    root = tree.getroot()

    print(f"  [SVG] Root tag: {root.tag}")
    print(f"  [SVG] Total elements: {sum(1 for _ in root.iter())}")

    set_font_helvetica(root)
    scale_font_sizes(root, font_scale)       # scale proportionally, not flat
    remove_extra_colorbars(root)

    remove_text_matching(root, [
        re.compile(r"gene\s+distance", re.IGNORECASE),
        re.compile(r"distance\s*\(bp\)", re.IGNORECASE),
    ], label="'gene distance (bp)'")

    remove_text_matching(root, [
        re.compile(r"[Tt]op\s+\d+"),
    ], label="title")

    tree.write(out_svg, xml_declaration=True, encoding="unicode")
    print(f"  [SVG] Patched SVG written to {out_svg}")


def svg_to_png(in_svg, out_png, dpi=300):
    """Convert SVG -> PNG using cairosvg."""
    try:
        import cairosvg
        cairosvg.svg2png(url=in_svg, write_to=out_png, dpi=dpi)
        print(f"  [PNG] Written via cairosvg: {out_png}")
    except ImportError:
        sys.exit(
            "ERROR: cairosvg is not installed.\n"
            "Install it with:  pip install cairosvg\n"
            "Then re-run this script."
        )


# ── main ─────────────────────────────────────────────────────────────────────

def main():
    parser = argparse.ArgumentParser(
        description="Re-plot PAF1 linear top-N heatmap with custom formatting. "
                    "No config.yaml needed — reads existing pipeline output files."
    )
    parser.add_argument("--results",      default="results",
                        help="Pipeline results directory (default: results)")
    parser.add_argument("--prefix",       default="PAF1",
                        help="Comparison prefix (default: PAF1)")
    parser.add_argument("--top-n",        type=int, default=5000,
                        help="Top-N value used in pipeline (default: 5000)")
    parser.add_argument("--font-scale",   type=float, default=1.4,
                        help="Multiplicative font scale factor (default: 1.4). "
                             "All text is scaled proportionally so hierarchy is preserved. "
                             "Try 1.2, 1.4, 1.6 etc.")
    parser.add_argument("--plot-height",  type=float, default=12.6,
                        help="Heatmap height in cm (default: 12.6 ≈ 45%% of deepTools "
                             "default 28 cm). Adjust up/down to taste.")
    parser.add_argument("--color",        default="#B8860B",
                        help="Heatmap max colour hex (default: #B8860B dark gold). "
                             "Heatmap goes white -> this colour.")
    parser.add_argument("--labels",       nargs="+", default=None,
                        help='Sample labels e.g. --labels "+DMSO" "+TRI" "+FP"')
    parser.add_argument("--dpi",          type=int, default=300,
                        help="Output DPI (default: 300)")
    parser.add_argument("--out",          default=None,
                        help="Output PNG path. Default: "
                             "<results>/<prefix>_heatmap_linear_top<N>_custom.png")
    parser.add_argument("--keep-svg",     action="store_true",
                        help="Keep intermediate SVG files for inspection.")
    args = parser.parse_args()

    results = args.results.rstrip("/")
    prefix  = args.prefix
    top_n   = args.top_n

    matrix   = os.path.join(results, f"{prefix}_matrix_top{top_n}.gz")
    rng_file = os.path.join(results, f"{prefix}_linear_range.txt")

    for path in (matrix, rng_file):
        if not os.path.exists(path):
            sys.exit(f"ERROR: required file not found: {path}")

    _, zmax = read_range(rng_file)
    zmin = 0.0
    zmax = max(zmax, 0.0)

    hex_color = args.color.lstrip("#")
    color_arg = f"--colorList white,#{hex_color}"

    if args.labels:
        labels = " ".join(f'"{l}"' for l in args.labels)
    else:
        labels = f'"{prefix}"'

    out_png = args.out or os.path.join(
        results, f"{prefix}_heatmap_linear_top{top_n}_custom.png"
    )
    tmp_svg_raw     = out_png.replace(".png", "_raw.svg")
    tmp_svg_patched = out_png.replace(".png", "_patched.svg")

    # Step 1: plotHeatmap -> SVG
    cmd = build_plotHeatmap_cmd(
        matrix, tmp_svg_raw, zmin, zmax, color_arg, labels,
        plot_height=args.plot_height
    )
    run(cmd)

    # Step 2: patch SVG (font family, font scale, colorbars, labels, title)
    patch_svg(tmp_svg_raw, tmp_svg_patched, font_scale=args.font_scale)

    # Step 3: SVG -> PNG
    svg_to_png(tmp_svg_patched, out_png, dpi=args.dpi)

    # Clean up intermediate SVGs unless --keep-svg passed
    if not args.keep_svg:
        for f in (tmp_svg_raw, tmp_svg_patched):
            try:
                os.remove(f)
            except OSError:
                pass
    else:
        print(f"  [SVG] Intermediate files kept:\n    {tmp_svg_raw}\n    {tmp_svg_patched}")

    print(f"\nDone → {out_png}")


if __name__ == "__main__":
    main()