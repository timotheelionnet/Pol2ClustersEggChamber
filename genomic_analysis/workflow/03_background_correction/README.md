# Step 3: background correction

`subtract_background.py` reads `background_pairs.txt`:
- `input_dir <folder>`: replicate-mean bigWigs (default `../../data/bigwig_average`)
- `output_dir <folder>`: output folder (default `../../data/bigwig_corrected`)
- one line per sample: `<sample mean>.bw <matched non-Halo control mean>.bw`

For each pair it runs `bigwigCompare --operation subtract` and writes `<sample>_bg_corrected.bw`. The control is the non-Halo (*w1118*) mean of the same treatment, processed identically.

Run from this folder: `python3 subtract_background.py`. Requires deepTools.
