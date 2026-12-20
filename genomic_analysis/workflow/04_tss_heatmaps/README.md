# Step 4: promoter heatmaps and metaplots (Fig. S3A-C)

`plot_tss_heatmaps.py`, with one config per factor (`config_Pol2.yaml`, `config_Spt5.yaml`, `config_PAF1.yaml`):
- `computeMatrix reference-point` around the transcription start sites in `dm6_TSS.bed` (+/- 1 kb, 10 bp bins) for the DMSO, TRI and FP background-corrected bigWigs (`../../data/bigwig_corrected/`); signal clamped at a small positive minimum; regions in the config's blacklist removed;
- rows ordered by the DMSO control; full and top-5,000 matrices, linear and signed log2(x + 1);
- `plotHeatmap` and `plotProfile` with a colour range shared by the samples (`<prefix>_linear_range.txt`, `<prefix>_log2_range.txt`).

Run from this folder: `python3 plot_tss_heatmaps.py --config config_Pol2.yaml --results results_Pol2` (same for Spt5 and PAF1). Requires deepTools and Python 3 with numpy, PyYAML and pyBigWig.

`restyle_heatmap_figure.py` re-draws `<prefix>_heatmap_linear_top5000.png` from the step-4 output in the figure style (Helvetica, no axis label or title, a single colour bar, adjustable plot height) and writes `<prefix>_heatmap_linear_top5000_custom.png`. Example: `python3 restyle_heatmap_figure.py --results results_PAF1 --prefix PAF1`. Requires deepTools and cairosvg.

Reproducibility check: re-running this step on the original background-corrected bigWigs gives matrices identical to the original output (linear matrices exactly; log2 matrices within 2e-15) and the same colour ranges.
