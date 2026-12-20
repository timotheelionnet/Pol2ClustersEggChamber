# Step 5: gene-level quantification (Fig. 2E-P)

1. `compute_gene_signal.sh <folder with per-replicate bigWigs> [dm6_genes.bed]`: UCSC `bigWigAverageOverBed` for each bigWig over the genes in `dm6_genes.bed` (which includes `His_combined`, the histone repeat unit of the custom genome). Writes `<sample>_gene_sums.tab` (name, size, covered, sum, mean0, mean).
2. `Rscript quantify_histone_genes.R`, run in the folder with the `*_gene_sums.tab` files and `histone_genes.txt` (the genes to report): summed signal per gene and replicate; the matched non-Halo background (per treatment, averaged over replicates) is subtracted; the control and treatment values are divided by the mean background-corrected DMSO control of that gene. Writes `normalized_ratios_<factor>_<drug>_individual.txt`, `normalized_ratios_all_comparisons.txt` and replicate-level plots. Requires R with dplyr, readr and tidyr.

Run from this folder, for example: `bash compute_gene_signal.sh ../../data/bigwig_per_replicate` and then `Rscript quantify_histone_genes.R`.

Reproducibility check: re-running this step on the original per-replicate bigWigs reproduces the original gene-level signal (same genes and values) and the original ratio tables (`normalized_ratios_<factor>_<drug>_individual.txt` identical; `normalized_ratios_all_comparisons.txt` within floating-point rounding, 1e-14).
