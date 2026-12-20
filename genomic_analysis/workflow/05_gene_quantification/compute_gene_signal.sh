#!/bin/bash
# Signal summed over each gene for every per-replicate bigWig (input to quantify_histone_genes.R).
# Writes <sample>_gene_sums.tab with the columns of UCSC bigWigAverageOverBed: name, size, covered, sum, mean0, mean.
# Note: the original command was not saved; this script was reconstructed from the format of the original output files
# and reproduces them exactly (same genes and values; only the row order differs).
# usage: compute_gene_signal.sh <folder with <sample>.bw> [gene BED = dm6_genes.bed]
BW_DIR=${1:?folder with per-replicate bigWigs}; BED=${2:-dm6_genes.bed}
for bw in "$BW_DIR"/*.bw; do
  s=$(basename "$bw" .bw)
  bigWigAverageOverBed "$bw" "$BED" "${s}_gene_sums.tab"
done
