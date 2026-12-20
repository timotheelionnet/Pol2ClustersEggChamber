# Step 2: replicate averaging

`average_replicates.sh` runs `bigwigCompare --operation mean --binSize 5 --skipNAs` for each line of `replicate_pairs.txt` (`<replicate 1>.bw <replicate 2>.bw <output>.bw`), four pairs in parallel, in the folder given by `BW_DIR` (default `../../data/bigwig_per_replicate`). A log is written to `average_bigwigs.log` and `logs/`.

Run from this folder: `BW_DIR=../../data/bigwig_per_replicate bash average_replicates.sh`. Requires deepTools.

Edit `replicate_pairs.txt` to list the replicate pairs to average. The replicate means used in the following steps are placed in `../../data/bigwig_average/`.
