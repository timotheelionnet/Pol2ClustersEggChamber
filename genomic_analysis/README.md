# CUT&RUN processing and analysis code

Code for the Halo CUT&RUN data of the manuscript *Transcription machinery clustering by Integrator synchronizes histone gene expression*: Pol II (Halo-Rpb1), Spt5 and PAF1 in *Drosophila* stage-10 ovaries treated with DMSO, triptolide (TRI) or flavopiridol (FP), with non-Halo (*w1118*) ovaries as negative controls and *E. coli* DNA as spike-in. The procedures are described in the Methods sections "CUT&RUN library preparation" and "CUT&RUN data processing".

Sequencing data: GEO **GSE334998**. The raw reads (paired FASTQ) are in SRA, BioProject PRJNA1477082, linked from each GEO sample; the per-replicate and background-corrected bigWigs are GEO supplementary files.

## Workflow

| Step | Folder | What it does | Figures |
|---|---|---|---|
| 1 | `workflow/01_processing/` | Snakemake workflow: FastQC; Trim Galore (paired end, quality 20, minimum length 20); Bowtie2 (`--local --very-sensitive-local`) to *E. coli* K-12 (spike-in) and to the custom dm6 genome; SAMtools sorting, MAPQ >= 30, mitochondrial reads removed; spike-in scale factor = 700,000 / mapped *E. coli* reads; `bamCoverage` (5 bp bins, `--extendReads --centerReads`) | all |
| 2 | `workflow/02_average_replicates/` | mean of replicate bigWigs (`bigwigCompare --operation mean`) | all |
| 3 | `workflow/03_background_correction/` | subtraction of the averaged non-Halo control of the matching treatment (`bigwigCompare --operation subtract`) | all |
| 4 | `workflow/04_tss_heatmaps/` | signal around transcription start sites (+/- 1 kb, 10 bp bins), top 5,000 promoters ordered by the DMSO control; heatmaps and metaplots (computeMatrix, plotHeatmap, plotProfile) | Fig. S3A-C |
| 5 | `workflow/05_gene_quantification/` | signal summed over each gene per replicate, background subtraction with the matched non-Halo controls, normalisation to the mean DMSO control; replicate-level plots | Fig. 2E-P |

Fig. 2D and Fig. S3D are IGV views of the averaged, background-corrected bigWigs at the histone locus and at *hsp83*.

Each step folder has a README with the details, inputs and outputs.

## Reference genome

The custom dm6 genome, in which the histone locus is represented by a single consensus repeat unit, is attached to the timotheelionnet/Pol2ClustersEggChamber repository as release `genome-v1`. See `genome/README.md`.

## How to run

Each step is run from inside its own folder. Paths in the configs and scripts are relative to that folder and expect the following layout inside `genomic_analysis/` (not tracked by git):

```
resources/   Bowtie2 indexes: dm6_histone_consensus_masked.*.bt2 (custom genome), ecoli_k12.*.bt2 (spike-in)
data/
  fastq/batch1/              paired FASTQ (*_R1_001.fastq.gz, *_R2_001.fastq.gz) from SRA (GEO GSE334998)
  fastq/batch2/
  bigwig_per_replicate/      spike-in-scaled bigWigs, one per replicate (step 1), named <factor>_<condition>-rep<n>.bw
  bigwig_average/            replicate means (step 2)
  bigwig_corrected/          replicate means minus the matched non-Halo control (step 3)
```

**Setup.** Genome: `gh release download genome-v1 --repo timotheelionnet/Pol2ClustersEggChamber`, then `gunzip dm6_histone_consensus_masked.fa.gz` and `bowtie2-build dm6_histone_consensus_masked.fa resources/dm6_histone_consensus_masked`. Spike-in: *E. coli* K-12 MG1655 (RefSeq NC_000913.3), `bowtie2-build ecoli_k12.fasta resources/ecoli_k12`.

**Software.** FastQC, Trim Galore, Bowtie2, SAMtools, deepTools (bamCoverage, bigwigCompare, computeMatrix, plotHeatmap, plotProfile), Snakemake, UCSC `bigWigAverageOverBed`; Python 3 with numpy, PyYAML and pyBigWig (cairosvg for `restyle_heatmap_figure.py`); R with dplyr, readr and tidyr.

| Step | Command (inside the step folder) | Output |
|---|---|---|
| 1 | `snakemake --cores 8 --configfile config_batch1.yaml`, then the same with `config_batch2.yaml` | `results*/bigwig/<sample>.bw`, `results*/scaling_factors.txt` |
| 2 | `BW_DIR=../../data/bigwig_per_replicate bash average_replicates.sh` | replicate-mean bigWigs |
| 3 | `python3 subtract_background.py` | `<sample>_bg_corrected.bw` in `data/bigwig_corrected/` |
| 4 | `python3 plot_tss_heatmaps.py --config config_Pol2.yaml --results results_Pol2` (same for `config_Spt5.yaml` and `config_PAF1.yaml`) | matrices, heatmaps and metaplots |
| 5 | `bash compute_gene_signal.sh ../../data/bigwig_per_replicate`, then `Rscript quantify_histone_genes.R` | `normalized_ratios_<factor>_<drug>_individual.txt` and plots |

**Reproducibility check.** Steps 4 and 5 were re-run from this repository on the original bigWigs. They reproduce the original results: all heatmap matrices are identical (log2-transformed matrices within 2e-15), the gene-level ratio tables behind Fig. 2E-P are identical, and so is the gene-level signal of step 5. Heatmap images drawn with other deepTools or matplotlib versions can differ in size and pixel detail.
