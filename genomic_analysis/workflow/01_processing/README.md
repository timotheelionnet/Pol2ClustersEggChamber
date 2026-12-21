# Step 1: processing (FASTQ to spike-in-scaled bigWigs)

`Snakefile` (Snakemake), with one config per sequencing batch:
- `config_batch1.yaml`: batch 1 (samples BS28491A-BS28498A)
- `config_batch2.yaml`: batch 2 (samples BS29327A-BS29350A)

Rules:
1. `fastqc`: read quality report.
2. `trim_galore`: adapter and quality trimming in paired-end mode (`--quality 20 --length 20`).
3. `align_ecoli`: Bowtie2 `--local --very-sensitive-local` to *E. coli* K-12 MG1655 (spike-in reads).
4. `align_dmel`: Bowtie2 `--local --very-sensitive-local --no-unal` to the custom dm6 genome (`dm6_histone_consensus_masked`), sorting, MAPQ >= 30, reads on the mitochondrial genome removed.
5. `bam_to_bigwig`: scale factor = 700,000 / mapped *E. coli* reads (written to `scaling_factors.txt`); `bamCoverage --binSize 5 --scaleFactor <factor> --normalizeUsing None --extendReads --centerReads`.

Run from this folder: `snakemake --cores 8 --configfile config_batch1.yaml` (then `config_batch2.yaml`).

Inputs: `../../data/fastq/batch1/` and `../../data/fastq/batch2/` (`*_R1_001.fastq.gz`, `*_R2_001.fastq.gz`), Bowtie2 indexes in `../../resources/`. Output: `results*/bigwig/<sample>.bw`. For the following steps the per-replicate bigWigs are named `<factor>_<condition>-rep<n>.bw` and placed in `../../data/bigwig_per_replicate/`.
