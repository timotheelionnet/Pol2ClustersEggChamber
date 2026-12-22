# Pol2ClustersEggChamber

Code for the manuscript *Transcription machinery clustering by Integrator synchronizes histone gene expression*.

| Folder | Contents |
|---|---|
| [`image_analysis/`](image_analysis/) | Imaging analysis of transcription machinery clusters in egg chamber nuclei: Fiji macros (`fiji/`) for nucleus segmentation and cluster detection, MATLAB scripts (`matlab/`) for quantification and plotting, and documentation (`doc/`). `readme.txt` describes the MIJ (ImageJ in MATLAB) setup. |
| [`genomic_analysis/`](genomic_analysis/) | CUT&RUN processing and analysis (Pol II, Spt5 and PAF1; DMSO, triptolide and flavopiridol): read processing to spike-in-scaled bigWigs, replicate averaging, background correction, promoter heatmaps (Fig. S3A-C) and histone gene quantification (Fig. 2E-P). See [`genomic_analysis/README.md`](genomic_analysis/README.md). |
| [`frap_fitting_code/`](frap_fitting_code/) | FRAP recovery curve analysis: three-step normalization of the raw ROI traces, single-exponential half-lives (Fig. 3B-C, 3F-G and Ext. Data Fig. 5), and the multi-exponential AIC/BIC comparison and joint Pol II + Spt5 fit (Ext. Data Fig. 6A-B). See [`frap_fitting_code/README.md`](frap_fitting_code/README.md). |

## Data

- CUT&RUN sequencing data: GEO [GSE334998](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE334998). Raw reads are in SRA (BioProject [PRJNA1477082](https://www.ncbi.nlm.nih.gov/bioproject/PRJNA1477082)); per-replicate and background-corrected bigWigs are GEO supplementary files.
- Custom *Drosophila* genome used for the CUT&RUN alignments (dm6 with the histone locus represented by a single consensus repeat unit): release [`genome-v1`](../../releases/tag/genome-v1) of this repository. See [`genomic_analysis/genome/README.md`](genomic_analysis/genome/README.md).
