# FRAP fitting code

Code for the FRAP data of the manuscript *Transcription machinery clustering by Integrator synchronizes histone gene expression*: Halo-Rpb1 (Pol II), Halo-Spt5 and Halo-PAF1 bleached at a single histone locus body (HLB), and at a region of nucleoplasm outside HLBs, in G- and S-phase nurse cells under DMSO, triptolide (TRI) or flavopiridol (FP). The experiments are described in the Methods sections "FRAP experiments" and "Fitting of FRAP recovery curves".

## Steps

| Step | Folder | What it does | Figures |
|---|---|---|---|
| 1 | `01_normalization/` | three-step normalisation of the raw ROI intensity traces; assembles one matrix of recovery curves per factor, phase and ROI | all FRAP panels |
| 2 | `02_single_exponential/` | single-exponential fit `F(t) = A(1 - e^-kt) + C` to the mean recovery curve; half-life `t½ = ln2 / k` | Fig. 3B-C, 3F-G, Ext. Data Fig. 5 |
| 3 | `03_multi_exponential/` | double- vs triple-exponential comparison with AIC/BIC; joint Pol II + Spt5 fit with one shared rate constant and bootstrap confidence intervals; component-fraction plot | Ext. Data Fig. 6A-B |

Upstream of step 1, xy-drift was corrected in FIJI with the Template Matching plugin (<https://sites.google.com/site/qingzongtseng/template-matching-ij-plugin>), and movies with visible z-drift were discarded. That step is not scripted.

Each step folder has a README with inputs, outputs and the settings used for the published figures.

## Data layout

Raw and intermediate FRAP data are not tracked here (see `.gitignore`); they stay on lab storage. The scripts expect:

```
<factor>_<condition>/           one subfolder per bleached nucleus, named ..-G or ..-S
  *.csv                         FIJI ROI measurements: bleached spot (R1),
                                nucleoplasm outside the HLB (R2), whole
                                nucleus/unbleached reference, background
```

Step 1 turns that into `combined_ratio_r1_norm_first4_<G|S>.csv` (and the `r2` equivalents): one column per nucleus, one row per time point, which is what steps 2 and 3 read.

## Software

Python 3 with numpy, pandas, scipy, matplotlib and seaborn. Steps 1 and 2 open a folder-picker dialog and therefore need tkinter and a display.

## Scope of this folder

Only the code that produced published figures is included. Earlier versions of these scripts, the per-curve component plots, the Excel and Prism fitting sheets used while exploring the data, and the easyFRAP/FrapBot benchmarking are not part of the published analysis and are not tracked here.

Two points of provenance that the Methods do not currently state:

- **Outlier removal in step 2 was not uniform.** The Pol II and Spt5 panels were produced with the one-sided IQR filter at `Q3 + 0.25 x IQR`; the PAF1 panel was produced with no outlier removal. Both scripts are included, named for what they do.
- **The Methods describe a different estimator.** The Methods text describes the recovered fraction as the mean of the last 11 points and the half-time as an interpolation of the curve at the half-recovered fraction. The published half-lives come from the single-exponential fit in step 2, as stated in the Fig. 3 legend. The two estimators differ by roughly 20-40% on these curves.

## Reproducibility check

`03_multi_exponential/plot_component_fractions.py` was re-run from this repository on 2026-12-21 and reproduces every percentage in Ext. Data Fig. 6B exactly. The published panel differs only in cosmetic relabelling done afterwards.
