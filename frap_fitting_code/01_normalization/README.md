# Step 1 - Normalisation of raw FRAP traces

`frap_normalize.py` turns FIJI ROI measurements into normalised recovery curves, implementing the three-step normalisation of the Methods.

## Input

One subfolder per bleached nucleus, each named with a `-G` or `-S` suffix for the endocycle phase, and each containing four CSVs exported from FIJI (the script matches them by suffix, and reads the column whose name contains `mean`):

| File | ROI |
|---|---|
| `*-R1.csv` | the bleached spot: the Pol II / Spt5 / PAF1 cluster at the HLB |
| `*-R2.csv` | a bleached region of nucleoplasm outside the HLB |
| `*-all.csv` | an unbleached reference region, to correct for acquisition bleaching |
| `*-bg.csv` | background, a region outside any nucleus |

## What it computes

For each nucleus, with `mean` the ROI intensity at each time point:

1. background subtraction and reference normalisation, in one ratio:
   `ratio_rN = (RN - bg) / (all - bg)`
2. normalisation to the pre-bleach level: divide by the mean of the first four frames (the four pre-bleach images), so the pre-bleach value is 1.

## Output

Per nucleus, a CSV with `ratio_r1_normalized`, `ratio_r2_normalized`, `ratio_r1_norm_first4` and `ratio_r2_norm_first4`. The `_norm_first4` columns are the ones used downstream.

Per factor and condition, four combined matrices, one column per nucleus and one row per time point, built by splitting the subfolders on their `-G` / `-S` suffix:

```
combined_ratio_r1_norm_first4_G.csv    at HLBs, G phase
combined_ratio_r1_norm_first4_S.csv    at HLBs, S phase
combined_ratio_r2_norm_first4_G.csv    outside HLBs, G phase
combined_ratio_r2_norm_first4_S.csv    outside HLBs, S phase
```

Columns are padded with NaN to the length of the longest trace.

## How to run

```
python3 frap_normalize.py
```

It opens a dialog; select the parent directory that holds the per-nucleus subfolders. Outputs are written next to the inputs.

## Note

Between this step and steps 2-3, recovery curves with intensity jumps (residual drift or focus loss) were removed by hand. That curation is not scripted; the Prism files kept with the source data record which curves were dropped.
