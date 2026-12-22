# Step 2 - Single-exponential half-lives

The half-lives reported on the FRAP panels of Fig. 3B-C, Fig. 3F-G and Ext. Data Fig. 5.

## Model

Each recovery curve is fitted, from the bleach frame onwards, with

```
F(t) = A (1 - e^-kt) + C        t½ = ln2 / k
```

by non-linear least squares. The reported half-life is the fit to the **mean** curve across nuclei; its standard error comes from the standard error of `k` by the delta method, `SE(t½) = (ln2 / k²) SE(k)`. The panels print the 95% confidence interval, `1.96 x SE`.

Each curve is also fitted individually. Those per-curve half-lives are used only for outlier detection (below), not for the reported value.

## Two scripts, because outlier removal was not uniform

| Script | Outlier rule | Used for |
|---|---|---|
| `frap_single_fitting_no_outlier_removal.py` | none; every curve is kept | the PAF1 panel (Ext. Data Fig. 5C) |
| `frap_single_fitting_iqr_0.25.py` | a curve is dropped if its own t½ > `Q3 + 0.25 x IQR` of the per-curve half-lives | the Pol II and Spt5 panels |

The filter is **one-sided**: only curves slower than the threshold are dropped, never faster ones, so it moves the reported half-life downwards. It is applied only when at least four curves are present. The threshold, the per-curve half-lives and the identity of every dropped curve are printed to stdout.

This difference between panels is not stated in the Methods.

## Input

The `combined_ratio_r1_norm_first4_<G|S>.csv` / `..._r2_...` matrices from step 1: one column per nucleus, one row per time point, pre-bleach frames included.

## Output

Written to a results folder beside the inputs:

- `<file>_fit.png` - mean curve, SEM and fitted exponential per input file
- `<file>_averaged.csv` - the mean curve and SEM
- `all_frap_results.csv` - half-life, standard error, plateau, R² and the number of curves used, one row per input file

## How to run

```
python3 frap_single_fitting_iqr_0.25.py            # Pol II, Spt5
python3 frap_single_fitting_no_outlier_removal.py  # PAF1
```

Each opens a dialog; select the folder of combined matrices to fit. Every CSV in the folder is treated as one condition.

## Note on the fit window

These scripts fit the whole trace. Acquisitions ran for at least 300 s and in some cases past 400 s, and recovery at HLBs is demonstrably multi-exponential, so the single-exponential half-life depends on how much of the trace is included - by up to about 25% on the longest Pol II and Spt5 traces. The published values use the full trace in every case.
