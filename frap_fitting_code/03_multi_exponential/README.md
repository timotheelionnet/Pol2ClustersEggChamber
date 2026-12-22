# Step 3 - Multi-exponential fitting

Ext. Data Fig. 6: how many kinetic components the recovery at HLBs requires, and how their amplitudes shift between G and S phase and with flavopiridol.

## `fit_multiexponential_bootstrap.py`

Fits normalised recovery curves to

```
double:  f(t) = 1 + A1 e^-a1t + A2 e^-a2t
triple:  f(t) = 1 + A0 e^-a0t + A1 e^-a1t + A2 e^-a2t
```

with bounded parameters, and produces both panels of Ext. Data Fig. 6:

- **Panel A** - double against triple fit on one dataset, with residuals and an AIC/BIC table (`calculate_aic_bic`). The double fit leaves temporally correlated residuals; the triple does not, and both criteria prefer it despite the extra parameters.
- **Panel B** - the joint fit. Replicate traces for Pol II and for Spt5 in a matching condition are interpolated onto a common time grid and averaged, then the two mean curves are fitted **simultaneously** to a three-component model in which one rate constant is shared between the factors and all amplitudes and the other two rates are factor-specific. The rationale is that Pol II and Spt5 are in a stable complex during pausing and elongation, so that state's rate should be the same for both. Confidence intervals come from bootstrap resampling.

The rate of the fast component is **fixed**, not fitted. It is determined beforehand by fitting the nucleoplasmic traces recorded outside the HLB (the `ratio_r2` matrices from step 1) with the same multi-component model; the script prompts for that value (`get_fast_rate_options` / `get_fast_rate_input`). The values used were 3.2-3.7 s.

Run it from the folder holding the curve matrices:

```
python3 fit_multiexponential_bootstrap.py
```

It lists the CSVs in the working directory and prompts for the two datasets, the shared component and the fast rate.

## `plot_component_fractions.py` and `component_fractions.csv`

The stacked-bar panel of Ext. Data Fig. 6B. Amplitudes are grouped as short (< 10 s), intermediate (10-100 s) and long (> 100 s); bars are grouped by factor and phase, DMSO in grey beside FP in the phase colour.

`component_fractions.csv` holds the eight fitted amplitude triplets with their bootstrap SEMs, transcribed from the fitting runs above. The script reads it from the working directory and writes `component_fractions.png`.

```
python3 plot_component_fractions.py
```

**Reproducibility check.** Re-run from this repository on 2026-12-21: every percentage matches the published Ext. Data Fig. 6B exactly. The published panel differs only in cosmetic relabelling applied afterwards (the G/S and -/+ annotations, and the factor headers).

## Note on the filenames

These two scripts were named `dual_frap_bootstrap_with_AIC&BIC_probably_useless.py` and `plot_frap_data.py` during the analysis, and the fitting script was kept in a folder of exploratory work despite its name - it is the version that carries the AIC/BIC calculation used in the published panel, and is otherwise a superset of the earlier `dual_frap_bootstrap` scripts. An earlier Python implementation of the joint fit was named `frap_fit.r` despite not being R; it is superseded by the script here and is not included.
