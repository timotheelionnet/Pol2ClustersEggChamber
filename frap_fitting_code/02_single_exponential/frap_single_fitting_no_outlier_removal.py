import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
import os
import tkinter as tk
from tkinter import filedialog

# ── Interactive folder selection ───────────────────────────────────────────────
root = tk.Tk()
root.withdraw()
root.attributes("-topmost", True)

folder_path = filedialog.askdirectory(
    title="Select folder containing FRAP CSV files"
)

if not folder_path:
    print("No folder selected. Exiting.")
    exit()

csv_files = sorted([
    os.path.join(folder_path, f)
    for f in os.listdir(folder_path)
    if f.lower().endswith(".csv")
])

if not csv_files:
    print(f"No CSV files found in:\n  {folder_path}")
    exit()

print(f"\nFound {len(csv_files)} CSV file(s) in: {folder_path}")
for f in csv_files:
    print(f"  • {os.path.basename(f)}")

# ── Output folder ──────────────────────────────────────────────────────────────
out_dir = os.path.join(folder_path, "frap_results")
os.makedirs(out_dir, exist_ok=True)

# ── FRAP recovery model ────────────────────────────────────────────────────────
def frap_model(t, A, k, C):
    """
    Single-exponential FRAP recovery:
        F(t) = A * (1 - exp(-k*t)) + C
    """
    return A * (1 - np.exp(-k * t)) + C

# ── Collect all results across files ──────────────────────────────────────────
all_results = []

# ── Process each CSV ───────────────────────────────────────────────────────────
for csv_path in csv_files:
    file_label = os.path.splitext(os.path.basename(csv_path))[0]
    print(f"\nProcessing: {file_label}")

    try:
        df = pd.read_csv(csv_path, header=None)
    except Exception as e:
        print(f"  [ERROR] Could not read file: {e}")
        continue

    time_col = df.iloc[:, 0].values.astype(float)
    curves   = df.iloc[:, 1:]

    # ── Compute mean ± SEM across all curves at each timepoint ────────────────
    y_mean = curves.mean(axis=1).values.astype(float)
    y_sem  = curves.sem(axis=1).values.astype(float)
    y_std  = curves.std(axis=1).values.astype(float)
    n_curves = curves.shape[1]

    # Drop timepoints where mean is NaN
    mask   = ~np.isnan(y_mean)
    t_fit  = time_col[mask]
    y_fit  = y_mean[mask]
    y_err  = y_sem[mask]
    y_s    = y_std[mask]

    print(f"  Averaging {n_curves} curves over {len(t_fit)} timepoints")

    # ── Fit each individual curve to get per-curve half-lives ─────────────────
    individual_half_lives = []
    for i in range(n_curves):
        raw_i  = curves.iloc[:, i]
        mask_i = raw_i.notna()
        t_i    = time_col[mask_i]
        y_i    = raw_i.values[mask_i].astype(float)
        try:
            A0_i = y_i.max() - y_i.min()
            popt_i, _ = curve_fit(
                frap_model, t_i, y_i,
                p0=[A0_i, 0.05, y_i[0]],
                bounds=([0, 1e-6, -np.inf], [np.inf, np.inf, np.inf]),
                maxfev=10000
            )
            hl_i = np.log(2) / popt_i[1]
            individual_half_lives.append(hl_i)
        except RuntimeError:
            pass   # skip curves that fail

    n_ok          = len(individual_half_lives)
    hl_indiv_mean = np.mean(individual_half_lives)  if n_ok > 0 else np.nan
    hl_indiv_sem  = (np.std(individual_half_lives, ddof=1) / np.sqrt(n_ok)
                     if n_ok > 1 else np.nan)
    hl_indiv_std  = np.std(individual_half_lives, ddof=1) if n_ok > 1 else np.nan

    print(f"  Individual fits: {n_ok}/{n_curves} succeeded  "
          f"t½ = {hl_indiv_mean:.1f} ± {hl_indiv_sem:.1f} (SEM)")

    try:
        A0 = y_fit.max() - y_fit.min()
        k0 = 0.05
        C0 = y_fit[0]

        popt, pcov = curve_fit(
            frap_model, t_fit, y_fit,
            p0=[A0, k0, C0],
            bounds=([0, 1e-6, -np.inf], [np.inf, np.inf, np.inf]),
            maxfev=10000
        )

        A_fit, k_fit, C_fit = popt
        perr = np.sqrt(np.diag(pcov))
        A_se, k_se, C_se   = perr

        # ── Half-life + uncertainty (delta method) ─────────────────────────────
        half_life    = np.log(2) / k_fit
        half_life_se = (np.log(2) / k_fit**2) * k_se

        half_life_ci95_lo = half_life - 1.96 * half_life_se
        half_life_ci95_hi = half_life + 1.96 * half_life_se
        half_life_ci95    = 1.96 * half_life_se          # ± half-width

        mobile_frac = (
            A_fit / (A_fit + C_fit)
            if (A_fit + C_fit) > 0 else np.nan
        )

        r_squared = 1 - (
            np.sum((y_fit - frap_model(t_fit, *popt)) ** 2) /
            np.sum((y_fit - np.mean(y_fit)) ** 2)
        )

        all_results.append({
            "file"                    : file_label,
            "n_curves"                : n_curves,
            "A"                       : round(A_fit,  6),
            "A_SE"                    : round(A_se,   6),
            "k"                       : round(k_fit,  6),
            "k_SE"                    : round(k_se,   6),
            "C"                       : round(C_fit,  6),
            "C_SE"                    : round(C_se,   6),
            # ── from fit on mean curve ─────────────────────────────────────────
            "half_life_mean_fit"      : round(half_life,         1),
            "half_life_±95CI"         : round(half_life_ci95,    1),
            "half_life_95CI_lo"       : round(half_life_ci95_lo, 1),
            "half_life_95CI_hi"       : round(half_life_ci95_hi, 1),
            # ── from individual fits ───────────────────────────────────────────
            "n_indiv_fit_ok"          : n_ok,
            "half_life_indiv_mean"    : round(hl_indiv_mean, 1) if not np.isnan(hl_indiv_mean) else np.nan,
            "half_life_indiv_SEM"     : round(hl_indiv_sem,  1) if not np.isnan(hl_indiv_sem)  else np.nan,
            "half_life_indiv_SD"      : round(hl_indiv_std,  1) if not np.isnan(hl_indiv_std)  else np.nan,
            # ── other ─────────────────────────────────────────────────────────
            "mobile_fraction"         : round(mobile_frac, 4) if not np.isnan(mobile_frac) else np.nan,
            "R2"                      : round(r_squared, 3),
            "fit_success"             : True
        })

        print(f"  Mean-curve fit : t½ = {half_life:.1f} ± {half_life_ci95:.1f} (95% CI)  R² = {r_squared:.3f}")

        # ── Plot ───────────────────────────────────────────────────────────────
        fig, ax = plt.subplots(figsize=(7, 5))

        # Individual curves in the background
        for i in range(n_curves):
            raw = curves.iloc[:, i]
            ax.plot(time_col, raw.values, color="steelblue",
                    alpha=0.2, lw=0.8)

        # Mean ± SEM as shaded ribbon
        ax.fill_between(t_fit, y_fit - y_err, y_fit + y_err,
                        alpha=0.35, color="steelblue", label="Mean ± SEM")
        ax.plot(t_fit, y_fit, color="steelblue", lw=2, label=f"Mean (n={n_curves})")

        # Fitted curve + 95% CI band (Monte Carlo)
        t_smooth = np.linspace(t_fit[0], t_fit[-1], 500)
        y_smooth = frap_model(t_smooth, *popt)

        rng = np.random.default_rng(42)
        try:
            param_samples = rng.multivariate_normal(popt, pcov, size=2000)
            param_samples = param_samples[param_samples[:, 1] > 0]
            curves_mc = np.array([frap_model(t_smooth, *p) for p in param_samples])
            y_lo = np.percentile(curves_mc, 2.5,  axis=0)
            y_hi = np.percentile(curves_mc, 97.5, axis=0)
            ax.fill_between(t_smooth, y_lo, y_hi,
                            alpha=0.25, color="red", label="Fit 95% CI")
        except np.linalg.LinAlgError:
            pass

        ax.plot(t_smooth, y_smooth, color="red", lw=2,
                label=(f"Fit: t½ = {half_life:.1f} ± {half_life_ci95:.1f} (95% CI)\n"
                       f"R² = {r_squared:.3f}"))

        ax.set_title(f"FRAP — {file_label}", fontsize=12)
        ax.set_xlabel("Frame")
        ax.set_ylabel("Norm. Intensity")
        ax.legend(fontsize=9)
        plt.tight_layout()

        fig_path = os.path.join(out_dir, f"{file_label}_fit.png")
        fig.savefig(fig_path, dpi=150, bbox_inches="tight")
        plt.close(fig)
        print(f"  Figure saved: {fig_path}")

        # Save averaged data + fit to CSV
        avg_df = pd.DataFrame({
            "frame"   : t_fit,
            "mean"    : y_fit,
            "SEM"     : y_err,
            "SD"      : y_s,
            "fit"     : frap_model(t_fit, *popt)
        })
        avg_csv = os.path.join(out_dir, f"{file_label}_averaged.csv")
        avg_df.to_csv(avg_csv, index=False)

    except RuntimeError as e:
        print(f"  [WARNING] Fit failed – {e}")
        all_results.append({
            "file"        : file_label,
            "n_curves"    : n_curves,
            "fit_success" : False,
            **{key: np.nan for key in
               ["A","A_SE","k","k_SE","C","C_SE",
                "half_life_mean_fit","half_life_±95CI",
                "half_life_95CI_lo","half_life_95CI_hi",
                "n_indiv_fit_ok",
                "half_life_indiv_mean","half_life_indiv_SEM","half_life_indiv_SD",
                "mobile_fraction","R2"]}
        })

# ── Save combined results ──────────────────────────────────────────────────────
all_df       = pd.DataFrame(all_results)
combined_csv = os.path.join(out_dir, "all_frap_results.csv")
all_df.to_csv(combined_csv, index=False)

# ── Pretty console summary ─────────────────────────────────────────────────────
print("\n══ Half-life Summary (all files) ══════════════════════════════════════")
ok = all_df[all_df["fit_success"] == True].copy()
ok["t½_mean_fit (± 95CI)"] = (
    ok["half_life_mean_fit"].map("{:.1f}".format) + " ± " +
    ok["half_life_±95CI"].map("{:.1f}".format)
)
ok["t½_indiv (± SEM)"] = (
    ok["half_life_indiv_mean"].map("{:.1f}".format) + " ± " +
    ok["half_life_indiv_SEM"].map("{:.1f}".format)
)
ok["95 % CI"] = (
    "[" + ok["half_life_95CI_lo"].map("{:.1f}".format) +
    ", " + ok["half_life_95CI_hi"].map("{:.1f}".format) + "]"
)
print(ok[["file", "n_curves", "t½_mean_fit (± 95CI)",
          "t½_indiv (± SEM)", "95 % CI", "R2"]].to_string(index=False))
print(f"\nAll results saved to : {combined_csv}")
print(f"Output folder        : {out_dir}")