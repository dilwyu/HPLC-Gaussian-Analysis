import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from scipy.optimize import curve_fit
from scipy.integrate import quad

PARAM_NAMES = ("baseline", "amplitude", "mu", "sigma")

def gaussian(t, y0, amp, mu, sigma):
    return y0 + amp * np.exp(-((t - mu) ** 2) / (2 * sigma ** 2))

config = {
    "csv_path": "data.csv",
    "slope": 1.25,          # Calibration slope (Area / Concentration)
    "intercept": 0.10,      # Calibration intercept
    "target_conc": 15.0,    # Target concentration
    "tol_low": 13.5,        # Lower acceptance limit
    "tol_high": 16.5        # Upper acceptance limit
}

# 1. Read CSV with Pandas and clean data
df = pd.read_csv(config["csv_path"])
df = df.dropna(subset=["sample_id", "time_min", "signal"]).sort_values(["sample_id", "time_min"]).reset_index(drop=True)

samples = sorted(df["sample_id"].unique())
results = []

# Create separate subplots: one panel per sample
fig, axes = plt.subplots(1, len(samples), figsize=(15, 4.5), sharey=True)
if len(samples) == 1:
    axes = [axes]

# 2. Evaluate each sample independently
for ax, sample_id in zip(axes, samples):
    sample_df = df[df["sample_id"] == sample_id]
    t_data = sample_df["time_min"].to_numpy(dtype=float)
    y_data = sample_df["signal"].to_numpy(dtype=float)

    # Initial parameter guesses and bounds
    y0_guess = np.min(y_data)
    amp_guess = np.max(y_data) - y0_guess
    mu_guess = t_data[np.argmax(y_data)]
    sigma_guess = max((t_data[-1] - t_data[0]) / 10.0, 1e-3)

    p0 = [y0_guess, amp_guess, mu_guess, sigma_guess]
    bounds = ([-np.inf, 0.0, t_data.min(), 1e-6], [np.inf, np.inf, t_data.max(), np.inf])

    popt, _ = curve_fit(gaussian, t_data, y_data, p0=p0, bounds=bounds, maxfev=10000)
    y0_fit, amp_fit, mu_fit, sigma_fit = popt

    # Goodness of fit (R^2)
    y_pred = gaussian(t_data, *popt)
    ss_res = np.sum((y_data - y_pred) ** 2)
    ss_tot = np.sum((y_data - np.mean(y_data)) ** 2)
    r2 = 1 - (ss_res / ss_tot) if ss_tot != 0 else np.nan

    # Peak area (analytical formula + numerical quad check)
    area_analytical = amp_fit * sigma_fit * np.sqrt(2 * np.pi)
    area_quad, _ = quad(
        lambda x: amp_fit * np.exp(-((x - mu_fit) ** 2) / (2 * sigma_fit ** 2)),
        t_data.min(),
        t_data.max()
    )

    # Concentration inference from calibration line
    estimated_conc = (area_analytical - config["intercept"]) / config["slope"]
    recovery_pct = (estimated_conc / config["target_conc"]) * 100

    if config["tol_low"] <= estimated_conc <= config["tol_high"]:
        status = "PASS"
    elif estimated_conc < config["tol_low"]:
        status = "LOW"
    else:
        status = "HIGH"

    results.append({
        "sample_id": sample_id,
        "mu_center": round(mu_fit, 4),
        "sigma_width": round(sigma_fit, 4),
        "height_A": round(amp_fit, 4),
        "R2": round(r2, 4),
        "area_analytical": round(area_analytical, 4),
        "area_quad": round(area_quad, 4),
        "estimated_conc": round(estimated_conc, 4),
        "recovery_pct": round(recovery_pct, 2),
        "inference": status
    })

    # Plot individual sample
    t_smooth = np.linspace(t_data.min(), t_data.max(), 300)
    y_smooth = gaussian(t_smooth, *popt)

    ax.scatter(t_data, y_data, s=16, alpha=0.75, label="Raw Data")
    ax.plot(t_smooth, y_smooth, linewidth=2, label=f"Fit ($R^2={r2:.3f}$)")
    ax.fill_between(t_smooth, y0_fit, y_smooth, alpha=0.25, label=f"Area={area_analytical:.2f}")
    ax.axvline(mu_fit, linestyle="--", linewidth=1.1, label=f"$\\mu={mu_fit:.2f}$")

    summary_box = f"Conc: {estimated_conc:.2f}\nRecovery: {recovery_pct:.1f}%\nStatus: {status}"
    ax.text(
        0.04, 0.95, summary_box,
        transform=ax.transAxes, va="top", ha="left", fontsize=8.5,
        bbox=dict(boxstyle="round,pad=0.3", facecolor="white", alpha=0.88)
    )

    ax.set_title(sample_id)
    ax.set_xlabel("Time (min)")
    ax.grid(True, alpha=0.3)
    ax.legend(loc="upper right", fontsize=8)

results_df = pd.DataFrame(results)
print("\n--- PER-SAMPLE GAUSSIAN ANALYSIS AND INFERENCE TABLE ---")
print(results_df.to_string(index=False))

results_df.to_csv("per_sample_results.csv", index=False)

axes[0].set_ylabel("Signal (y)")
plt.suptitle("Per-Sample Gaussian Curve Fitting and Concentration Inference", fontsize=12)
plt.tight_layout()
plt.show()