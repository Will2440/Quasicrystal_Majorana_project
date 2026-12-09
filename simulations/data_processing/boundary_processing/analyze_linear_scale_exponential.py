#!/usr/bin/env python3
"""Fit exponential and power-law curves to linear-scale N_gaps(Delta) data."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import least_squares


MIN_COUNT = 2
MIN_RHO = 1.05


def fit_curve(delta, count, model):
    delta = np.asarray(delta, dtype=float)
    count = np.asarray(count, dtype=float)
    if model == "exponential":
        initial_rate, initial_intercept = np.polyfit(delta, np.log(count), 1)
        initial = [initial_intercept, np.log(max(-initial_rate, 1e-4))]

        def predict(p, x):
            return np.exp(p[0] - np.exp(p[1]) * x)

    elif model == "power_law":
        initial_alpha, initial_intercept = np.polyfit(np.log(delta), np.log(count), 1)
        initial = [initial_intercept, np.log(max(-initial_alpha, 1e-4))]

        def predict(p, x):
            return np.exp(p[0] - np.exp(p[1]) * np.log(x))

    else:
        raise ValueError(f"Unknown model: {model}")

    result = least_squares(
        lambda p: predict(p, delta) - count,
        initial,
        bounds=([-30.0, -10.0], [30.0, 10.0]),
        max_nfev=5000,
    )
    if not result.success:
        raise RuntimeError(f"{model} fit failed: {result.message}")
    params = result.x
    predicted = predict(params, delta)
    return params, predicted, predict


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    args = parser.parse_args()
    output = args.dataset / "gap_count_vs_delta_analysis"
    output.mkdir(exist_ok=True)
    raw = pd.read_csv(args.dataset / "array_N_gaps_rho_Delta.csv")

    fit_rows, cv_rows, plot_data = [], [], {}
    for rho, curve in raw.groupby("rho"):
        curve = curve.sort_values("Delta")
        if rho < MIN_RHO or curve.N_gaps.max() < 8:
            continue
        peak = curve.N_gaps.max()
        delta_peak = curve.loc[curve.N_gaps >= 0.95 * peak, "Delta"].max()
        data = curve[(curve.Delta >= delta_peak) & (curve.N_gaps >= MIN_COUNT)]
        if len(data) < 20:
            continue
        x, y = data.Delta.to_numpy(), data.N_gaps.to_numpy(float)
        plot_data[rho] = (data, {})
        for model in ("exponential", "power_law"):
            params, fitted, predict = fit_curve(x, y, model)
            residual = fitted - y
            fit_rows.append(dict(
                rho=rho, model=model, n_samples=len(data), delta_peak=delta_peak,
                delta_min=x.min(), delta_max=x.max(),
                amplitude=float(np.exp(params[0])),
                rate_or_exponent=float(np.exp(params[1])),
                rmse=float(np.sqrt(np.mean(residual**2))),
                normalized_rmse=float(np.sqrt(np.mean(residual**2)) / peak),
                relative_rmse=float(np.sqrt(np.mean((residual / y)**2))),
                r_squared=float(1 - np.sum(residual**2) / np.sum((y - y.mean())**2)),
            ))
            plot_data[rho][1][model] = (params, predict)

            fold_errors = []
            folds = np.array_split(np.arange(len(x)), 5)
            for fold in folds:
                train = np.setdiff1d(np.arange(len(x)), fold)
                cv_params, _, cv_predict = fit_curve(x[train], y[train], model)
                fold_errors.extend(cv_predict(cv_params, x[fold]) - y[fold])
            cv_rows.append(dict(
                rho=rho, model=model, cv_rmse=float(np.sqrt(np.mean(np.asarray(fold_errors)**2))),
                cv_normalized_rmse=float(np.sqrt(np.mean(np.asarray(fold_errors)**2)) / peak),
            ))

    fits = pd.DataFrame(fit_rows)
    cv = pd.DataFrame(cv_rows)
    fits.to_csv(output / "linear_scale_exponential_and_power_fits.csv", index=False)
    cv.to_csv(output / "linear_scale_exponential_and_power_cv.csv", index=False)

    fit_summary = fits.groupby("model").agg(
        n_rho=("rho", "nunique"),
        median_rmse=("normalized_rmse", "median"),
        median_relative_rmse=("relative_rmse", "median"),
        median_r_squared=("r_squared", "median"),
    )
    cv_summary = cv.groupby("model").agg(
        median_cv_normalized_rmse=("cv_normalized_rmse", "median"),
        median_cv_rmse=("cv_rmse", "median"),
    )
    summary = fit_summary.join(cv_summary).reset_index()
    wins = cv.pivot(index="rho", columns="model", values="cv_normalized_rmse")
    summary["cv_wins"] = summary.model.map(wins.idxmin(axis=1).value_counts()).fillna(0).astype(int)
    summary.to_csv(output / "linear_scale_model_comparison.csv", index=False)
    per_rho = cv.pivot(index="rho", columns="model", values="cv_normalized_rmse").reset_index()
    per_rho["exponential_to_power_cv_ratio"] = per_rho.exponential / per_rho.power_law
    per_rho.to_csv(output / "linear_scale_cv_ratio_by_rho.csv", index=False)

    selected = [rho for rho in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0) if rho in plot_data]
    fig, axes = plt.subplots(2, 3, figsize=(16, 9), constrained_layout=True)
    for ax, rho in zip(axes.flat, selected):
        data, model_fits = plot_data[rho]
        x, y = data.Delta.to_numpy(), data.N_gaps.to_numpy(float)
        ax.plot(x, y, "k.", ms=3, label="observed")
        grid = np.linspace(x.min(), x.max(), 300)
        for model, (params, predict) in model_fits.items():
            ax.plot(grid, predict(params, grid), lw=1.4, label=model.replace("_", " "))
        ax.set(title=f"rho={rho:.1f}", xlabel="Delta", ylabel="N_gaps")
        ax.legend(fontsize=8)
    fig.suptitle("Linear-scale least-squares fits on the decaying branch")
    fig.savefig(output / "linear_scale_exponential_vs_power_fits.png", dpi=140)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(11, 5), constrained_layout=True)
    ax.semilogy(per_rho.rho, per_rho.exponential_to_power_cv_ratio, "o-", ms=3)
    ax.axhline(1, color="k", ls="--")
    ax.set(xlabel="rho", ylabel="exponential / power-law CV RMSE",
           title="Linear-scale holdout error ratio (below 1 favors exponential)")
    fig.savefig(output / "linear_scale_exponential_vs_power_cv.png", dpi=140)
    plt.close(fig)

    print(summary.to_string(index=False))
    print("median exponential/power CV ratio:",
          per_rho.exponential_to_power_cv_ratio.median())
    print("exponential wins:", int((wins.idxmin(axis=1) == "exponential").sum()),
          "of", len(wins), "rho curves")
    print("selected rho:", len(plot_data), "fit observations:", int(fits.n_samples.iloc[::2].sum()))


if __name__ == "__main__":
    main()
