#!/usr/bin/env python3
"""Silver-mean diagnostics on the upper-decay crossings selected by analyze_rho_curve_shift.py."""
import argparse
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar

SILVER = 1 + np.sqrt(2)
GOLD = (1 + np.sqrt(5)) / 2


def radial_fit(theta, radius, model):
    if model == "archimedean":
        return np.linalg.lstsq(np.column_stack([np.ones(len(theta)), theta]), radius, rcond=None)[0]
    if model == "free_log":
        def loss(b):
            x = np.exp(b * theta)
            a = np.dot(x, radius) / np.dot(x, x)
            return np.mean((radius - a * x) ** 2)
        result = minimize_scalar(loss, bounds=(-12, 12), method="bounded")
        if not result.success:
            raise RuntimeError(f"Free spiral fit failed: {result.message}")
        b = result.x
    else:
        ratio = GOLD if model.startswith("gold") else SILVER
        b = (1 if model.endswith("out") else -1) * 2 * np.log(ratio) / np.pi
    x = np.exp(b * theta)
    return np.array([np.dot(x, radius) / np.dot(x, x), b])


def radial_predict(theta, model, pars):
    return pars[0] + pars[1] * theta if model == "archimedean" else pars[0] * np.exp(pars[1] * theta)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    args = parser.parse_args()
    ds = args.dataset
    out = ds / "silver_scaling_analysis"
    out.mkdir(exist_ok=True)
    data = pd.read_csv(ds / "gap_count_vs_delta_analysis/rho_shift_selected_observations.csv")
    raw = pd.read_csv(ds / "array_N_gaps_rho_Delta.csv")
    delta_min, delta_max = raw.Delta.min(), raw.Delta.max()
    models = ("archimedean", "free_log", "gold_out", "gold_in", "silver_out", "silver_in")
    lines, spirals = [], []
    fig, axes = plt.subplots(4, 4, figsize=(16, 15), subplot_kw={"projection": "polar"})
    for ax, (n, group) in zip(axes.flat, data.groupby("n")):
        group = group.sort_values("rho")
        rho = group.rho.to_numpy()
        delta = group.midpoint.to_numpy()
        theta = 2 * np.pi * (delta - delta_min) / (delta_max - delta_min)
        # Centering the angular coordinate improves the numerical conditioning of log spirals.
        center = theta.mean()
        t = theta - center
        slopes = [np.polyfit(rho, group[col], 1)[0] for col in ("Delta", "midpoint", "delta_upper")]
        jackknife = [np.polyfit(np.delete(rho, block), np.delete(delta, block), 1)[0]
                     for block in np.array_split(np.arange(len(rho)), 5)]
        intercept, slope = np.linalg.lstsq(np.column_stack([np.ones(len(rho)), rho]), delta, rcond=None)[0]
        rmse = np.sqrt(np.mean((delta - intercept - slope * rho) ** 2))
        lines.append(dict(n=n, n_points=len(rho), rho_min=rho.min(), rho_max=rho.max(),
                          slope=slope, intercept=intercept, relative_rmse=rmse / delta.mean(),
                          slope_block_jackknife_sd=np.std(jackknife, ddof=1),
                          slope_lower_bracket=slopes[0], slope_upper_bracket=slopes[2]))
        ax.plot(theta, rho, "k.", ms=2)
        order = np.argsort(theta)
        for model in models:
            pars = radial_fit(t, rho, model)
            errors = []
            for block in np.array_split(np.arange(len(rho)), 5):
                train = np.setdiff1d(np.arange(len(rho)), block)
                fold = radial_fit(t[train], rho[train], model)
                errors.extend(rho[block] - radial_predict(t[block], model, fold))
            spirals.append(dict(n=n, model=model, scale_at_mean_theta=pars[0], parameter_b=pars[1],
                                rmse=np.sqrt(np.mean((rho - radial_predict(t, model, pars)) ** 2)),
                                blocked_cv_rmse=np.sqrt(np.mean(np.square(errors)))))
            if model in ("archimedean", "free_log", "silver_out", "silver_in"):
                ax.plot(theta[order], radial_predict(t[order], model, pars), lw=1, label=model)
        ax.set_title(f"transition {n}")
    for ax in axes.flat[data.n.nunique():]:
        ax.set_visible(False)
    axes.flat[0].legend(fontsize=7, loc="upper right")
    fig.suptitle("Upper decay crossings: polar fits (linear Delta angle)")
    fig.tight_layout()
    fig.savefig(out / "upper_decay_polar_fits.png", dpi=150)
    plt.close(fig)
    lines = pd.DataFrame(lines)
    spirals = pd.DataFrame(spirals)
    lines.to_csv(out / "upper_decay_line_fits.csv", index=False)
    spirals.to_csv(out / "upper_decay_spiral_fits.csv", index=False)

    fig, ax = plt.subplots(figsize=(9, 5))
    ax.errorbar(lines.n, lines.slope, yerr=lines.slope_block_jackknife_sd, fmt="o-", label="slope, block-jackknife spread")
    ax.set(xlabel="transition n", ylabel="d Delta / d rho", title="Upper-decay line slopes: rho 1.5–4")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "upper_decay_slope_trends.png", dpi=150)
    plt.close(fig)

    sensitivity = []
    for upper in (2.5, 3.0, 4.0):
        for n, group in data[data.rho <= upper].groupby("n"):
            rho, delta = group.rho.to_numpy(), group.midpoint.to_numpy()
            slope, intercept = np.polyfit(rho, delta, 1)
            sensitivity.append(dict(rho_max=upper, n=n, n_points=len(rho), slope=slope,
                                    relative_rmse=np.sqrt(np.mean((delta - slope * rho - intercept) ** 2)) / delta.mean()))
    sensitivity = pd.DataFrame(sensitivity)
    sensitivity.to_csv(out / "slope_rho_window_sensitivity.csv", index=False)
    fig, ax = plt.subplots(figsize=(9, 5))
    for upper, group in sensitivity.groupby("rho_max"):
        ax.plot(group.n, group.slope, "o-", label=f"rho 1.5–{upper:g}")
    ax.set(xlabel="transition n", ylabel="d Delta / d rho", title="Line slopes depend on the rho window")
    ax.legend()
    fig.tight_layout()
    fig.savefig(out / "slope_rho_window_sensitivity.png", dpi=150)
    plt.close(fig)

    rhos = np.sort(raw.rho.unique())
    d_grid = np.geomspace(delta_min, delta_max, 800)
    raster = []
    for rho in rhos:
        g = raw[raw.rho == rho].sort_values("Delta")
        # Nearest measured Delta in the original coordinates, as in the homogeneous plots.
        d = g.Delta.to_numpy()
        idx = np.clip(np.searchsorted(d, d_grid), 1, len(d) - 1)
        idx -= (d_grid - d[idx - 1] < d[idx] - d_grid)
        raster.append(g.N_gaps.to_numpy()[idx])
    fig, ax = plt.subplots(figsize=(10, 7))
    mesh = ax.pcolormesh(np.log(rhos) / np.log(SILVER), np.log(d_grid) / np.log(SILVER),
                         np.asarray(raster).T, shading="nearest", cmap="viridis")
    fig.colorbar(mesh, ax=ax, label="N gaps (including zero)")
    ax.set(xlabel="log_silver(rho)", ylabel="log_silver(Delta)",
           title="Silver-base coordinates; nearest measured labels")
    fig.tight_layout()
    fig.savefig(out / "silver_log_rho_log_delta_homogeneous.png", dpi=150)
    plt.close(fig)
    g_ref = sensitivity[(sensitivity.rho_max == 2.5) & sensitivity.n.isin([4, 5])].slope.mean()
    fig, ax = plt.subplots(figsize=(10, 7))
    mesh = ax.pcolormesh(np.log(rhos) / np.log(SILVER), np.log(d_grid / g_ref) / np.log(SILVER),
                         np.asarray(raster).T, shading="nearest", cmap="viridis")
    fig.colorbar(mesh, ax=ax, label="N gaps (including zero)")
    ax.set(xlabel="log_silver(rho)", ylabel="log_silver(Delta / g_ref)",
           title=f"Nearest measured labels; g_ref={g_ref:.5f} (transitions 4–5, rho 1.5–2.5)")
    fig.tight_layout()
    fig.savefig(out / "silver_log_rho_log_delta_over_gref_homogeneous.png", dpi=150)
    plt.close(fig)

    residuals = pd.read_csv(ds / "gap_count_vs_delta_analysis/collapsed_residuals.csv")
    grouped = residuals.groupby("n").resid.mean()
    t = np.log(grouped.index.to_numpy(float))
    y = grouped.to_numpy()
    y -= np.polyval(np.polyfit(t, y, 4), t)
    period = np.log(SILVER)
    design = np.column_stack([np.cos(2 * np.pi * t / period), np.sin(2 * np.pi * t / period)])
    def explained(values):
        prediction = design @ np.linalg.lstsq(design, values, rcond=None)[0]
        return 1 - np.sum((values - prediction) ** 2) / np.sum(values ** 2)
    observed = explained(y)
    rng = np.random.default_rng(0)
    null = [explained(rng.permutation(y)) for _ in range(1000)]
    pd.DataFrame([dict(period=period, variance_explained=observed,
                       permutation_p=(1 + np.sum(np.array(null) >= observed)) / 1001,
                       permutations=1000)]).to_csv(out / "silver_period_test.csv", index=False)
    print("Line slopes:\n", lines.to_string(index=False))
    print("Spiral median CV:\n", spirals.groupby("model").blocked_cv_rmse.median())
    print("Silver-period test:", observed, (1 + np.sum(np.array(null) >= observed)) / 1001)


if __name__ == "__main__":
    main()
