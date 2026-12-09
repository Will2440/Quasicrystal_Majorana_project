#!/usr/bin/env python3
"""Compare rho-dependence of fixed-gap transitions on the decay branch."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from scipy.optimize import minimize, minimize_scalar


MODELS = ("linear", "log_rho", "shifted_log", "quadratic", "saturating")
REFERENCE_RHO = 2.0
MIN_RHO = 1.5
TRAIN_MAX = 3.0
MAX_RHO = 4.0
MIN_N, MAX_N = 4, 30


def shape(rho, model, parameter=None):
    if model == "linear":
        return rho
    if model == "log_rho":
        return np.log(rho)
    if model == "shifted_log":
        return np.log(rho + parameter)
    if model == "saturating":
        return -np.expm1(-(rho - MIN_RHO) / parameter)
    raise ValueError(f"Unknown model: {model}")


def fit_curve(rho, delta, model):
    """Unweighted least squares in Delta, fit only on the supplied data."""
    if model == "quadratic":
        return np.linalg.lstsq(
            np.column_stack((np.ones(len(rho)), rho, rho ** 2)), delta, rcond=None
        )[0]
    if model in ("linear", "log_rho"):
        x = shape(rho, model)
        intercept, slope = np.linalg.lstsq(
            np.column_stack((np.ones(len(rho)), x)), delta, rcond=None
        )[0]
        return np.array([intercept, slope])
    bounds = (np.log(0.05), np.log(50.0)) if model == "saturating" else (np.log(0.001), np.log(101.5))

    def profile(log_parameter, return_coefficients=False):
        parameter = np.exp(log_parameter)
        if model == "shifted_log":
            parameter -= MIN_RHO
        x = shape(rho, model, parameter)
        intercept, slope = np.linalg.lstsq(np.column_stack((np.ones(len(rho)), x)), delta, rcond=None)[0]
        if return_coefficients:
            return np.array([intercept, slope, parameter])
        return np.mean(((intercept + slope * x - delta) / np.mean(delta)) ** 2)

    result = minimize_scalar(profile, bounds=bounds, method="bounded")
    if not result.success:
        raise RuntimeError(f"{model} model failed: {result.message}")
    return profile(result.x, return_coefficients=True)


def predict_curve(rho, model, params):
    if model == "quadratic":
        return params[0] + params[1] * rho + params[2] * rho ** 2
    return params[0] + params[1] * shape(
        rho, model, params[2] if model in ("saturating", "shifted_log") else None
    )


def shared_shape(rho, model, rho0, curvature=None):
    """Normalized shift factor S(rho), with S(2)=1."""
    if model == "linear":
        return (rho - rho0) / (REFERENCE_RHO - rho0)
    if model == "log_shift":
        return np.log(rho / rho0) / np.log(REFERENCE_RHO / rho0)
    if model == "flex_log":
        return np.log((rho + curvature) / (rho0 + curvature)) / np.log(
            (REFERENCE_RHO + curvature) / (rho0 + curvature)
        )
    if model == "saturating":
        return -np.expm1(-(rho - rho0) / curvature) / -np.expm1(
            -(REFERENCE_RHO - rho0) / curvature
        )
    raise ValueError(f"Unknown shared model: {model}")


def fit_shared(data, model):
    """Fit one shared shape and one amplitude per transition, equally weighting n."""
    bounds = (-5.0, MIN_RHO - 0.001) if model == "linear" else (0.001, MIN_RHO - 0.001)
    groups = list(data.groupby("n"))

    def objective(rho0, curvature=None, amplitudes=False):
        coeffs, errors = {}, []
        for n, g in groups:
            s = shared_shape(g.rho.to_numpy(), model, rho0, curvature)
            y = g.midpoint.to_numpy()
            amp = np.dot(s, y) / np.dot(s, s)
            coeffs[n] = amp
            errors.append(np.mean(((y - amp * s) / g.reference.iloc[0]) ** 2))
        return coeffs if amplitudes else np.mean(errors)

    if model in ("linear", "log_shift"):
        result = minimize_scalar(objective, bounds=bounds, method="bounded")
        if not result.success:
            raise RuntimeError(f"Shared {model} fit failed: {result.message}")
        rho0, curvature = result.x, None
    else:
        curvature_bounds = (0.001, 100.0) if model == "flex_log" else (0.05, 50.0)
        attempts = [
            minimize(lambda p: objective(p[0], np.exp(p[1])),
                     [1.0, np.log(start)], method="L-BFGS-B",
                     bounds=[bounds, tuple(np.log(curvature_bounds))],
                     options={"ftol": 1e-14, "gtol": 1e-10})
            for start in (1.0, 10.0, 40.0)
        ]
        successful = [result for result in attempts if result.success]
        if not successful:
            raise RuntimeError(f"Shared {model} fit failed: {[r.message for r in attempts]}")
        result = min(successful, key=lambda r: r.fun)
        rho0, curvature = result.x[0], np.exp(result.x[1])
    return rho0, curvature, objective(rho0, curvature, amplitudes=True)


def load_data(dataset):
    steps = pd.read_csv(dataset / "gap_count_vs_delta_analysis" / "survival_steps_Delta_n_of_rho.csv")
    ranges = pd.read_csv(dataset / "gap_count_vs_delta_analysis" / "data_range_per_rho.csv")
    d = steps.merge(ranges[["rho", "delta_peak"]], on="rho", validate="many_to_one")
    d = d[
        d.n.between(MIN_N, MAX_N)
        & d.rho.between(MIN_RHO, MAX_RHO)
        & (d.Delta >= d.delta_peak)
        & (d.delta_upper > d.Delta)
        & (d.rel_bracket <= 0.1)
    ].copy()
    d["midpoint"] = (d.Delta + d.delta_upper) / 2
    ref = d[np.isclose(d.rho, REFERENCE_RHO)][["n", "midpoint"]].rename(columns={"midpoint": "reference"})
    d = d.merge(ref, on="n", validate="many_to_one")
    counts = d.assign(is_train=d.rho <= TRAIN_MAX, is_test=d.rho > TRAIN_MAX).groupby("n")[
        ["is_train", "is_test"]
    ].sum().rename(columns={"is_train": "train", "is_test": "test"})
    good = counts[(counts.train >= 12) & (counts.test >= 8)].index
    d = d[d.n.isin(good)].sort_values(["n", "rho"])
    if d.empty:
        raise ValueError("No transitions have sufficient training, holdout and reference observations.")
    return d


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    args = parser.parse_args()
    out = args.dataset / "gap_count_vs_delta_analysis"
    data = load_data(args.dataset)
    train = data[data.rho <= TRAIN_MAX]
    test = data[data.rho > TRAIN_MAX]
    rows, predictions = [], []
    for n, group in data.groupby("n"):
        tr = group[group.rho <= TRAIN_MAX]
        te = group[group.rho > TRAIN_MAX]
        for model in MODELS:
            params = fit_curve(tr.rho.to_numpy(), tr.midpoint.to_numpy(), model)
            pred_train = predict_curve(tr.rho.to_numpy(), model, params)
            pred = predict_curve(te.rho.to_numpy(), model, params)
            ref = group.reference.iloc[0]
            rows.append(dict(n=n, model=model, train_points=len(tr), test_points=len(te),
                             intercept=params[0], slope=params[1],
                             scale=params[2] if len(params) == 3 else np.nan,
                             train_normalized_rmse=np.sqrt(np.mean(((tr.midpoint - pred_train) / ref) ** 2)),
                             test_normalized_rmse=np.sqrt(np.mean(((te.midpoint - pred) / ref) ** 2)),
                             test_bias_over_reference=np.mean((pred - te.midpoint) / ref)))
            for rho, actual, yhat in zip(te.rho, te.midpoint, pred):
                predictions.append(dict(n=n, model=model, rho=rho, midpoint=actual, predicted=yhat))
    fits = pd.DataFrame(rows)
    fits.to_csv(out / "rho_shift_per_transition.csv", index=False)
    pd.DataFrame(predictions).to_csv(out / "rho_shift_holdout_predictions.csv", index=False)

    shared_rows, shared_predictions = [], []
    for model in ("linear", "log_shift", "flex_log", "saturating"):
        rho0, curvature, amplitudes = fit_shared(train, model)
        for n, group in data.groupby("n"):
            for _, row in group.iterrows():
                pred = amplitudes[n] * shared_shape(row.rho, model, rho0, curvature)
                shared_predictions.append(dict(n=n, rho=row.rho, model=model,
                                               midpoint=row.midpoint, predicted=pred,
                                               reference=row.reference, is_test=row.rho > TRAIN_MAX))
        shared_rows.append(dict(model=model, rho0=rho0, curvature=curvature))
    shared = pd.DataFrame(shared_predictions)
    for item in shared_rows:
        subset = shared[shared.model == item["model"]]
        for label, flag in (("train", False), ("test", True)):
            part = subset[subset.is_test == flag].copy()
            part["sq"] = ((part.predicted - part.midpoint) ** 2 / part.reference ** 2)
            rmse_by_n = np.sqrt(part.groupby("n").sq.mean())
            item[f"{label}_median_normalized_rmse"] = rmse_by_n.median()
    pd.DataFrame(shared_rows).to_csv(out / "rho_shift_shared_models.csv", index=False)
    shared.to_csv(out / "rho_shift_shared_predictions.csv", index=False)
    data.to_csv(out / "rho_shift_selected_observations.csv", index=False)

    summary = fits.groupby("model").agg(
        transitions=("n", "size"), train_median_rmse=("train_normalized_rmse", "median"),
        test_median_rmse=("test_normalized_rmse", "median"),
        median_test_bias=("test_bias_over_reference", "median")
    ).reset_index()
    wide = fits.pivot(index="n", columns="model", values="test_normalized_rmse")
    summary["holdout_wins"] = summary.model.map(wide.idxmin(axis=1).value_counts()).fillna(0).astype(int)
    summary.to_csv(out / "rho_shift_model_comparison.csv", index=False)

    sensitivity = []
    for cutoff in (2.5, 3.0, 3.5):
        for endpoint in ("Delta", "midpoint", "delta_upper"):
            for model in MODELS:
                errors = []
                for _, group in data.groupby("n"):
                    tr = group[group.rho <= cutoff]
                    te = group[group.rho > cutoff]
                    params = fit_curve(tr.rho.to_numpy(), tr[endpoint].to_numpy(), model)
                    pred = predict_curve(te.rho.to_numpy(), model, params)
                    errors.append(np.sqrt(np.mean(((pred - te[endpoint]) / group.reference.iloc[0]) ** 2)))
                sensitivity.append(dict(train_max_rho=cutoff, endpoint=endpoint, model=model,
                                        median_test_normalized_rmse=np.median(errors)))
    pd.DataFrame(sensitivity).to_csv(out / "rho_shift_sensitivity.csv", index=False)

    fig, axes = plt.subplots(2, 3, figsize=(15, 8), constrained_layout=True)
    for ax, n in zip(axes.flat, (4, 7, 9, 15, 22, 30)):
        g = data[data.n == n]
        if g.empty:
            ax.set_visible(False)
            continue
        x = np.linspace(MIN_RHO, MAX_RHO, 200)
        ax.errorbar(g.rho, g.midpoint, yerr=(g.delta_upper - g.Delta) / 2,
                    fmt="k.", ms=3, label="crossing bracket")
        for model in MODELS:
            row = fits[(fits.n == n) & (fits.model == model)].iloc[0]
            p = [row.intercept, row.slope]
            if model in ("saturating", "shifted_log", "quadratic"):
                p.append(row.scale)
            ax.plot(x, predict_curve(x, model, p), label=model)
        ax.axvline(TRAIN_MAX, color="grey", linestyle="--")
        ax.set(title=f"transition {n}", xlabel="rho", ylabel="Delta")
    axes.flat[0].legend(fontsize=8)
    fig.suptitle("Per-transition fits: training left of dashed line; higher-rho holdout right")
    fig.savefig(out / "rho_shift_model_fits.png", dpi=150)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(13, 5), constrained_layout=True)
    for model in MODELS:
        g = fits[fits.model == model]
        axes[0].plot(g.n, g.test_normalized_rmse, ".-", label=model)
    axes[0].set(xlabel="transition n", ylabel="holdout RMSE / Delta_n(2)",
                title="Extrapolation to rho > 3")
    axes[0].legend()
    for n in (4, 7, 9, 15, 22, 30):
        g = data[data.n == n]
        axes[1].plot(g.rho, g.midpoint / g.reference, ".", ms=3, label=f"n={n}")
    x = np.linspace(MIN_RHO, MAX_RHO, 200)
    for item in shared_rows:
        axes[1].plot(x, shared_shape(x, item["model"], item["rho0"], item["curvature"]),
                     label=f"{item['model']} shared")
    axes[1].axvline(TRAIN_MAX, color="grey", linestyle="--")
    axes[1].set(xlabel="rho", ylabel="Delta_n(rho) / Delta_n(2)",
                title="Shared shift shape (normalized at rho=2)")
    axes[1].legend(fontsize=7, ncol=2)
    fig.savefig(out / "rho_shift_comparison_and_collapse.png", dpi=150)
    plt.close(fig)
    print(summary.to_string(index=False))
    print(pd.DataFrame(shared_rows).to_string(index=False))
    print(f"Selected {data.n.nunique()} transitions; {len(train)} training, {len(test)} held-out observations.")


if __name__ == "__main__":
    main()
