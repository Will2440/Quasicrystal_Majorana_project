#!/usr/bin/env python3
"""Compare spectral-prediction offsets with eigenvalue and crossing spacings."""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import TwoSlopeNorm
from matplotlib.ticker import LogFormatterMathtext, LogLocator


METRICS = (
    "mode_offset",
    "centroid_error",
    "within_pair_gap",
    "adjacent_unique_energy_gap",
    "crossing_gap",
    "centroid_spacing",
    "mode_offset_over_local_crossing_gap",
    "centroid_error_over_local_crossing_gap",
    "mode_offset_over_within_pair_gap",
)
CENTROID_ROUNDOFF_FLOOR = 1e-14


def quantiles(values):
    values = np.asarray(values, dtype=float)
    values = values[np.isfinite(values) & (values > 0)]
    if not values.size:
        return (np.nan, np.nan, np.nan)
    return tuple(np.quantile(values, [0.1, 0.5, 0.9]))


def local_spacings(values):
    values = np.asarray(values, dtype=float)
    gaps = np.diff(values)
    if len(values) < 2:
        return np.full(len(values), np.nan)
    local = np.empty(len(values), dtype=float)
    local[0], local[-1] = gaps[0], gaps[-1]
    if len(values) > 2:
        local[1:-1] = np.minimum(gaps[:-1], gaps[1:])
    return local


def analyze_rows(rows):
    by_delta = defaultdict(list)
    for row in rows:
        by_delta[float(row["Delta"])].append(row)

    summaries = []
    resolution_summaries = []
    rootwise = {}
    for delta, delta_rows in sorted(by_delta.items()):
        by_crossing = defaultdict(list)
        positive_energies = []
        for row in delta_rows:
            energy = float(row["E_mu0"])
            crossing = float(row["mu_crossing"])
            if energy > 0 and crossing > 0:
                by_crossing[crossing].append(energy)
                positive_energies.append(energy)

        roots = np.asarray(sorted(by_crossing), dtype=float)
        centers = np.asarray(
            [np.mean(by_crossing[root]) for root in roots], dtype=float
        )
        candidate_radii = np.asarray(
            [
                max(
                    abs(center - root),
                    np.max(np.abs(np.asarray(by_crossing[root]) - center)),
                )
                for root, center in zip(roots, centers)
            ],
            dtype=float,
        )
        mode_offsets = np.asarray(
            [
                abs(energy - root)
                for root in roots
                for energy in by_crossing[root]
            ],
            dtype=float,
        )
        center_errors = np.abs(centers - roots)
        root_gaps = np.diff(roots)
        center_gaps = np.diff(centers)
        unique_energies = np.unique(np.asarray(positive_energies, dtype=float))
        energy_gaps = np.diff(unique_energies)
        local_root_gaps = local_spacings(roots)

        distributions = {name: [] for name in METRICS}
        rootwise_values = np.full(len(roots), np.nan, dtype=float)
        pair_splits = []
        for index, root in enumerate(roots):
            energies = np.sort(np.asarray(by_crossing[root], dtype=float))
            root_gap = local_root_gaps[index]
            root_mode_offsets = np.abs(energies - root)
            distributions["mode_offset_over_local_crossing_gap"].extend(
                root_mode_offsets / root_gap
                if np.isfinite(root_gap) and root_gap > 0
                else []
            )
            if np.isfinite(root_gap) and root_gap > 0:
                distributions[
                    "centroid_error_over_local_crossing_gap"
                ].append(center_errors[index] / root_gap)
            if len(energies) == 2:
                if np.isfinite(root_gap) and root_gap > 0:
                    rootwise_values[index] = (
                        np.mean(root_mode_offsets) / root_gap
                    )
                pair_gap = float(energies[1] - energies[0])
                if pair_gap > 0:
                    pair_splits.append(pair_gap)
                    distributions[
                        "mode_offset_over_within_pair_gap"
                    ].append(np.mean(root_mode_offsets) / pair_gap)

        distributions["mode_offset"].extend(mode_offsets)
        distributions["centroid_error"].extend(center_errors)
        distributions["within_pair_gap"].extend(pair_splits)
        distributions["adjacent_unique_energy_gap"].extend(energy_gaps)
        distributions["crossing_gap"].extend(root_gaps)
        distributions["centroid_spacing"].extend(center_gaps)

        window_margins = (
            center_gaps - candidate_radii[:-1] - candidate_radii[1:]
        )
        if len(window_margins):
            min_window_margin = float(np.min(window_margins))
            worst_pair = int(np.argmin(window_margins)) + 1
            safe_mu_step = (
                min_window_margin / 2 if min_window_margin > 0 else np.nan
            )
            window_fractions = np.full(len(center_gaps), np.inf)
            positive_gaps = center_gaps > 0
            window_fractions[positive_gaps] = (
                candidate_radii[:-1][positive_gaps]
                + candidate_radii[1:][positive_gaps]
            ) / center_gaps[positive_gaps]
            max_window_fraction = float(np.max(window_fractions))
            min_candidate_center_gap = float(np.min(center_gaps))
        else:
            min_window_margin = np.nan
            worst_pair = np.nan
            safe_mu_step = np.nan
            max_window_fraction = np.nan
            min_candidate_center_gap = np.nan

        resolution_summaries.append(
            {
                "Delta": delta,
                "n_positive_crossings": len(roots),
                "n_adjacent_window_pairs": len(window_margins),
                "min_candidate_center_gap": min_candidate_center_gap,
                "min_candidate_window_margin": min_window_margin,
                "safe_mu_step_for_one_interior_sample": safe_mu_step,
                "max_adjacent_window_fraction": max_window_fraction,
                "worst_adjacent_pair_rank": worst_pair,
            }
        )

        summary = {
            "Delta": delta,
            "n_positive_crossings": len(roots),
            "n_positive_matched_modes": len(positive_energies),
            "n_two_mode_crossing_groups": sum(
                len(energies) == 2 for energies in by_crossing.values()
            ),
        }
        for name, values in distributions.items():
            low, median, high = quantiles(values)
            summary[f"{name}_p10"] = low
            summary[f"{name}_median"] = median
            summary[f"{name}_p90"] = high
        summaries.append(summary)
        rootwise[delta] = rootwise_values
    return summaries, rootwise, resolution_summaries


def write_summary(path, summaries):
    fieldnames = list(summaries[0])
    with path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=fieldnames)
        writer.writeheader()
        writer.writerows(summaries)


def plot_resolution(path, resolutions):
    rows = [row for row in resolutions if row["Delta"] > 0]
    delta = np.asarray([row["Delta"] for row in rows], dtype=float)
    half_margin = np.asarray(
        [row["min_candidate_window_margin"] / 2 for row in rows],
        dtype=float,
    )
    window_fraction = np.asarray(
        [row["max_adjacent_window_fraction"] for row in rows], dtype=float
    )

    figure, (steps, fractions) = plt.subplots(
        2, 1, figsize=(11, 8), sharex=True, constrained_layout=True
    )
    steps.plot(delta, half_margin, color="#238b45", marker=".", linewidth=1)
    steps.axhline(0, color="black", linestyle="--", linewidth=1)
    steps.axvline(1e-4, color="black", linestyle=":", linewidth=1)
    steps.set_xscale("log")
    steps.set_yscale("symlog", linthresh=1e-5)
    steps.set_ylabel(r"Half minimum window margin ($\mu$ units)")
    steps.set_title(
        "Spectral candidate-window separation and usable uniform mu spacing"
    )
    steps.text(
        0.02,
        0.96,
        "Positive: maximum step bound for at least one mesh point "
        "between neighboring windows; nonpositive: windows overlap",
        transform=steps.transAxes,
        va="top",
        fontsize=8,
    )
    steps.grid(True, which="both", alpha=0.2)

    valid_fraction = np.isfinite(window_fraction) & (window_fraction > 0)
    fractions.plot(
        delta[valid_fraction],
        window_fraction[valid_fraction],
        color="#6a51a3",
        marker=".",
        linewidth=1,
    )
    fractions.axhline(1, color="black", linestyle="--", linewidth=1)
    fractions.axvline(1e-4, color="black", linestyle=":", linewidth=1)
    fractions.set_xscale("log")
    fractions.set_yscale("log")
    fractions.set_xlabel(r"Pairing $\Delta$")
    fractions.set_ylabel("Worst adjacent window-radius / center-gap")
    fractions.set_title("Window overlap criterion (1 = touching)")
    fractions.grid(True, which="both", alpha=0.2)

    figure.savefig(path, dpi=220)
    plt.close(figure)


def plot_summaries(path, summaries):
    delta = np.asarray([row["Delta"] for row in summaries], dtype=float)
    positive = delta > 0
    delta = delta[positive]
    rows = [row for row, keep in zip(summaries, positive) if keep]

    figure, (scales, ratios) = plt.subplots(
        2, 1, figsize=(12, 10), sharex=True, constrained_layout=True
    )
    scale_series = (
        ("mode_offset", r"Individual $|E_j-\mu_{\rm cross}|$", "#6a51a3"),
        ("centroid_error", "Two-mode centroid error", "#c51b8a"),
        ("within_pair_gap", "Within-crossing eigenvalue split", "#e66101"),
        (
            "adjacent_unique_energy_gap",
            "Adjacent distinct positive eigenvalue gap",
            "#2c7fb8",
        ),
        ("crossing_gap", "Adjacent distinct positive crossing gap", "#238b45"),
        ("centroid_spacing", "Adjacent candidate-centroid gap", "#756bb1"),
    )
    for name, label, color in scale_series:
        median = np.asarray([row[f"{name}_median"] for row in rows])
        low = np.asarray([row[f"{name}_p10"] for row in rows])
        high = np.asarray([row[f"{name}_p90"] for row in rows])
        valid = np.isfinite(median) & (median > 0)
        if name == "centroid_error":
            valid &= median >= CENTROID_ROUNDOFF_FLOOR
        scales.plot(delta[valid], median[valid], color=color, label=label)
        band = valid & np.isfinite(low) & np.isfinite(high) & (high > 0)
        if name == "centroid_error":
            low = np.maximum(low, CENTROID_ROUNDOFF_FLOOR)
        scales.fill_between(
            delta[band], low[band], high[band], color=color, alpha=0.10
        )

    scales.set_xscale("log")
    scales.set_yscale("log")
    scales.set_ylabel("Energy / chemical-potential scale")
    scales.set_title(
        "Spectral prediction error versus level and crossing spacing"
    )
    scales.grid(True, which="both", alpha=0.2)
    scales.legend(loc="best", fontsize=8)
    scales.axvline(1e-4, color="black", linestyle=":", linewidth=1)
    scales.text(
        1e-4,
        0.98,
        r"$\Delta=10^{-4}$",
        transform=scales.get_xaxis_transform(),
        va="top",
    )

    ratio_series = (
        (
            "mode_offset_over_local_crossing_gap",
            r"Mode offset / local $\mu_{\rm cross}$ gap",
            "#6a51a3",
        ),
        (
            "centroid_error_over_local_crossing_gap",
            r"Centroid error / local $\mu_{\rm cross}$ gap",
            "#c51b8a",
        ),
        (
            "mode_offset_over_within_pair_gap",
            "Mode offset / within-crossing eigenvalue split",
            "#e66101",
        ),
    )
    for name, label, color in ratio_series:
        median = np.asarray([row[f"{name}_median"] for row in rows])
        low = np.asarray([row[f"{name}_p10"] for row in rows])
        high = np.asarray([row[f"{name}_p90"] for row in rows])
        valid = np.isfinite(median) & (median > 0)
        if name == "centroid_error_over_local_crossing_gap":
            crossing_gap = np.asarray(
                [row["crossing_gap_median"] for row in rows]
            )
            floor_ratio = CENTROID_ROUNDOFF_FLOOR / crossing_gap
            valid &= median >= floor_ratio
        ratios.plot(delta[valid], median[valid], color=color, label=label)
        band = valid & np.isfinite(low) & np.isfinite(high) & (high > 0)
        if name == "centroid_error_over_local_crossing_gap":
            low = np.maximum(low, floor_ratio)
        ratios.fill_between(
            delta[band], low[band], high[band], color=color, alpha=0.10
        )

    ratios.axhline(1.0, color="black", linestyle="--", linewidth=1)
    ratios.axvline(1e-4, color="black", linestyle=":", linewidth=1)
    ratios.set_xscale("log")
    ratios.set_yscale("log")
    ratios.set_xlabel(r"Pairing $\Delta$")
    ratios.set_ylabel("Dimensionless scale ratio")
    ratios.set_title("Prediction error relative to local spectral spacing")
    ratios.grid(True, which="both", alpha=0.2)
    ratios.legend(loc="best", fontsize=8)
    figure.savefig(path, dpi=220)
    plt.close(figure)


def plot_rootwise(path, rootwise):
    deltas = np.asarray(sorted(rootwise), dtype=float)
    deltas = deltas[deltas > 0]
    max_roots = max(len(rootwise[delta]) for delta in deltas)
    values = np.full((max_roots, len(deltas)), np.nan, dtype=float)
    for column, delta in enumerate(deltas):
        ratios = rootwise[delta]
        valid = np.isfinite(ratios) & (ratios > 0)
        values[: len(ratios), column][valid] = np.log10(ratios[valid])

    log_delta = np.log10(deltas)
    log_edges = np.empty(len(deltas) + 1)
    log_edges[1:-1] = (log_delta[:-1] + log_delta[1:]) / 2
    log_edges[0] = log_delta[0] - (log_delta[1] - log_delta[0]) / 2
    log_edges[-1] = log_delta[-1] + (log_delta[-1] - log_delta[-2]) / 2
    delta_edges = 10**log_edges

    finite = values[np.isfinite(values)]
    limit = max(1.0, float(np.quantile(np.abs(finite), 0.98)))
    clipped_values = np.clip(values, -limit, limit)
    figure, axis = plt.subplots(figsize=(12, 6), constrained_layout=True)
    mesh = axis.pcolormesh(
        delta_edges,
        np.arange(max_roots + 1) + 0.5,
        clipped_values,
        cmap="coolwarm",
        norm=TwoSlopeNorm(vmin=-limit, vcenter=0, vmax=limit),
        shading="flat",
        rasterized=True,
    )
    axis.set_xscale("log")
    axis.set_xlabel(r"Pairing $\Delta$")
    axis.set_ylabel(r"Positive crossing rank (sorted by $\mu_{\rm cross}$)")
    axis.set_title(
        r"Individual prediction error: "
        r"$\log_{10}(\mathrm{mean}|E_j-\mu_{\rm cross}|/"
        r"\mathrm{nearest\ crossing\ gap})$"
    )
    axis.axvline(1e-4, color="black", linestyle=":", linewidth=1)
    colorbar = figure.colorbar(mesh, ax=axis, pad=0.02)
    colorbar.set_label(r"$\log_{10}(\mathrm{offset}/\mathrm{local\ gap})$")
    tick_limit = int(np.floor(limit))
    colorbar.set_ticks(np.arange(-tick_limit, tick_limit + 1))
    figure.savefig(path, dpi=220)
    plt.close(figure)


def main(argv):
    if len(argv) != 2:
        raise SystemExit("Usage: crossing_gap_scaling.py RUN_DIR")

    run_dir = Path(argv[1]).expanduser().resolve()
    input_path = run_dir / "crossing_offsets.csv"
    with input_path.open(newline="") as source:
        rows = list(csv.DictReader(source))
    if not rows:
        raise ValueError(f"No matched crossings in {input_path}")

    summaries, rootwise, resolution_summaries = analyze_rows(rows)
    summary_path = run_dir / "crossing_gap_scaling_summary.csv"
    plot_path = run_dir / "crossing_gap_scaling.png"
    rootwise_path = run_dir / "crossing_gap_by_root.png"
    resolution_summary_path = run_dir / "crossing_resolution_summary.csv"
    resolution_plot_path = run_dir / "mu_resolution_assessment.png"
    write_summary(summary_path, summaries)
    write_summary(resolution_summary_path, resolution_summaries)
    plot_summaries(plot_path, summaries)
    plot_rootwise(rootwise_path, rootwise)
    plot_resolution(resolution_plot_path, resolution_summaries)
    print(summary_path)
    print(plot_path)
    print(rootwise_path)
    print(resolution_summary_path)
    print(resolution_plot_path)


if __name__ == "__main__":
    main(sys.argv)
