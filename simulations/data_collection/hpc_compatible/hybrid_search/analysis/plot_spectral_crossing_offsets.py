#!/usr/bin/env python3
"""Plot signed offsets between mu=0 BdG energies and exact mu-axis crossings."""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import FuncNorm, ListedColormap, LogNorm, SymLogNorm
from matplotlib.lines import Line2D
from matplotlib.ticker import FuncFormatter, LogFormatterMathtext, LogLocator


def read_rows(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def main(argv):
    if len(argv) not in (2, 3):
        raise SystemExit(
            "Usage: plot_spectral_crossing_offsets.py RUN_DIR [OUTPUT_PNG]"
        )

    run_dir = Path(argv[1]).expanduser().resolve()
    offsets_path = run_dir / "crossing_offsets.csv"
    summary_path = run_dir / "delta_summary.csv"
    output_path = (
        Path(argv[2]).expanduser().resolve()
        if len(argv) == 3
        else run_dir / "crossing_offset_heatmap.png"
    )
    offset_rows = read_rows(offsets_path)
    summary_rows = read_rows(summary_path)
    if not offset_rows:
        raise ValueError(f"No matched crossings in {offsets_path}")

    energies = np.asarray([float(row["E_mu0"]) for row in offset_rows])
    deltas = np.asarray([float(row["Delta"]) for row in offset_rows])
    crossings = np.asarray(
        [float(row["mu_crossing"]) for row in offset_rows]
    )
    offsets = np.asarray([float(row["offset_E_minus_mu"]) for row in offset_rows])
    max_delta = max(deltas)
    positive_deltas = sorted({value for value in deltas if value > 0})
    linear_threshold = positive_deltas[0] if positive_deltas else max_delta
    color_limit = max(float(np.max(np.abs(offsets))), 1e-12)
    linear_threshold = min(1e-6, color_limit / 10)
    zero_tolerance = 1e-8
    green_start, green_end = 0.49, 0.51
    if color_limit <= zero_tolerance:
        normalization = SymLogNorm(
            linthresh=linear_threshold,
            linscale=1.0,
            vmin=-color_limit,
            vmax=color_limit,
            base=10,
        )
        offset_cmap = ListedColormap(["#2ca25f"], name="green_zero_band")
    else:
        log_span = np.log10(color_limit / zero_tolerance)

        def offset_forward(values):
            values = np.asarray(values, dtype=float)
            log_fraction = np.log10(
                np.maximum(np.abs(values), zero_tolerance) / zero_tolerance
            ) / log_span
            return np.where(
                values < -zero_tolerance,
                green_start * (1.0 - log_fraction),
                np.where(
                    values > zero_tolerance,
                    green_end + (1.0 - green_end) * log_fraction,
                    green_start
                    + (green_end - green_start)
                    * (values + zero_tolerance)
                    / (2.0 * zero_tolerance),
                ),
            )

        def offset_inverse(values):
            values = np.asarray(values, dtype=float)
            negative = -zero_tolerance * 10 ** (
                (1.0 - values / green_start) * log_span
            )
            positive = zero_tolerance * 10 ** (
                (values - green_end) / (1.0 - green_end) * log_span
            )
            green = zero_tolerance * (
                2.0 * (values - green_start) / (green_end - green_start) - 1.0
            )
            return np.where(
                values < green_start,
                negative,
                np.where(values > green_end, positive, green),
            )

        normalization = FuncNorm(
            (offset_forward, offset_inverse),
            vmin=-color_limit,
            vmax=color_limit,
            clip=True,
        )
        color_positions = (np.arange(8192) + 0.5) / 8192
        colors = plt.get_cmap("coolwarm")(color_positions)
        colors[
            (color_positions >= green_start) & (color_positions <= green_end)
        ] = (44 / 255, 162 / 255, 95 / 255, 1.0)
        offset_cmap = ListedColormap(colors, name="coolwarm_green_zero")

    figure, (heatmap, counts, offset_stats) = plt.subplots(
        3, 1, figsize=(12, 9), sharex=False,
        gridspec_kw={"height_ratios": [4, 1.1, 1.1]},
        constrained_layout=True,
    )
    points = heatmap.scatter(
        energies,
        deltas,
        c=offsets,
        cmap=offset_cmap,
        norm=normalization,
        marker="s",
        s=4,
        linewidths=0,
        rasterized=True,
    )
    heatmap.set_yscale("symlog", linthresh=linear_threshold)
    heatmap.set_ylim(bottom=0, top=max_delta)
    heatmap.set_ylabel(r"Pairing $\Delta$")
    heatmap.set_xlabel(r"$E_j(\mu=0,\Delta)$ (candidate $\mu=E_j$)")
    heatmap.set_title(
        "Signed prediction offset: "
        r"$E_j(\mu=0,\Delta)-\mu_{\mathrm{cross}}$"
    )
    color_ticks = sorted({
        value
        for value in (
            -color_limit, -1.0, -0.1, -0.01, -1e-3, -1e-6,
            0.0, 1e-6, 1e-3, 0.01, 0.1, 1.0, color_limit,
        )
        if abs(value) <= color_limit
    })
    colorbar = figure.colorbar(
        points, ax=heatmap, pad=0.01, ticks=color_ticks
    )

    def format_signed_log_tick(value, _):
        if value == 0:
            return "0"
        sign = "-" if value < 0 else "+"
        exponent = int(np.rint(np.log10(abs(value))))
        return rf"${sign}10^{{{exponent}}}$"

    colorbar.ax.yaxis.set_major_formatter(
        FuncFormatter(format_signed_log_tick)
    )
    colorbar.set_label(
        r"$E_j(\mu=0,\Delta)-\mu_{\mathrm{cross}}$ "
        r"(green for $|\mathrm{offset}|\leq10^{-8}$)"
    )

    summary_deltas = np.asarray(
        [float(row["Delta"]) for row in summary_rows]
    )
    real_counts = np.asarray(
        [int(row["n_real_crossings"]) for row in summary_rows]
    )
    counts.plot(summary_deltas, real_counts, marker="o", markersize=3)
    counts.set_xscale("symlog", linthresh=linear_threshold)
    counts.set_xlim(left=0, right=max_delta)
    counts.set_xlabel(r"Pairing $\Delta$")
    counts.set_ylabel("Real\ncrossings")
    counts.grid(True, alpha=0.25)
    counts.set_title("Number of real zero-energy crossings in the full signed-$\\mu$ range")

    max_offsets = np.asarray(
        [float(row["max_abs_offset"]) for row in summary_rows]
    )
    rms_offsets = np.asarray(
        [float(row["rms_offset"]) for row in summary_rows]
    )
    offset_stats.plot(summary_deltas, max_offsets, marker="o", markersize=3,
                      label="maximum absolute offset")
    offset_stats.plot(summary_deltas, rms_offsets, marker=".", markersize=4,
                      label="RMS offset")
    offset_stats.set_xscale("symlog", linthresh=linear_threshold)
    offset_stats.set_xlim(left=0, right=max_delta)
    offset_stats.set_xlabel(r"Pairing $\Delta$")
    offset_stats.set_ylabel("Offset size")
    offset_stats.grid(True, alpha=0.25)
    offset_stats.legend(loc="upper left")
    offset_stats.set_title("Offset magnitude across matched signed spectra")

    metadata_path = run_dir / "run_metadata.toml"
    if metadata_path.exists():
        figure.suptitle(metadata_path.parent.name, fontsize=10)
    output_path.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output_path, dpi=220)
    print(output_path)

    positive_delta = deltas > 0
    position_figure, position_axis = plt.subplots(
        figsize=(8, 8), constrained_layout=True
    )
    position_points = position_axis.scatter(
        energies[positive_delta],
        crossings[positive_delta],
        c=deltas[positive_delta],
        cmap="viridis",
        norm=LogNorm(
            vmin=float(np.min(deltas[positive_delta])),
            vmax=float(np.max(deltas[positive_delta])),
        ),
        marker="o",
        s=3,
        alpha=0.35,
        linewidths=0,
        rasterized=True,
    )
    if np.any(~positive_delta):
        position_axis.scatter(
            energies[~positive_delta],
            crossings[~positive_delta],
            color="#333333",
            marker="o",
            s=8,
            linewidths=0,
            rasterized=True,
            zorder=3,
        )

    position_extent = max(
        float(np.max(np.abs(energies))),
        float(np.max(np.abs(crossings))),
    )
    position_axis.plot(
        [-position_extent, position_extent],
        [-position_extent, position_extent],
        color="black",
        linestyle="--",
        linewidth=1,
        label=r"$\mu_{\mathrm{cross}}=E_j(\mu=0,\Delta)$",
    )
    position_axis.set(
        xlim=(-position_extent, position_extent),
        ylim=(-position_extent, position_extent),
        xlabel=r"Candidate $E_j(\mu=0,\Delta)$",
        ylabel=r"Actual crossing $\mu_{\mathrm{cross}}$",
        title="Candidate positions versus actual crossing positions",
    )
    position_axis.set_aspect("equal", adjustable="box")
    position_axis.grid(True, alpha=0.2)
    position_axis.legend(
        handles=[
            Line2D(
                [0], [0], color="black", linestyle="--",
                label=r"$\mu_{\mathrm{cross}}=E_j(\mu=0,\Delta)$",
            ),
            Line2D(
                [0], [0], marker="o", color="#333333", linestyle="none",
                markersize=5, label=r"$\Delta=0$",
            ),
        ],
        loc="best",
    )
    position_colorbar = position_figure.colorbar(
        position_points, ax=position_axis, pad=0.02
    )
    position_colorbar.ax.yaxis.set_major_locator(LogLocator(base=10))
    position_colorbar.ax.yaxis.set_major_formatter(
        LogFormatterMathtext(base=10)
    )
    position_colorbar.set_label(
        r"Pairing $\Delta$ (log scale; $\Delta=0$ shown in gray)"
    )
    position_output_path = output_path.with_name(
        "crossing_vs_candidate.png"
    )
    position_figure.savefig(position_output_path, dpi=220)
    print(position_output_path)


if __name__ == "__main__":
    main(sys.argv)
