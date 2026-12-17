#!/usr/bin/env python3
"""Plot N_gaps on coordinates adapted to the measured boundary scaling."""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LogNorm


PHI = (1 + 5**0.5) / 2
RHO0 = 0.98


def scatter_gap_map(ax, rho, delta, counts, x, y, title, xlabel, ylabel, norm):
    points = ax.scatter(x, y, c=counts, s=9, marker="s", linewidths=0,
                        cmap="turbo", norm=norm, rasterized=True)
    ax.set(title=title, xlabel=xlabel, ylabel=ylabel)
    return points


def nearest_sample_raster(data):
    """Port the Julia array plot's nearest-rho, then nearest-Delta raster."""
    rho_values = np.sort(data.rho.unique().astype(float))
    rows = {
        rho_value: data[data.rho == rho_value].sort_values("Delta")
        for rho_value in rho_values
    }
    x_bins = int(np.clip(8 * len(rho_values), 240, 600))
    y_bins = int(np.clip(3 * max(len(row) for row in rows.values()), 360, 720))

    rho_edges = np.empty(len(rho_values) + 1)
    rho_edges[1:-1] = (rho_values[:-1] + rho_values[1:]) / 2
    rho_edges[0] = rho_values[0] - (rho_edges[1] - rho_values[0])
    rho_edges[-1] = rho_values[-1] + (rho_values[-1] - rho_edges[-2])
    rho_edges[0] = max(rho_edges[0], np.nextafter(RHO0, np.inf))
    x_edges = np.linspace(rho_edges[0], rho_edges[-1], x_bins + 1)
    x_edges[0] = rho_values[0]
    x_edges[-1] = rho_values[-1]

    delta_min = min(float(row.Delta.min()) for row in rows.values())
    delta_max = max(float(row.Delta.max()) for row in rows.values())
    delta_edges = np.linspace(delta_min, delta_max, y_bins + 1)
    x_centers = (x_edges[:-1] + x_edges[1:]) / 2
    delta_centers = (delta_edges[:-1] + delta_edges[1:]) / 2
    raster = np.full((y_bins, x_bins), np.nan)

    for column, x_value in enumerate(x_centers):
        rho_value = rho_values[np.argmin(np.abs(rho_values - x_value))]
        row = rows[rho_value]
        row_delta = row.Delta.to_numpy(float)
        inside = (delta_centers >= row_delta[0]) & (delta_centers <= row_delta[-1])
        nearest = np.abs(delta_centers[inside, None] - row_delta[None, :]).argmin(axis=1)
        raster[inside, column] = row.N_gaps.to_numpy(float)[nearest]

    return x_edges, delta_edges, raster


def draw_homogeneous_map(ax, rho_edges, delta_edges, raster, transform,
                         title, xlabel, ylabel, norm):
    rho_grid, delta_grid = np.meshgrid(rho_edges, delta_edges)
    x_grid, y_grid = transform(rho_grid, delta_grid)
    image = ax.pcolormesh(
        x_grid, y_grid, np.ma.masked_invalid(raster), shading="flat",
        cmap="turbo", norm=norm, linewidth=0, rasterized=True,
    )
    ax.set(title=f"{title} _homogeneous", xlabel=xlabel, ylabel=ylabel)
    return image


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    args = parser.parse_args()
    dataset = args.dataset
    out = dataset / "boundary_scaling_visualization"
    out.mkdir(exist_ok=True)

    data = pd.read_csv(dataset / "array_N_gaps_rho_Delta.csv")
    data = data[data.rho > RHO0].copy()
    rho = data.rho.to_numpy(float)
    delta = data.Delta.to_numpy(float)
    counts = data.N_gaps.to_numpy(float)
    rho_edges, delta_edges, homogeneous_counts = nearest_sample_raster(data)
    base = dataset / "boundary_cartesian_line_analysis"
    plateau_path = base / "slope_plateaus.csv"
    if not plateau_path.exists():
        raise FileNotFoundError(f"Run the Cartesian boundary analysis first: {plateau_path}")
    plateaus = pd.read_csv(plateau_path)
    g_reference = float(plateaus.iloc[0].g_mean)

    lognorm = LogNorm(vmin=max(1, counts.min()), vmax=counts.max())
    fig, axes = plt.subplots(1, 2, figsize=(15, 6), constrained_layout=True)
    p = scatter_gap_map(axes[0], rho, delta, counts, rho, delta,
                        "Original linear coordinates", "rho", "Delta", lognorm)
    scatter_gap_map(axes[1], rho, delta, counts, rho, np.log10(delta),
                    "Compressing large Delta with log10(Delta)", "rho", "log10(Delta)", lognorm)
    axes[0].set_ylim(0, 1)
    axes[1].set_ylim(np.log10(delta.min()), 0)
    cbar = fig.colorbar(p, ax=axes, pad=0.02)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "linear_vs_log_delta_maps.png", dpi=160)
    plt.close(fig)

    fig, axes = plt.subplots(1, 2, figsize=(15, 6), constrained_layout=True)
    p = draw_homogeneous_map(
        axes[0], rho_edges, delta_edges, homogeneous_counts,
        lambda r, d: (r, d), "Original linear coordinates",
        "rho", "Delta", lognorm,
    )
    draw_homogeneous_map(
        axes[1], rho_edges, delta_edges, homogeneous_counts,
        lambda r, d: (r, np.log10(d)), "Compressing large Delta with log10(Delta)",
        "rho", "log10(Delta)", lognorm,
    )
    axes[0].set_ylim(0, 1)
    axes[1].set_ylim(np.log10(delta.min()), 0)
    cbar = fig.colorbar(p, ax=axes, pad=0.02)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "linear_vs_log_delta_maps_homogeneous.png", dpi=160)
    plt.close(fig)

    for filename, y_transform, title, ylabel in (
        (
            "log_rho_log_delta_homogeneous.png",
            lambda r, d: (np.log(r) / np.log(PHI), np.log(d) / np.log(PHI)),
            "Homogeneous map: log_phi(rho) vs log_phi(Delta)",
            r"$\log_\phi(\Delta)$",
        ),
        (
            "log_rho_log_delta_over_gref_homogeneous.png",
            lambda r, d: (
                np.log(r) / np.log(PHI),
                np.log(d / g_reference) / np.log(PHI),
            ),
            "Homogeneous map: log_phi(rho) vs log_phi(Delta/g_ref)",
            r"$\log_\phi(\Delta/g_{ref})$",
        ),
    ):
        fig, ax = plt.subplots(figsize=(10, 7), constrained_layout=True)
        p = draw_homogeneous_map(
            ax, rho_edges, delta_edges, homogeneous_counts,
            y_transform, title, r"$\log_\phi(\rho)$", ylabel, lognorm,
        )
        cbar = fig.colorbar(p, ax=ax, pad=0.13)
        cbar.set_label("N_gaps (log color scale)")
        fig.savefig(out / filename, dpi=160)
        plt.close(fig)

    # If Delta_n is approximately g_n * (rho - rho0), this coordinate is
    # chi = log_phi[g_ref * (rho-rho0) / Delta_n]. A drop in g by phi
    # advances chi by approximately one, regardless of the absolute slope.
    chi = np.log(g_reference * (rho - RHO0) / delta) / np.log(PHI)
    fig, ax = plt.subplots(figsize=(12, 7), constrained_layout=True)
    p = scatter_gap_map(ax, rho, delta, counts, rho, chi,
                        "Geometric coordinate: phi-scaled boundary level",
                        "rho", r"$\chi=\log_\phi[g_{ref}(\rho-\rho_0)/\Delta]$", lognorm)
    for _, row in plateaus.iterrows():
        level = np.log(g_reference / row.g_mean) / np.log(PHI)
        ax.axhline(level, color="black", alpha=0.55, linewidth=0.8, linestyle="--")
        ax.text(4.01, level, f"n={int(row.n_start)}–{int(row.n_end)}",
                va="center", ha="left", fontsize=8, clip_on=False)
    ax.set_xlim(rho.min(), rho.max())
    cbar = fig.colorbar(p, ax=ax, pad=0.13)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "phi_scaled_boundary_level_map.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(12, 7), constrained_layout=True)
    p = draw_homogeneous_map(
        ax, rho_edges, delta_edges, homogeneous_counts,
        lambda r, d: (r, np.log(g_reference * (r - RHO0) / d) / np.log(PHI)),
        "Geometric coordinate: phi-scaled boundary level",
        "rho", r"$\chi=\log_\phi[g_{ref}(\rho-\rho_0)/\Delta]$", lognorm,
    )
    for _, row in plateaus.iterrows():
        level = np.log(g_reference / row.g_mean) / np.log(PHI)
        ax.axhline(level, color="black", alpha=0.55, linewidth=0.8, linestyle="--")
        ax.text(4.01, level, f"n={int(row.n_start)}–{int(row.n_end)}",
                va="center", ha="left", fontsize=8, clip_on=False)
    ax.set_xlim(rho.min(), rho.max())
    cbar = fig.colorbar(p, ax=ax, pad=0.13)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "phi_scaled_boundary_level_map_homogeneous.png", dpi=160)
    plt.close(fig)

    # Keep the phi-spaced coordinates above the first well-resolved plateau
    # unchanged, but compress the low-order side so it does not dominate area.
    chi_display = np.where(chi >= 0, chi, chi / (1 - chi))
    fig, ax = plt.subplots(figsize=(12, 7), constrained_layout=True)
    p = scatter_gap_map(ax, rho, delta, counts, rho, chi_display,
                        "Phi-scaled map with compressed low-order region",
                        "rho", "compressed phi-level coordinate", lognorm)
    for _, row in plateaus.iterrows():
        level = np.log(g_reference / row.g_mean) / np.log(PHI)
        ax.axhline(level, color="black", alpha=0.55, linewidth=0.8, linestyle="--")
        ax.text(4.01, level, f"n={int(row.n_start)}–{int(row.n_end)}",
                va="center", ha="left", fontsize=8, clip_on=False)
    ax.set_yticks(range(13))
    ax.set_xlim(rho.min(), rho.max())
    ax.set_ylim(-1.03, max(chi_display))
    ax.set_ylabel(r"warped $\chi$ ($\chi<0$ compressed)")
    ax.text(0.015, 0.025, r"$\chi<0$ mapped to $(-1,0)$",
            transform=ax.transAxes, fontsize=9, va="bottom",
            bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
    cbar = fig.colorbar(p, ax=ax, pad=0.13)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "phi_scaled_compressed_low_order_map.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(12, 7), constrained_layout=True)
    p = draw_homogeneous_map(
        ax, rho_edges, delta_edges, homogeneous_counts,
        lambda r, d: (
            r,
            np.where(
                (chi_grid := np.log(g_reference * (r - RHO0) / d) / np.log(PHI)) >= 0,
                chi_grid,
                chi_grid / (1 - chi_grid),
            ),
        ),
        "Phi-scaled map with compressed low-order region",
        "rho", "compressed phi-level coordinate", lognorm,
    )
    for _, row in plateaus.iterrows():
        level = np.log(g_reference / row.g_mean) / np.log(PHI)
        ax.axhline(level, color="black", alpha=0.55, linewidth=0.8, linestyle="--")
        ax.text(4.01, level, f"n={int(row.n_start)}–{int(row.n_end)}",
                va="center", ha="left", fontsize=8, clip_on=False)
    ax.set_yticks(range(13))
    ax.set_xlim(rho.min(), rho.max())
    ax.set_ylim(-1.03, max(chi_display))
    ax.set_ylabel(r"warped $\chi$ ($\chi<0$ compressed)")
    ax.text(0.015, 0.025, r"$\chi<0$ mapped to $(-1,0)$",
            transform=ax.transAxes, fontsize=9, va="bottom",
            bbox={"facecolor": "white", "alpha": 0.8, "edgecolor": "none"})
    cbar = fig.colorbar(p, ax=ax, pad=0.13)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "phi_scaled_compressed_low_order_map_homogeneous.png", dpi=160)
    plt.close(fig)

    # In log coordinates, Delta = g_n * (rho-rho0) becomes a family of
    # parallel unit-slope lines; geometric g steps become vertical offsets.
    xlog = np.log(rho - RHO0) / np.log(PHI)
    ylog = np.log(delta / g_reference) / np.log(PHI)
    fig, ax = plt.subplots(figsize=(10, 8), constrained_layout=True)
    p = scatter_gap_map(ax, rho, delta, counts, xlog, ylog,
                        "Log-log coordinates: boundaries become parallel",
                        r"$\log_\phi(\rho-\rho_0)$",
                        r"$\log_\phi(\Delta/g_{ref})$", lognorm)
    xx = np.linspace(xlog.min(), xlog.max(), 100)
    for _, row in plateaus.iterrows():
        offset = np.log(row.g_mean / g_reference) / np.log(PHI)
        ax.plot(xx, xx + offset, "k--", linewidth=0.8, alpha=0.6)
        ax.text(xx.max() + 0.1, xx.max() + offset,
                f"n={int(row.n_start)}–{int(row.n_end)}", fontsize=8, va="center")
    ax.set_xlim(xlog.min(), xlog.max() + 1.1)
    cbar = fig.colorbar(p, ax=ax, pad=0.13)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "loglog_parallel_boundary_map.png", dpi=160)
    plt.close(fig)

    fig, ax = plt.subplots(figsize=(10, 8), constrained_layout=True)
    p = draw_homogeneous_map(
        ax, rho_edges, delta_edges, homogeneous_counts,
        lambda r, d: (
            np.log(r - RHO0) / np.log(PHI),
            np.log(d / g_reference) / np.log(PHI),
        ),
        "Log-log coordinates: boundaries become parallel",
        r"$\log_\phi(\rho-\rho_0)$",
        r"$\log_\phi(\Delta/g_{ref})$", lognorm,
    )
    xx = np.linspace(xlog.min(), xlog.max(), 100)
    for _, row in plateaus.iterrows():
        offset = np.log(row.g_mean / g_reference) / np.log(PHI)
        ax.plot(xx, xx + offset, "k--", linewidth=0.8, alpha=0.6)
        ax.text(xx.max() + 0.1, xx.max() + offset,
                f"n={int(row.n_start)}–{int(row.n_end)}", fontsize=8, va="center")
    ax.set_xlim(xlog.min(), xlog.max() + 1.1)
    cbar = fig.colorbar(p, ax=ax, pad=0.13)
    cbar.set_label("N_gaps (log color scale)")
    fig.savefig(out / "loglog_parallel_boundary_map_homogeneous.png", dpi=160)
    plt.close(fig)

    tracked_path = base / "tracked_principal_boundaries.csv"
    if tracked_path.exists():
        tracked = pd.read_csv(tracked_path)
        tracked = tracked[tracked.rho > RHO0].copy()
        tracked["chi"] = np.log(g_reference * (tracked.rho - RHO0) / tracked.Delta) / np.log(PHI)
        fig, ax = plt.subplots(figsize=(12, 7), constrained_layout=True)
        for n, group in tracked.groupby("transition_number"):
            ax.plot(group.rho, group.chi, color=plt.cm.viridis((n - 2) / 50),
                    linewidth=0.65, alpha=0.8)
        for _, row in plateaus.iterrows():
            level = np.log(g_reference / row.g_mean) / np.log(PHI)
            ax.axhline(level, color="black", alpha=0.5, linewidth=0.8, linestyle="--")
            ax.text(4.01, level, f"n={int(row.n_start)}–{int(row.n_end)}",
                    va="center", ha="left", fontsize=8, clip_on=False)
        ax.set(xlim=(tracked.rho.min(), tracked.rho.max()),
               xlabel="rho", ylabel=r"$\chi=\log_\phi[g_{ref}(\rho-\rho_0)/\Delta_n]$",
               title="Observed tracked boundaries in the geometric coordinate")
        fig.savefig(out / "tracked_boundaries_phi_levels.png", dpi=160)
        plt.close(fig)

    data.assign(
        rho0=RHO0,
        delta_over_rho_offset=delta / (rho - RHO0),
        phi_level=chi,
    ).to_csv(out / "transformed_observations.csv", index=False)
    print(f"rho0={RHO0}, phi={PHI}, g_reference={g_reference}")
    print(f"Saved coordinate-comparison plots to {out}")


if __name__ == "__main__":
    main()
