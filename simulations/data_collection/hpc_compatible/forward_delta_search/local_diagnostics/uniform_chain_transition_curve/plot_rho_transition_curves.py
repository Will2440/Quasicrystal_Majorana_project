#!/usr/bin/env python3
"""Combine and plot transition curves across rho."""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def read_csv(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def append_existing(rows, rho, study_dir, N=500):
    for point in read_csv(study_dir / "transition_curve.csv"):
        if int(point["N"]) != N:
            continue
        rows.append({
            "rho": rho,
            "N": N,
            "Delta": float(point["Delta"]),
            "kappa": float(point["kappa"]),
            "total_transitions": int(point["total_transitions"]),
            "internal_transition_count": int(
                point["internal_transition_count"]
            ),
            "bounded_trivial_gaps": int(point["bounded_trivial_gaps"]),
            "transition_ceiling": int(
                point["predicted_transition_ceiling"]
            ),
            "source": str(study_dir),
        })


def append_intermediate(rows, study_dir):
    manifest_names = ["sweep_manifest.csv", "peak_refinement_manifest.csv"]
    high_mu_manifests = list(
        study_dir.glob("peak_mu_resolution*_manifest.csv")
    )
    high_mu_manifests.sort(
        key=lambda path: int(read_csv(path)[0]["seed_points_per_window"])
    )
    manifest_names.extend(path.name for path in high_mu_manifests)
    for filename in manifest_names:
        manifest_path = study_dir / filename
        if not manifest_path.exists():
            continue
        is_refinement = filename == "peak_refinement_manifest.csv"
        is_high_mu = filename.startswith("peak_mu_resolution_")
        for run in read_csv(manifest_path):
            rho = float(run["rho"])
            N = int(run["N"])
            run_dir = Path(run["run_root"])
            lower = float(run["Delta_lo"]) if is_refinement else None
            upper = float(run["Delta_hi"]) if is_refinement else None
            target_delta = float(run["Delta"]) if is_high_mu else None
            tracks_by_delta = defaultdict(list)
            for track in read_csv(run_dir / "transition_tracks.csv"):
                tracks_by_delta[float(track["Delta"])].append(track)
            for point in read_csv(run_dir / "point_summary.csv"):
                if point["scan_role"] != "targeted":
                    continue
                delta = float(point["Delta"])
                if is_refinement and not lower < delta < upper:
                    continue
                if is_high_mu and delta != target_delta:
                    continue
                outer_edge = any(
                    int(track["phase_lo"]) == 1 and
                    int(track["phase_hi"]) == 0 and
                    abs(float(track["mu"]) - 2.0) <= 0.1
                    for track in tracks_by_delta[delta]
                )
                total = int(point["n_transitions"])
                rows.append({
                    "rho": rho,
                    "N": N,
                    "Delta": delta,
                    "kappa": 2.0 * delta / N,
                    "total_transitions": total,
                    "internal_transition_count": max(
                        total - int(outer_edge), 0
                    ),
                    "bounded_trivial_gaps": int(point["gap_count"]),
                    "transition_ceiling": int(run["transition_ceiling"]),
                    "source": str(run_dir),
                })


def study_sources(study_dir):
    sources = [study_dir]
    sources.extend(
        path for path in sorted(study_dir.iterdir())
        if path.is_dir() and (path / "sweep_manifest.csv").is_file()
    )
    return sources


def main(argv):
    if len(argv) not in (2, 4):
        raise SystemExit(
            "Usage: plot_rho_transition_curves.py "
            "SWEEP_DIR [RHO1_STUDY_DIR RHO1P1_STUDY_DIR]"
        )
    sweep_dir = Path(argv[1]).expanduser().resolve()
    rows = []
    if len(argv) == 4:
        rho1_dir = Path(argv[2]).expanduser().resolve()
        rho1p1_dir = Path(argv[3]).expanduser().resolve()
        append_existing(rows, 1.0, rho1_dir)
        append_existing(rows, 1.1, rho1p1_dir)
    for source_dir in study_sources(sweep_dir):
        append_intermediate(rows, source_dir)
    unique_rows = {}
    for row in rows:
        unique_rows[(row["rho"], row["Delta"])] = row
    rows = list(unique_rows.values())
    rows.sort(key=lambda row: (row["rho"], row["Delta"]))

    curve_path = sweep_dir / "combined_transition_curves.csv"
    with curve_path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(rows[0]))
        writer.writeheader()
        writer.writerows(rows)

    summary = []
    for rho in sorted({row["rho"] for row in rows}):
        curve = [row for row in rows if row["rho"] == rho]
        sizes = {row["N"] for row in curve}
        if len(sizes) != 1:
            raise SystemExit(f"rho={rho:g} contains multiple system sizes: {sizes}")
        N = sizes.pop()
        peak = max(row["total_transitions"] for row in curve)
        peaks = [row for row in curve if row["total_transitions"] == peak]
        internal_peak = max(row["internal_transition_count"] for row in curve)
        summary.append({
            "rho": rho,
            "N": N,
            "candidate_transition_ceiling": max(
                row["transition_ceiling"] for row in curve
            ),
            "peak_total_transitions": peak,
            "peak_internal_transitions": internal_peak,
            "peak_Delta_min": min(row["Delta"] for row in peaks),
            "peak_Delta_max": max(row["Delta"] for row in peaks),
            "frontier_count": len(curve),
        })
    summary_path = sweep_dir / "rho_peak_summary.csv"
    with summary_path.open("w", newline="") as output:
        writer = csv.DictWriter(output, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)

    rhos = sorted({row["rho"] for row in rows})
    colors = plt.get_cmap("viridis")(np.linspace(0.05, 0.95, len(rhos)))
    figure, axis = plt.subplots(figsize=(11, 6), constrained_layout=True)
    for rho, color in zip(rhos, colors):
        curve = [row for row in rows if row["rho"] == rho]
        axis.plot(
            [row["Delta"] for row in curve],
            [row["internal_transition_count"] for row in curve],
            marker=".", markersize=3, linewidth=1.1, color=color,
            label=f"ρ={rho:g}",
        )
    axis.set_xscale("log")
    axis.set_xlabel("Pairing Δ")
    axis.set_ylabel("Positive-μ transitions (excluding outer μ≈2 boundary)")
    sizes = {row["N"] for row in rows}
    if len(sizes) != 1:
        raise SystemExit(f"Study contains multiple system sizes: {sizes}")
    N = sizes.pop()
    axis.set_title(f"N={N} transition curves, κ=2Δ/N")
    axis.grid(True, which="both", alpha=0.25)
    axis.legend(ncol=2, fontsize="small")
    plot_path = sweep_dir / "combined_rho_transition_curves.png"
    figure.savefig(plot_path, dpi=180)
    plt.close(figure)
    print(plot_path)
    print(curve_path)
    print(summary_path)


if __name__ == "__main__":
    main(sys.argv)
