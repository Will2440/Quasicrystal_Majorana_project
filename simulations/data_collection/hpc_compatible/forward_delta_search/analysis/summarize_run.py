#!/usr/bin/env python3
"""Summarize forward-Delta search coverage and full-scan comparisons."""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def read_csv(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def main(argv):
    if len(argv) != 2:
        raise SystemExit("Usage: summarize_run.py RUN_DIR")
    run_dir = Path(argv[1]).expanduser().resolve()
    points = read_csv(run_dir / "point_summary.csv")
    transitions = read_csv(run_dir / "transition_tracks.csv")
    comparisons = read_csv(run_dir / "reference_comparison.csv")
    if not points:
        raise ValueError(f"No frontier summaries in {run_dir}")

    deltas = np.asarray([float(row["Delta"]) for row in points])
    gaps = np.asarray([int(row["gap_count"]) for row in points])
    boundary_counts = np.asarray([int(row["n_transitions"]) for row in points])
    point_counts = np.asarray([int(row["n_points"]) for row in points])
    seed_counts = np.asarray([int(row["n_seed_points"]) for row in points])

    figure, axes = plt.subplots(3, 1, figsize=(11, 12), sharex=True,
                                constrained_layout=True)
    axes[0].step(deltas, gaps, where="mid", color="#6a51a3")
    if comparisons:
        axes[0].scatter(
            [float(row["Delta"]) for row in comparisons],
            [int(row["reference_gap_count"]) for row in comparisons],
            marker="x",
            color="#d7301f",
            label="unseeded reference gaps",
            zorder=3,
        )
        axes[0].legend(loc="best")
    axes[0].set_ylabel("Bounded trivial gaps")
    axes[0].set_title("Forward-Delta SL search diagnostics")
    axes[1].plot(deltas, boundary_counts, "o-", color="#238b45",
                 label="targeted transitions")
    for row in comparisons:
        color = "#238b45" if row["gap_count_match"] == "true" else "#d7301f"
        axes[1].axvline(float(row["Delta"]), color=color, alpha=0.25,
                        linewidth=2)
    axes[1].set_ylabel("SL transitions")
    axes[1].legend(loc="best")
    axes[2].plot(deltas, point_counts, "o-", label="targeted localiser points")
    axes[2].plot(deltas, seed_counts, ".", label="spectral-seed points")
    if comparisons:
        axes[2].scatter(
            [float(row["Delta"]) for row in comparisons],
            [int(row["reference_points"]) for row in comparisons],
            marker="D",
            label="unseeded reference points",
        )
    axes[2].set_ylabel("Evaluations")
    axes[2].set_xlabel(r"Pairing $\Delta$")
    axes[2].legend(loc="best")
    for axis in axes:
        axis.set_xscale("log")
        axis.grid(True, which="both", alpha=0.2)
    figure.savefig(run_dir / "forward_delta_diagnostics.png", dpi=200)
    plt.close(figure)

    if comparisons:
        mismatches = sum(row["gap_count_match"] != "true"
                         for row in comparisons)
        targeted = sum(int(row["targeted_points"]) for row in comparisons)
        reference = sum(int(row["reference_points"]) for row in comparisons)
        comparison_lines = [
            f"full_scan_checks={len(comparisons)}",
            f"gap_count_mismatches={mismatches}",
            f"targeted_points_at_checkpoints={targeted}",
            f"reference_points_at_checkpoints={reference}",
            f"point_ratio={targeted / reference:.8g}" if reference else
            "point_ratio=undefined",
        ]
        location_errors = [
            float(row["max_matched_transition_error_mu"])
            for row in comparisons
            if row["max_matched_transition_error_mu"] not in ("", "missing")
        ]
        if location_errors:
            comparison_lines.append(
                f"max_matched_reference_transition_error={max(location_errors):.8g}"
            )
    else:
        comparison_lines = ["full_scan_checks=0", "gap_count_mismatches=not_measured"]

    errors = [
        abs(float(row["candidate_error_mu"]))
        for row in transitions
        if row["candidate_error_mu"] not in ("", "missing")
    ]
    if errors:
        comparison_lines.append(f"median_nearest_candidate_error={np.median(errors):.8g}")
        comparison_lines.append(f"max_nearest_candidate_error={max(errors):.8g}")
    report_path = run_dir / "algorithm_diagnostics.txt"
    report_path.write_text("\n".join(comparison_lines) + "\n")
    print(run_dir / "forward_delta_diagnostics.png")
    print(report_path)


if __name__ == "__main__":
    main(sys.argv)
