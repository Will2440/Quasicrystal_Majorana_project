#!/usr/bin/env python3
"""Combine uniform-chain forward-Delta size-scaling runs."""

import csv
import sys
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


SIZE_COLORS = {
    64: "#1b9e77",
    128: "#7570b3",
    256: "#d95f02",
    500: "#1f78b4",
}
MODE_STYLES = {
    "two_delta_over_reference_N": "-",
    "two_delta_over_N": "--",
}


def read_csv(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def main(argv):
    if len(argv) != 2:
        raise SystemExit("Usage: summarize_uniform_size_scaling.py STUDY_DIR")
    study_dir = Path(argv[1]).expanduser().resolve()
    manifest = read_csv(study_dir / "run_manifest.csv")
    mu0_rows = read_csv(study_dir / "mu0_frontiers.csv")
    onset_rows = read_csv(study_dir / "mu0_onset_brackets.csv")

    mu0_by_run_delta = {
        (int(row["N"]), row["kappa_mode"], float(row["Delta"])): row
        for row in mu0_rows
    }
    combined = []
    references = []

    for run in manifest:
        N = int(run["N"])
        mode = run["kappa_mode"]
        run_dir = Path(run["run_root"])
        points = read_csv(run_dir / "point_summary.csv")
        tracks = read_csv(run_dir / "transition_tracks.csv")
        comparisons = read_csv(run_dir / "reference_comparison.csv")
        transitions_by_delta = defaultdict(list)
        for track in tracks:
            transitions_by_delta[float(track["Delta"])].append(track)
        comparison_by_delta = {
            float(row["Delta"]): row for row in comparisons
        }

        for point in points:
            delta = float(point["Delta"])
            mu0 = mu0_by_run_delta[(N, mode, delta)]
            transitions = transitions_by_delta[delta]
            outer_edges = [
                float(row["mu"])
                for row in transitions
                if int(row["phase_lo"]) == 1 and int(row["phase_hi"]) == 0
            ]
            comparison = comparison_by_delta.get(delta, {})
            combined.append({
                "N": N,
                "kappa_mode": mode,
                "Delta": delta,
                "kappa": float(mu0["kappa"]),
                "mu0_phase": int(mu0["phase_label"]),
                "gap_count": int(point["gap_count"]),
                "n_transitions": int(point["n_transitions"]),
                "outer_topological_to_trivial_mu": (
                    max(outer_edges) if outer_edges else ""
                ),
                "reference_gap_count": comparison.get(
                    "reference_gap_count", ""
                ),
                "reference_transition_count": comparison.get(
                    "reference_transitions", ""
                ),
                "reference_gap_count_match": comparison.get(
                    "gap_count_match", ""
                ),
                "targeted_reference_point_ratio": comparison.get(
                    "targeted_to_reference_point_ratio", ""
                ),
            })
            if comparison:
                references.append(comparison)

    combined.sort(key=lambda row: (
        row["kappa_mode"], row["N"], row["Delta"]
    ))
    with (study_dir / "frontier_analysis.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(combined[0]))
        writer.writeheader()
        writer.writerows(combined)

    figure, axes = plt.subplots(4, 1, figsize=(12, 16),
                                sharex=True, constrained_layout=True)
    for mode in MODE_STYLES:
        for N in sorted(SIZE_COLORS):
            rows = [
                row for row in combined
                if row["N"] == N and row["kappa_mode"] == mode
            ]
            if not rows:
                continue
            deltas = np.asarray([row["Delta"] for row in rows])
            style = MODE_STYLES[mode]
            color = SIZE_COLORS[N]
            label = f"N={N}, {mode.removeprefix('two_delta_over_')}"
            axes[0].step(
                deltas, [row["mu0_phase"] for row in rows],
                where="mid", color=color, linestyle=style, label=label,
            )
            axes[1].plot(
                deltas, [row["gap_count"] for row in rows],
                marker="o", markersize=3, color=color, linestyle=style,
                label=label,
            )
            axes[2].plot(
                deltas, [row["n_transitions"] for row in rows],
                marker="o", markersize=3, color=color, linestyle=style,
                label=label,
            )
            edge_values = [
                (float(row["outer_topological_to_trivial_mu"])
                 if row["outer_topological_to_trivial_mu"] != "" else np.nan)
                for row in rows
            ]
            axes[3].plot(
                deltas, edge_values, marker="o", markersize=3,
                color=color, linestyle=style, label=label,
            )

    axes[0].set_ylabel(r"$\mu=0$ phase label")
    axes[0].set_yticks([0, 1], ["trivial", "topological"])
    axes[0].set_title("Uniform chain: onset and finite-size consistency")
    axes[1].set_ylabel("Bounded trivial gaps")
    axes[2].axhline(1, color="black", linewidth=1, alpha=0.5)
    axes[2].set_ylabel("Positive-μ transitions")
    axes[3].axhline(2.0, color="black", linewidth=1, alpha=0.5,
                    label="bulk boundary μ=2t")
    axes[3].set_ylabel(r"Outer $1\to0$ boundary μ")
    axes[3].set_xlabel(r"Pairing $\Delta$")
    for axis in axes:
        axis.set_xscale("log")
        axis.grid(True, which="both", alpha=0.2)
    axes[0].legend(ncol=2, fontsize=8, loc="best")
    figure.savefig(study_dir / "size_scaling_diagnostics.png", dpi=180)
    plt.close(figure)

    onset_figure, onset_axis = plt.subplots(figsize=(7, 5),
                                            constrained_layout=True)
    for mode in MODE_STYLES:
        rows = sorted(
            (row for row in onset_rows
             if row["kappa_mode"] == mode and row["status"] == "bracketed"),
            key=lambda row: int(row["N"]),
        )
        if not rows:
            continue
        sizes = np.asarray([int(row["N"]) for row in rows])
        lower = np.asarray([float(row["Delta_lo"]) for row in rows])
        upper = np.asarray([float(row["Delta_hi"]) for row in rows])
        estimates = np.sqrt(lower * upper)
        onset_axis.errorbar(
            sizes, estimates,
            yerr=np.vstack((estimates - lower, upper - estimates)),
            marker="o", linestyle=MODE_STYLES[mode], capsize=3,
            label=mode,
        )
    size_range = np.asarray(sorted(SIZE_COLORS))
    onset_axis.plot(size_range, 2 / size_range, "k:",
                    label=r"$2/N$ reference")
    onset_axis.set_xscale("log")
    onset_axis.set_yscale("log")
    onset_axis.set_xlabel("System size N")
    onset_axis.set_ylabel(r"Refined $\mu=0$ onset $\Delta$")
    onset_axis.set_title("Finite-size onset scaling")
    onset_axis.grid(True, which="both", alpha=0.25)
    onset_axis.legend()
    onset_figure.savefig(study_dir / "onset_scaling.png", dpi=180)
    plt.close(onset_figure)

    report = [
        "Uniform-chain size-scaling diagnostics",
        "Expected infinite-chain reference: for every Delta>0, one connected "
        "topological interval 0<=mu<2t (t=1); Delta=0 is gapless.",
        "A finite positive onset is therefore a finite-size/localiser "
        "detection threshold under the stated kappa policy, not the expected "
        "bulk phase boundary.",
        "",
        "N | kappa policy | first topological mu=0 Delta | onset bracket | "
        "single-interval topological frontiers",
    ]
    for row in onset_rows:
        N = int(row["N"])
        mode = row["kappa_mode"]
        group = [
            item for item in combined
            if item["N"] == N and item["kappa_mode"] == mode
        ]
        topological = [
            item["Delta"] for item in group if item["mu0_phase"] == 1
        ]
        robust = sum(
            item["mu0_phase"] == 1 and item["gap_count"] == 0 and
            item["n_transitions"] == 1
            for item in group
        )
        bracket = (
            f"[{float(row['Delta_lo']):.6g}, {float(row['Delta_hi']):.6g}]"
            if row["status"] == "bracketed"
            else row["status"]
        )
        first = f"{min(topological):.6g}" if topological else "none"
        report.append(
            f"{N} | {mode} | {first} | {bracket} | "
            f"{robust}/{len(topological)}"
        )
        if mode == "two_delta_over_N" and row["status"] == "bracketed":
            onset_estimate = np.sqrt(
                float(row["Delta_lo"]) * float(row["Delta_hi"])
            )
            report.append(
                f"  size-scaled onset estimate: N*Delta≈{N * onset_estimate:.6g}"
            )

    if references:
        mismatches = sum(
            row["gap_count_match"] != "true" for row in references
        )
        ratios = [
            float(row["targeted_to_reference_point_ratio"])
            for row in references
            if row["targeted_to_reference_point_ratio"] not in ("", "missing")
        ]
        report.extend([
            "",
            f"Reference checkpoints: {len(references)}",
            f"Target/reference gap-count mismatches: {mismatches}",
            (f"Median targeted/reference evaluation ratio: "
             f"{np.median(ratios):.6g}" if ratios else
             "Median targeted/reference evaluation ratio: unavailable"),
            "Reference meshes are finite and are not a proof of completeness.",
        ])

    report_path = study_dir / "analysis_report.txt"
    report_path.write_text("\n".join(report) + "\n")
    print(study_dir / "size_scaling_diagnostics.png")
    print(study_dir / "onset_scaling.png")
    print(study_dir / "frontier_analysis.csv")
    print(report_path)


if __name__ == "__main__":
    main(sys.argv)
