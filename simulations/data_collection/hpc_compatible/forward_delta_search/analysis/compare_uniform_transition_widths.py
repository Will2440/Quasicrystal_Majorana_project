#!/usr/bin/env python3
"""Compare the active-Delta width of seeded uniform-chain transition curves."""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def read_curve(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def summarize_size(rows):
    rows = sorted(rows, key=lambda row: float(row["Delta"]))
    active_runs = []
    start = None
    for index, row in enumerate(rows):
        if int(row["internal_transition_count"]) > 0 and start is None:
            start = index
        if start is not None and (
                int(row["internal_transition_count"]) == 0 or
                index == len(rows) - 1):
            end = index - 1 if int(row["internal_transition_count"]) == 0 else index
            active_runs.append((start, end))
            start = None
    if not active_runs:
        raise ValueError(f"No internal transitions found for N={rows[0]['N']}")

    primary_start, primary_end = max(
        active_runs, key=lambda pair: pair[1] - pair[0] + 1
    )
    first, last = active_runs[0][0], active_runs[-1][1]
    N = int(rows[0]["N"])
    primary_first_delta = float(rows[primary_start]["Delta"])
    primary_last_delta = float(rows[primary_end]["Delta"])
    primary_previous_zero = (
        float(rows[primary_start - 1]["Delta"]) if primary_start else None
    )
    primary_next_zero = (
        float(rows[primary_end + 1]["Delta"])
        if primary_end + 1 < len(rows) else None
    )
    first_delta, last_delta = float(rows[first]["Delta"]), float(rows[last]["Delta"])
    return {
        "N": N,
        "sample_count": len(rows),
        "active_sample_count": sum(end - start + 1 for start, end in active_runs),
        "active_episodes": len(active_runs),
        "primary_first_active_Delta": primary_first_delta,
        "primary_last_active_Delta": primary_last_delta,
        "N_times_primary_first_active_Delta": N * primary_first_delta,
        "N_times_primary_last_active_Delta": N * primary_last_delta,
        "primary_entry_zero_Delta": primary_previous_zero,
        "primary_exit_zero_Delta": primary_next_zero,
        "primary_sampled_width": primary_last_delta - primary_first_delta,
        "N_times_primary_width": N * (primary_last_delta - primary_first_delta),
        "primary_log10_span": np.log10(primary_last_delta / primary_first_delta),
        "outer_envelope_first_active_Delta": first_delta,
        "outer_envelope_last_active_Delta": last_delta,
        "outer_envelope_width": last_delta - first_delta,
        "N_times_outer_envelope_width": N * (last_delta - first_delta),
        "active_episode_ranges": "; ".join(
            f"{float(rows[begin]['Delta']):.7g}-"
            f"{float(rows[end]['Delta']):.7g}"
            for begin, end in active_runs
        ),
        "primary_bracket_width": (
            primary_next_zero - primary_previous_zero
            if primary_previous_zero is not None and
            primary_next_zero is not None else None
        ),
        "interior_zero_samples": sum(
            int(row["internal_transition_count"]) == 0
            for row in rows[first:last + 1]
        ),
    }


def main(argv):
    if len(argv) < 3:
        raise SystemExit(
            "Usage: compare_uniform_transition_widths.py OUTPUT_DIR STUDY_DIR [STUDY_DIR ...]"
        )
    output_dir = Path(argv[1]).expanduser().resolve()
    study_dirs = [Path(arg).expanduser().resolve() for arg in argv[2:]]
    output_dir.mkdir(parents=True, exist_ok=True)

    by_size = {}
    for study_dir in study_dirs:
        for row in read_curve(study_dir / "transition_curve.csv"):
            N = int(row["N"])
            by_size.setdefault(N, []).append(row)

    summaries = [
        summarize_size(rows) for _, rows in sorted(by_size.items())
    ]
    with (output_dir / "transition_width_comparison.csv").open(
            "w", newline="") as destination:
        writer = csv.DictWriter(destination, fieldnames=list(summaries[0]))
        writer.writeheader()
        writer.writerows(summaries)

    figure, axis = plt.subplots(figsize=(11, 6), constrained_layout=True)
    colors = plt.get_cmap("tab10")
    for color_index, (N, rows) in enumerate(sorted(by_size.items())):
        rows.sort(key=lambda row: float(row["Delta"]))
        axis.plot(
            [float(row["Delta"]) for row in rows],
            [int(row["internal_transition_count"]) for row in rows],
            color=colors(color_index % 10),
            linewidth=1.5,
            label=f"N={N}",
        )
    axis.set_xscale("log")
    axis.set_xlabel(r"Pairing $\Delta$")
    axis.set_ylabel("Positive-μ transitions, excluding outer μ≈2 edge")
    axis.set_title("Uniform-chain internal transition count")
    axis.grid(True, which="both", alpha=0.2)
    axis.legend(loc="best")
    figure.savefig(output_dir / "transition_width_comparison.png", dpi=180)
    plt.close(figure)

    widths = np.asarray([row["primary_sampled_width"] for row in summaries])
    scaled_widths = np.asarray(
        [row["N_times_primary_width"] for row in summaries]
    )
    scaled_entries = np.asarray(
        [row["N_times_primary_first_active_Delta"] for row in summaries]
    )
    scaled_exits = np.asarray(
        [row["N_times_primary_last_active_Delta"] for row in summaries]
    )
    log_spans = np.asarray([row["primary_log10_span"] for row in summaries])
    width_cv = float(np.std(widths) / np.mean(widths)) if np.mean(widths) else 0.0
    log_cv = (
        float(np.std(log_spans) / np.mean(log_spans))
        if np.mean(log_spans) else 0.0
    )
    scaled_width_cv = (
        float(np.std(scaled_widths) / np.mean(scaled_widths))
        if np.mean(scaled_widths) else 0.0
    )
    size_values = np.asarray([row["N"] for row in summaries], dtype=float)
    power_exponent, power_intercept = np.polyfit(
        np.log(size_values), np.log(widths), 1
    )
    log_width_fit = power_intercept + power_exponent * np.log(size_values)
    log_width_r_squared = 1 - (
        np.sum((np.log(widths) - log_width_fit) ** 2) /
        np.sum((np.log(widths) - np.mean(np.log(widths))) ** 2)
    )
    report = [
        "Uniform-chain positive-μ internal transition-width comparison",
        "The persistent outer transition near μ≈2 is excluded so both ends "
        "of the plotted active region can be zero.",
        "The reported width is the longest contiguous sampled episode with "
        "at least one internal transition. Neighboring zero samples bracket "
        "its edges; they are not exact continuous thresholds.",
        "Additional active episodes and the full outer envelope are reported "
        "separately because some curves contain intervening zero samples.",
        "",
        "N | active samples / total | episodes | main entry bracket | "
        "main exit bracket | main Δ width | N×width | log10 span | "
        "outer-envelope Δ width",
    ]
    for row in summaries:
        entry = (
            f"[{row['primary_entry_zero_Delta']:.7g}, "
            f"{row['primary_first_active_Delta']:.7g}]"
            if row["primary_entry_zero_Delta"] is not None else "unbracketed"
        )
        exit_ = (
            f"[{row['primary_last_active_Delta']:.7g}, "
            f"{row['primary_exit_zero_Delta']:.7g}]"
            if row["primary_exit_zero_Delta"] is not None else "unbracketed"
        )
        report.append(
            f"{row['N']} | {row['active_sample_count']} / "
            f"{row['sample_count']} | {row['active_episodes']} | {entry} | "
            f"{exit_} | {row['primary_sampled_width']:.7g} | "
            f"{row['N_times_primary_width']:.6g} | "
            f"{row['primary_log10_span']:.5g} | "
            f"{row['outer_envelope_width']:.7g}"
        )
        report.append(
            f"  sampled active episodes: {row['active_episode_ranges']}; "
            f"N×main-entry/exit: "
            f"{row['N_times_primary_first_active_Delta']:.5g}/"
            f"{row['N_times_primary_last_active_Delta']:.5g}"
        )
    report.extend([
        "",
        f"Across-size coefficient of variation in absolute Δ width: "
        f"{width_cv:.4g}",
        f"Absolute width max/min ratio: "
        f"{np.max(widths) / np.min(widths):.4g}",
        f"Across-size coefficient of variation in N×Δ width: "
        f"{scaled_width_cv:.4g}",
        f"Descriptive power-law fit: width ∝ N^{power_exponent:.4f} "
        f"(log-space R²={log_width_r_squared:.5f})",
        f"N×main-entry range: {np.min(scaled_entries):.5g}–"
        f"{np.max(scaled_entries):.5g}; N×main-exit range: "
        f"{np.min(scaled_exits):.5g}–{np.max(scaled_exits):.5g}",
        f"Across-size coefficient of variation in logarithmic span: "
        f"{log_cv:.4g}",
        "The active-window exit has N×Δ near 2 if it coincides with the "
        "μ=0 topological onset; the CSV records the scaled episode edges.",
    ])
    (output_dir / "transition_width_comparison_report.txt").write_text(
        "\n".join(report) + "\n"
    )
    print(output_dir / "transition_width_comparison.png")
    print(output_dir / "transition_width_comparison.csv")
    print(output_dir / "transition_width_comparison_report.txt")


if __name__ == "__main__":
    main(sys.argv)
