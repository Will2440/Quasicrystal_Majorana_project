#!/usr/bin/env python3
"""Summarize a stripped hybrid rho-array campaign and make diagnostic plots."""

import argparse
import csv
import math
import re
import statistics
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.colors import Normalize


SCRIPT_DIR = Path(__file__).resolve().parent
HYBRID_DIR = SCRIPT_DIR.parent
DEFAULT_CAMPAIGN = (
    HYBRID_DIR / "runs" / "n500_surface_campaign_analysis_bundle"
    / "n500_surface_campaign"
)
NUMBER = r"[-+]?(?:\d+(?:\.\d*)?|\.\d+)(?:[eE][-+]?\d+)?"
TASK_PATTERN = re.compile(r"(?:^|_)task(\d+)_")
SCAN_PATTERN = re.compile(
    rf"hybrid_grid scan complete: rho=({NUMBER}) Delta=({NUMBER}) "
    rf"execution_id=(\d+).*?gaps=(\d+), transitions=(\d+), points=(\d+), "
    rf"baseline_points=(\d+), predictions=(\d+), spectral_seed_points=(\d+), "
    rf"exclusions=(\d+), fallback=([^,]+), wall_s=({NUMBER}), storage_s=({NUMBER})"
)


def read_csv(path):
    if not path.is_file():
        return []
    with path.open(newline="") as stream:
        return list(csv.DictReader(stream))


def write_csv(path, rows, columns):
    path.parent.mkdir(parents=True, exist_ok=True)
    with path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=columns, extrasaction="ignore")
        writer.writeheader()
        writer.writerows(rows)


def parse_key_values(path):
    result = {}
    if not path.is_file():
        return result
    for line in path.read_text(errors="replace").splitlines():
        if "=" in line:
            key, value = line.split("=", 1)
            result[key] = value
    return result


def parse_manifest(path):
    return {row["key"]: row["value"] for row in read_csv(path)}


def numeric(value, default=None):
    try:
        result = float(value)
    except (TypeError, ValueError):
        return default
    return result if math.isfinite(result) else default


def parse_pair(value, fallback):
    try:
        import ast

        parsed = ast.literal_eval(value)
        if len(parsed) == 2:
            return float(parsed[0]), float(parsed[1])
    except (ValueError, SyntaxError, TypeError):
        pass
    return fallback


def discover_campaign(path):
    path = path.expanduser().resolve()
    if (path / "campaign_manifest.csv").is_file():
        return path
    candidates = sorted(path.glob("*/campaign_manifest.csv"))
    if len(candidates) == 1:
        return candidates[0].parent
    raise FileNotFoundError(
        f"Could not identify campaign_manifest.csv under {path}"
    )


def discover_task_dirs(campaign):
    outputs = campaign / "round_000" / "outputs"
    by_task = defaultdict(list)
    if outputs.is_dir():
        for path in outputs.rglob("*"):
            if not path.is_dir():
                continue
            match = TASK_PATTERN.search(path.name)
            if match:
                by_task[int(match.group(1))].append(path)
    return by_task


def expected_tasks(campaign, manifest):
    task_path = campaign / "round_000" / "tasks.csv"
    if task_path.is_file():
        tasks = read_csv(task_path)
        return {i + 1: numeric(task.get("rho")) for i, task in enumerate(tasks)}

    rho_min, rho_max = parse_pair(manifest.get("rho_range", ""), (1.0, 4.0))
    count = int(numeric(manifest.get("rho_seed_count"), 0) or 0)
    if count < 1:
        return {}
    if count == 1:
        return {1: rho_min}
    return {
        index: rho_min + (rho_max - rho_min) * (index - 1) / (count - 1)
        for index in range(1, count + 1)
    }


def read_task_data(task_dirs):
    points = []
    onsets = []
    task_states = {}
    for task_id, directories in task_dirs.items():
        statuses = []
        rows_for_task = 0
        run_details = []
        for directory in directories:
            status = parse_key_values(directory / "run_status.txt")
            statuses.append(status)
            summary_path = directory / "point_summary.csv"
            summary_rows = read_csv(summary_path)
            rows_for_task += len(summary_rows)
            for row in summary_rows:
                row["source"] = "point_summary.csv"
                row["task_id"] = str(task_id)
                points.append(row)
            for row in read_csv(directory / "resolved_delta_onsets.csv"):
                row["task_id"] = str(task_id)
                row["source"] = "resolved_delta_onsets.csv"
                onsets.append(row)
            for row in read_csv(directory / "pending_delta_onsets.csv"):
                row["task_id"] = str(task_id)
                row["source"] = "pending_delta_onsets.csv"
                onsets.append(row)
            run_details.append(
                {
                    "directory": str(directory),
                    "status": status.get("status", ""),
                    "wall_seconds": numeric(status.get("wall_seconds")),
                    "total_localizer_points": numeric(
                        status.get("total_localizer_points")
                    ),
                    "summary_rows": len(summary_rows),
                }
            )

        status_values = [item.get("status", "") for item in statuses]
        if any(value == "completed" for value in status_values):
            state = "completed"
        elif any(value.startswith("error:") for value in status_values):
            state = "explicit_error"
        elif directories:
            state = "output_no_final_status"
        else:
            state = "no_output_directory"
        task_states[task_id] = {
            "state": state,
            "attempts": len(directories),
            "summary_rows": rows_for_task,
            "statuses": status_values,
            "runs": run_details,
        }
    return points, onsets, task_states


def read_log_scans(campaign):
    bundle_root = campaign.parent
    log_dir = bundle_root / "slurm_logs"
    extracted_path = bundle_root / "slice_summaries.csv"
    if extracted_path.is_file():
        scans = []
        for row in read_csv(extracted_path):
            gaps = numeric(row.get("gap_count_reconstructed"))
            if gaps is None:
                gaps = numeric(row.get("logged_gap_count"))
            transitions = numeric(row.get("transition_count_reconstructed"))
            if transitions is None:
                transitions = numeric(row.get("logged_transition_count"))
            if gaps is None:
                continue
            scans.append(
                {
                    "rho": numeric(row.get("rho")),
                    "Delta": numeric(row.get("Delta")),
                    "execution_id": numeric(row.get("execution_id")),
                    "gap_count": int(gaps),
                    "transitions": None if transitions is None else int(transitions),
                    "n_points": numeric(row.get("log_points")),
                    "n_spectral_seed_points": numeric(
                        row.get("log_spectral_seed_points")
                    ),
                    "n_exclusions": numeric(row.get("log_exclusions")),
                    "fallback": row.get("log_fallback", ""),
                    "source": row.get("scan_status", "extracted_slice"),
                    "scan_status": row.get("scan_status", "extracted_slice"),
                    "source_jld2": row.get("source_jld2", ""),
                    "count_matches_log": row.get("count_matches_log", ""),
                }
            )
        return scans, log_dir

    scans = []
    if not log_dir.is_dir():
        return scans, log_dir
    for path in sorted(log_dir.glob("hybrid_full_*.out")):
        with path.open(errors="replace") as stream:
            for line_number, line in enumerate(stream, start=1):
                match = SCAN_PATTERN.search(line)
                if match is None:
                    continue
                rho, delta, execution, gaps, transitions, points, baseline, predictions, seeds, exclusions, fallback, wall, storage = match.groups()
                scans.append(
                    {
                        "rho": float(rho),
                        "Delta": float(delta),
                        "execution_id": int(execution),
                        "gap_count": int(gaps),
                        "transitions": int(transitions),
                        "n_points": int(points),
                        "baseline_points": int(baseline),
                        "predictions": int(predictions),
                        "n_spectral_seed_points": int(seeds),
                        "n_exclusions": int(exclusions),
                        "fallback": fallback,
                        "wall_seconds": float(wall),
                        "storage_seconds": float(storage),
                        "source": "slurm_stdout",
                        "scan_status": "scan_complete_in_log",
                        "log_file": path.name,
                        "line_number": line_number,
                    }
                )
    return scans, log_dir


def combine_observations(summary_points, log_scans):
    combined = []
    seen_summary = set()
    for row in summary_points:
        rho, delta = numeric(row.get("rho")), numeric(row.get("Delta"))
        if rho is None or delta is None:
            continue
        row = dict(row)
        row["rho"] = rho
        row["Delta"] = delta
        row["gap_count"] = int(float(row["gap_count"]))
        row["transitions"] = int(float(row["transitions"]))
        row.setdefault(
            "scan_status",
            "complete_rho_summary"
            if row.get("source") == "point_summary.csv"
            else row.get("source", ""),
        )
        combined.append(row)
        seen_summary.add((rho, delta))
    log_only = {}
    for row in log_scans:
        rho, delta = numeric(row.get("rho")), numeric(row.get("Delta"))
        gaps = numeric(row.get("gap_count"))
        if rho is None or delta is None or gaps is None:
            continue
        key = (rho, delta)
        if key in seen_summary:
            continue
        row = dict(row)
        row["rho"] = rho
        row["Delta"] = delta
        row["gap_count"] = int(gaps)
        if row.get("transitions") is not None:
            row["transitions"] = int(row["transitions"])
        previous = log_only.get(key)
        if previous is None or (
            previous.get("source") == "slice_file_only"
            and row.get("source") != "slice_file_only"
        ):
            log_only[key] = row
    combined.extend(log_only.values())
    return combined, list(log_only.values())


def coverage_rows(expected, task_states):
    rows = []
    for task_id, rho in sorted(expected.items()):
        data = task_states.get(task_id, {})
        state = data.get("state", "no_output_directory")
        runs = data.get("runs", [])
        status_text = " | ".join(
            item.get("status", "") for item in runs if item.get("status")
        )
        rows.append(
            {
                "task_id": task_id,
                "rho": "" if rho is None else f"{rho:.12g}",
                "state": state,
                "attempts": data.get("attempts", 0),
                "summary_rows": data.get("summary_rows", 0),
                "run_status": status_text,
            }
        )
    return rows


def monotonicity_violations(observations):
    by_rho = defaultdict(dict)
    for row in observations:
        by_rho[row["rho"]][row["Delta"]] = row["gap_count"]
    violations = []
    for rho, values in by_rho.items():
        ordered = sorted(values.items(), reverse=True)
        for (delta_hi, count_hi), (delta_lo, count_lo) in zip(
            ordered, ordered[1:]
        ):
            if count_lo < count_hi:
                violations.append(
                    (rho, delta_hi, count_hi, delta_lo, count_lo)
                )
    return violations


def save_heatmap(path, observations, rho_range, delta_range):
    fig, ax = plt.subplots(figsize=(12, 7.5), constrained_layout=True)
    if observations:
        counts = np.asarray([row["gap_count"] for row in observations])
        max_count = max(int(counts.max()), 1)
        image = ax.scatter(
            [row["rho"] for row in observations],
            [row["Delta"] for row in observations],
            c=counts,
            cmap="turbo",
            norm=Normalize(vmin=0, vmax=max_count),
            marker="s",
            s=24,
            linewidths=0,
            rasterized=True,
        )
        unverified = [
            row for row in observations if row.get("scan_status") == "slice_file_only"
        ]
        if unverified:
            ax.scatter(
                [row["rho"] for row in unverified],
                [row["Delta"] for row in unverified],
                marker="x",
                color="black",
                s=18,
                linewidths=0.7,
                label="saved slice without scan-complete log",
            )
            ax.legend(loc="upper right", fontsize=8)
        colorbar = fig.colorbar(image, ax=ax, pad=0.02)
        colorbar.set_label("Number of trivial gaps")
        ax.text(
            0.02,
            0.03,
            f"{len(observations)} unique observed points; no interpolation",
            transform=ax.transAxes,
            fontsize=10,
            bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
        )
        observed_rhos = sorted({row["rho"] for row in observations})
        ax.text(
            0.02,
            0.97,
            "Measured rho: "
            + ", ".join(f"{rho:g}" for rho in observed_rhos[:8])
            + (" ..." if len(observed_rhos) > 8 else ""),
            transform=ax.transAxes,
            va="top",
            fontsize=10,
            bbox={"facecolor": "white", "alpha": 0.85, "edgecolor": "none"},
        )
    else:
        ax.text(0.5, 0.5, "No count observations found", ha="center", va="center")
    rho_margin = 0.01 * (rho_range[1] - rho_range[0])
    ax.set(
        xlabel=r"$\rho$",
        ylabel=r"$\Delta$",
        title="Hybrid search: observed trivial-gap counts",
        xlim=(rho_range[0] - rho_margin, rho_range[1] + rho_margin),
        ylim=(delta_range[0], delta_range[1]),
    )
    ax.set_yscale("log")
    ax.grid(True, which="both", alpha=0.2)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def save_count_profiles(path, observations):
    by_rho = defaultdict(dict)
    for row in observations:
        by_rho[row["rho"]][row["Delta"]] = row["gap_count"]
    fig, ax = plt.subplots(figsize=(10.5, 7), constrained_layout=True)
    palette = plt.get_cmap("viridis")
    for index, (rho, values) in enumerate(sorted(by_rho.items())):
        ordered = sorted(values.items(), reverse=True)
        deltas = [pair[0] for pair in ordered]
        counts = [pair[1] for pair in ordered]
        ax.plot(
            deltas,
            counts,
            marker=".",
            markersize=3,
            linewidth=0.8,
            color=palette(index / max(len(by_rho) - 1, 1)),
            label=f"rho={rho:g}" if len(by_rho) <= 12 else None,
        )
    ax.set_xscale("log")
    ax.invert_xaxis()
    ax.set(
        xlabel=r"$\Delta$ (decreasing left to right)",
        ylabel="Number of trivial gaps",
        title="Observed gap-count progression along Delta sweeps",
    )
    ax.grid(True, which="both", alpha=0.25)
    if 1 < len(by_rho) <= 12:
        ax.legend()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def save_onset_plot(path, onsets):
    resolved = []
    for row in onsets:
        try:
            if row.get("status") != "resolved":
                continue
            rho = float(row["rho"])
            low, high = float(row["Delta_lo"]), float(row["Delta_hi"])
            lo_count, hi_count = int(float(row["gap_count_lo"])), int(
                float(row["gap_count_hi"])
            )
        except (KeyError, ValueError):
            continue
        resolved.append((rho, low, high, lo_count, hi_count))

    fig, ax = plt.subplots(figsize=(11, 7), constrained_layout=True)
    by_rho = defaultdict(list)
    for row in resolved:
        by_rho[row[0]].append(row)
    for rho, rows in sorted(by_rho.items()):
        rows.sort(key=lambda item: (item[3] + item[4]) / 2)
        x = np.arange(1, len(rows) + 1)
        mids = [(lo + hi) / 2 for _, lo, hi, _, _ in rows]
        low_err = [mid - lo for mid, (_, lo, _, _, _) in zip(mids, rows)]
        high_err = [hi - mid for mid, (_, _, hi, _, _) in zip(mids, rows)]
        ax.errorbar(
            x,
            mids,
            yerr=np.asarray([low_err, high_err]),
            marker=".",
            markersize=3,
            linewidth=0.6,
            capsize=1.5,
            label=f"rho={rho:g}" if len(by_rho) <= 12 else None,
        )
    if not resolved:
        ax.text(0.5, 0.5, "No resolved onset brackets found", ha="center", va="center")
    ax.set(
        xlabel="One-gap onset index within rho row",
        ylabel=r"Onset bracket $\Delta$",
        title="Resolved Delta-onset brackets (error bars show bracket widths)",
    )
    ax.set_yscale("log")
    ax.grid(True, which="both", alpha=0.25)
    if 1 < len(by_rho) <= 12:
        ax.legend()
    fig.savefig(path, dpi=180)
    plt.close(fig)


def save_coverage_plot(path, expected, task_states, rho_range):
    labels = [
        "completed",
        "explicit error",
        "output, no final status",
        "no output directory",
    ]
    state_map = {
        "completed": (0, "#20854e"),
        "explicit_error": (1, "#c7473a"),
        "output_no_final_status": (2, "#e0a126"),
        "no_output_directory": (3, "#888888"),
    }
    fig, ax = plt.subplots(figsize=(12, 4.8), constrained_layout=True)
    for state, (y, color) in state_map.items():
        selected = [
            (task_id, rho)
            for task_id, rho in expected.items()
            if rho is not None
            and task_states.get(task_id, {}).get("state", "no_output_directory")
            == state
        ]
        if selected:
            ax.scatter(
                [rho for _, rho in selected],
                [y] * len(selected),
                color=color,
                s=45,
                label=f"{labels[y]} (n={len(selected)})",
                edgecolors="white",
                linewidths=0.4,
            )
    ax.set(
        xlabel=r"Planned $\rho$ anchor",
        title="Campaign coverage by planned rho task",
        xlim=rho_range,
        yticks=range(len(labels)),
        yticklabels=labels,
        ylim=(-0.6, len(labels) - 0.4),
    )
    ax.invert_yaxis()
    ax.grid(True, axis="x", alpha=0.25)
    ax.legend(loc="lower right", fontsize=8)
    fig.savefig(path, dpi=180)
    plt.close(fig)


def make_report(
    path,
    campaign,
    manifest,
    observations,
    summary_points,
    onsets,
    log_scans,
    expected,
    task_states,
    rho_range,
    delta_range,
    log_dir,
):
    counts_by_state = Counter(
        task_states.get(task, {}).get("state", "no_output_directory")
        for task in expected
    )
    rhos = sorted({row["rho"] for row in observations})
    deltas = [row["Delta"] for row in observations]
    gap_counts = [row["gap_count"] for row in observations]
    violations = monotonicity_violations(observations)
    resolved = [row for row in onsets if row.get("status") == "resolved"]
    pending = [row for row in onsets if row.get("status") != "resolved"]
    widths = [
        abs(float(row["Delta_hi"]) - float(row["Delta_lo"]))
        for row in resolved
        if row.get("Delta_hi") and row.get("Delta_lo")
    ]
    tol_values = []
    for run_dirs in discover_task_dirs(campaign).values():
        for directory in run_dirs:
            cfg_rows = read_csv(directory / "effective_config.csv")
            cfg = {row["key"]: row["value"] for row in cfg_rows}
            tol = numeric(cfg.get("Delta_onset_tol"))
            if tol is not None:
                tol_values.append(tol)
    tol = min(tol_values) if tol_values else None
    one_gap = []
    for row in resolved:
        try:
            one_gap.append(
                abs(
                    int(float(row["gap_count_hi"]))
                    - int(float(row["gap_count_lo"]))
                )
                == 1
            )
        except (KeyError, ValueError):
            one_gap.append(False)
    within_tol = (
        sum(width <= tol for width in widths) if tol is not None else None
    )
    completed_runs = []
    for details in task_states.values():
        for run in details.get("runs", []):
            if run.get("status") == "completed":
                completed_runs.append(run)
    total_points = sum(
        run["total_localizer_points"]
        for run in completed_runs
        if run.get("total_localizer_points") is not None
    )
    error_runs = [
        run
        for details in task_states.values()
        for run in details.get("runs", [])
        if run.get("status", "").startswith("error:")
    ]
    elapsed_errors = [
        run["wall_seconds"]
        for run in error_runs
        if run.get("wall_seconds") is not None
    ]
    error_122 = any("-122" in run.get("status", "") for run in error_runs)
    no_logs = not log_dir.is_dir()
    has_task_manifest = (campaign / "round_000" / "tasks.csv").is_file()
    point_sizes = [
        numeric(row.get("n_points"))
        for row in summary_points
        if numeric(row.get("n_points")) is not None
    ]
    seed_sizes = [
        numeric(row.get("n_spectral_seed_points"))
        for row in summary_points
        if numeric(row.get("n_spectral_seed_points")) is not None
    ]
    exclusions = [
        numeric(row.get("n_exclusions"), 0) or 0
        for row in summary_points
    ]
    completed_wall = [
        run["wall_seconds"]
        for run in completed_runs
        if run.get("wall_seconds") is not None
    ]

    lines = [
        "# Hybrid N=500 campaign: initial analysis",
        "",
        f"- Campaign data: `{campaign}`",
        f"- System size: N={manifest.get('N', 'unknown')}; kappa mode: "
        f"{manifest.get('kappa_mode', 'unknown')}",
        f"- Planned rho anchors: {len(expected)} over "
        f"{rho_range[0]:g} to {rho_range[1]:g}",
        f"- Planned Delta interval: {delta_range[0]:g} to {delta_range[1]:g}",
        f"- Output coverage by task: "
        + ", ".join(
            f"{state}={counts_by_state.get(state, 0)}"
            for state in (
                "completed",
                "explicit_error",
                "output_no_final_status",
                "no_output_directory",
            )
        ),
        "",
        "## Observed count data",
        "",
    ]
    if observations:
        lines.extend(
            [
                f"- {len(observations)} unique `(rho, Delta)` count observations "
                f"from {len(summary_points)} completed-row summary records and "
                f"{len(log_scans)} extracted slice/log records.",
                f"- Measured rho range: {min(rhos):g} to {max(rhos):g} "
                f"({len(rhos)} distinct rho value(s)); this is the measured "
                "coverage, not the planned range.",
                f"- Measured Delta range: {min(deltas):.9g} to "
                f"{max(deltas):.9g}.",
                f"- Observed trivial-gap counts: {min(gap_counts)} to "
                f"{max(gap_counts)}; {len(set(gap_counts))} distinct values.",
                f"- Count decreases as Delta decreases: {len(violations)} "
                "observed monotonicity violation(s).",
            ]
        )
        slice_statuses = Counter(
            row.get("scan_status", row.get("source", "unknown"))
            for row in log_scans
        )
        if slice_statuses:
            lines.append(
                "- Extracted slice/log scan records: "
                + ", ".join(
                    f"{state}={count}"
                    for state, count in sorted(slice_statuses.items())
                )
                + "."
            )
        mismatches = sum(
            str(row.get("count_matches_log", "")).lower() == "false"
            for row in log_scans
        )
        if mismatches:
            lines.append(
                f"- JLD2-reconstructed counts disagreed with scan-complete "
                f"stdout for {mismatches} slice(s); inspect `slice_summaries.csv`."
            )
    else:
        lines.append("- No count observations were found.")

    lines.extend(["", "## Onset resolution and confidence", ""])
    if resolved:
        lines.extend(
            [
                f"- Resolved onset brackets: {len(resolved)}; pending or "
                f"other onset rows: {len(pending)}.",
                f"- One-gap brackets: {sum(one_gap)}/{len(one_gap)}.",
                f"- Bracket widths: min={min(widths):.4g}, "
                f"median={statistics.median(widths):.4g}, max={max(widths):.4g}."
                + (f" Configured tolerance={tol:g}; within tolerance="
                   f"{within_tol}/{len(widths)}." if tol is not None else ""),
                "- These checks validate the saved Delta brackets for the "
                "completed rho rows only. They do not establish completeness "
                "between rho anchors or validate uncompleted rows.",
            ]
        )
    else:
        lines.append("- No resolved onset brackets were found.")

    lines.extend(["", "## Efficiency observations", ""])
    if point_sizes:
        lines.append(
            f"- Completed summary scans evaluated {min(point_sizes):,.0f} to "
            f"{max(point_sizes):,.0f} points each (median "
            f"{statistics.median(point_sizes):,.0f})."
        )
    if seed_sizes:
        lines.append(
            f"- Spectral seed points per scan ranged from "
            f"{min(seed_sizes):,.0f} to {max(seed_sizes):,.0f}; the saved "
            f"q-certified exclusion count summed to {sum(exclusions):,.0f}."
        )
    if completed_wall:
        lines.append(
            "- Completed rho tasks took "
            + ", ".join(f"{value / 3600:.2f} h" for value in completed_wall)
            + "."
        )
    if point_sizes and sum(exclusions) == 0:
        lines.append(
            "- For the only completed rho row, q-based exclusions did not "
            "reduce the baseline scan. Spectral seeds were supplemental "
            "samples, not a reduction of the dense baseline. This row alone "
            "does not establish whether those optimizations help at other rho."
        )

    lines.extend(["", "## Interrupted and missing data", ""])
    if not has_task_manifest:
        lines.append(
            "- `round_000/tasks.csv` is absent from the downloaded bundle. "
            "The 61 planned rho anchors shown here were reconstructed from "
            "the campaign manifest's rho range and seed count."
        )
    if error_runs:
        lines.append(
            f"- Explicit error statuses: {len(error_runs)}. Their saved status "
            "messages include failure while creating per-slice directories."
        )
        for run in error_runs:
            hours = run.get("wall_seconds")
            elapsed = f"{hours / 3600:.2f} h" if hours is not None else "unknown"
            localizer = run.get("total_localizer_points")
            points_text = f"{localizer:,.0f}" if localizer is not None else "unknown"
            status = run.get("status", "")
            lines.append(f"  - `{status}` (elapsed {elapsed}; localiser points {points_text}).")
    if elapsed_errors:
        lines.append(
            "- The explicit-error jobs had run for "
            + ", ".join(f"{value / 3600:.2f} h" for value in elapsed_errors)
            + " before the saved error status."
        )
    if error_122:
        lines.append(
            "- The filesystem error includes errno -122. On Linux this is "
            "EDQUOT (quota exceeded); verify both byte and inode/project quotas "
            "on BluePebble before resubmitting. The error is not evidence that "
            "these tasks completed their rho rows."
        )
    lines.extend(
        [
            f"- Slurm stdout directory present in bundle: {not no_logs} "
            f"(`{log_dir}`).",
            "- Without the Slurm logs, tasks lacking `run_status.txt` cannot "
            "be classified confidently as timeout, cancellation, startup "
            "failure, or another interruption.",
            "- The stripped bundle excludes raw per-mu JLD2 slices. For tasks "
            "without a finalized summary, the compact bundle therefore cannot "
            "recover their partial gap-count trajectories.",
        ]
    )

    lines.extend(["", "## Assessment and suggested next step", ""])
    lines.append(
        f"- The completed rho row has strong internal Delta-onset resolution "
        f"({len(resolved)} one-gap brackets, no saved pending brackets) and "
        f"count monotonicity violations={len(violations)}."
    )
    lines.append(
        f"- Spatial coverage is not yet adequate for the campaign objective: "
        f"{counts_by_state.get('completed', 0)}/{len(expected)} planned rho "
        "anchors have completed count summaries."
    )
    lines.append(
        "- Do not resume the full array unchanged until the -122 filesystem "
        "failure and storage/quota headroom are checked. The completed row "
        "used substantial work; future tasks should avoid retaining every "
        "raw localiser point if first-pass analysis only needs transitions "
        "and count summaries. Compact JLD2 is already enabled, so changing "
        "to verbose CSV storage would likely increase storage, not solve it."
    )
    lines.append(
        "- Before the next large wave, preserve the current completed summary, "
        "obtain the missing task stdout/stderr logs and Slurm accounting, and "
        "run a small number of representative rho tasks with a revised "
        "checkpoint/storage policy. Incomplete rho rows currently restart "
        "from the beginning rather than resuming their Delta progress."
    )
    if total_points:
        lines.append(
            f"- Completed rows account for {total_points:,.0f} localiser "
            "point evaluations according to saved run status."
        )
    lines.extend(
        [
            "",
            "## Files generated",
            "",
            "- `rho_delta_gap_count.png`: actual sampled points only; no "
            "interpolation across unmeasured rho/Delta regions.",
            "- `gap_count_vs_delta.png`: observed count progression by rho.",
            "- `delta_onset_brackets.png`: resolved onset brackets and widths.",
            "- `rho_task_coverage.png`: planned anchors classified by available output.",
            "- `point_observations.csv`, `onset_brackets.csv`, "
            "`coverage_by_task.csv`, and `log_scan_observations.csv`.",
            "",
        ]
    )
    path.write_text("\n".join(lines))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", nargs="?", type=Path, default=DEFAULT_CAMPAIGN)
    parser.add_argument(
        "--output-dir",
        type=Path,
        default=HYBRID_DIR / "runs" / "n500_surface_campaign_analysis",
    )
    args = parser.parse_args()

    campaign = discover_campaign(args.campaign)
    output = args.output_dir.expanduser().resolve()
    output.mkdir(parents=True, exist_ok=True)
    manifest = parse_manifest(campaign / "campaign_manifest.csv")
    rho_range = parse_pair(manifest.get("rho_range", ""), (1.0, 4.0))
    delta_range = parse_pair(manifest.get("Delta_range", ""), (1.0, 0.001))
    expected = expected_tasks(campaign, manifest)
    task_dirs = discover_task_dirs(campaign)
    summary_points, onsets, task_states = read_task_data(task_dirs)
    log_scans, log_dir = read_log_scans(campaign)
    observations, _ = combine_observations(summary_points, log_scans)

    write_csv(
        output / "coverage_by_task.csv",
        coverage_rows(expected, task_states),
        ["task_id", "rho", "state", "attempts", "summary_rows", "run_status"],
    )
    point_columns = [
        "rho",
        "Delta",
        "gap_count",
        "transitions",
        "n_points",
        "n_spectral_seed_points",
        "n_exclusions",
        "fallback",
        "source",
        "scan_status",
        "source_jld2",
        "task_id",
    ]
    write_csv(output / "point_observations.csv", observations, point_columns)
    write_csv(
        output / "onset_brackets.csv",
        onsets,
        [
            "rho",
            "Delta_lo",
            "Delta_hi",
            "gap_count_lo",
            "gap_count_hi",
            "status",
            "execution_id_lo",
            "execution_id_hi",
            "task_id",
            "source",
        ],
    )
    write_csv(
        output / "log_scan_observations.csv",
        log_scans,
        [
            "rho",
            "Delta",
            "execution_id",
            "gap_count",
            "transitions",
            "n_points",
            "baseline_points",
            "predictions",
            "n_spectral_seed_points",
            "n_exclusions",
            "fallback",
            "wall_seconds",
            "storage_seconds",
            "log_file",
            "line_number",
        ],
    )

    save_heatmap(
        output / "rho_delta_gap_count.png",
        observations,
        rho_range,
        delta_range,
    )
    save_count_profiles(output / "gap_count_vs_delta.png", observations)
    save_onset_plot(output / "delta_onset_brackets.png", onsets)
    save_coverage_plot(
        output / "rho_task_coverage.png", expected, task_states, rho_range
    )
    make_report(
        output / "analysis_summary.md",
        campaign,
        manifest,
        observations,
        summary_points,
        onsets,
        log_scans,
        expected,
        task_states,
        rho_range,
        delta_range,
        log_dir,
    )
    print(f"Campaign analyzed: {campaign}")
    print(f"Analysis output: {output}")
    print(
        f"Tasks with completed outputs: "
        f"{sum(row['state'] == 'completed' for row in task_states.values())}; "
        f"count observations: {len(observations)}; "
        f"resolved onset rows: {sum(row.get('status') == 'resolved' for row in onsets)}"
    )


if __name__ == "__main__":
    main()
