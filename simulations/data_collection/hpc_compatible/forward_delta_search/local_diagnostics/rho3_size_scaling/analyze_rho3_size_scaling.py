#!/usr/bin/env python3
"""Analyze high-Delta power-law breakdown across rho=3 system-size sweeps."""

import argparse
import csv
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


def fit_power_law_break(x, log_count, min_segment_points=4):
    """Fit a continuous two-slope model; x increases as Delta decreases."""
    x = np.asarray(x, dtype=float)
    log_count = np.asarray(log_count, dtype=float)
    n = len(x)
    if n < 2 * min_segment_points:
        return None

    linear_design = np.column_stack((np.ones(n), x))
    linear_coefficients, *_ = np.linalg.lstsq(
        linear_design, log_count, rcond=None)
    linear_residual = log_count - linear_design @ linear_coefficients
    linear_sse = float(linear_residual @ linear_residual)
    linear_bic = _bic(linear_sse, n, 2)

    best = None
    for split in range(min_segment_points, n - min_segment_points + 1):
        breakpoint = (x[split - 1] + x[split]) / 2
        hinge = np.maximum(0.0, x - breakpoint)
        design = np.column_stack((
            np.ones(n), x - breakpoint, hinge))
        coefficients, *_ = np.linalg.lstsq(design, log_count, rcond=None)
        residual = log_count - design @ coefficients
        sse = float(residual @ residual)
        slope_before = float(coefficients[1])
        slope_after = float(coefficients[1] + coefficients[2])
        if slope_before <= 0 or slope_after < 0 or slope_after >= slope_before:
            continue
        bic = _bic(sse, n, 4)
        improvement = linear_bic - bic
        if best is None or improvement > best["bic_improvement"]:
            best = {
                "x_break": float(breakpoint),
                "x_left": float(x[split - 1]),
                "x_right": float(x[split]),
                "slope_high_delta": slope_before,
                "slope_low_delta": slope_after,
                "bic_improvement": float(improvement),
            }
    if best is None:
        return None
    best["linear_bic"] = linear_bic
    return best


def _bic(sse, n, parameter_count):
    variance = max(sse / n, np.finfo(float).tiny)
    return n * np.log(variance) + parameter_count * np.log(n)


def load_size_curve(size_dir):
    pointer = size_dir / "latest_run_root.txt"
    if pointer.exists():
        run_root = Path(pointer.read_text().strip())
        if not run_root.is_absolute():
            run_root = (size_dir / run_root).resolve()
    else:
        run_root = None

    curve_path = size_dir / "transition_curve.csv"
    if curve_path.exists():
        with curve_path.open(newline="") as stream:
            rows = list(csv.DictReader(stream))
    elif run_root is not None and (run_root / "point_summary.csv").exists():
        with (run_root / "point_summary.csv").open(newline="") as stream:
            rows = [
                row for row in csv.DictReader(stream)
                if row["scan_role"] == "targeted"
            ]
    else:
        return None

    points = {}
    for row in rows:
        delta = float(row["Delta"])
        count = int(row.get("transitions", row.get("n_transitions", 0)))
        points[delta] = max(count, points.get(delta, 0))
    if not points:
        return None

    run_status = "unknown"
    manifest_path = size_dir / "size_manifest.csv"
    if manifest_path.exists():
        with manifest_path.open(newline="") as stream:
            manifest = next(csv.DictReader(stream), {})
            run_status = manifest.get("status", "unknown")
    if run_status == "unknown" and run_root is not None and (
            run_root / "run_status.txt").exists():
        for line in (run_root / "run_status.txt").read_text().splitlines():
            if line.startswith("status="):
                run_status = line.partition("=")[2]
                break

    deltas = np.array(sorted(points), dtype=float)
    counts = np.array([points[delta] for delta in deltas], dtype=int)
    return deltas, counts, run_status


def analyze_curve(N, deltas, counts, run_status, target_delta,
                  min_segment_points, min_bic_improvement):
    peak_index = int(np.argmax(counts))
    peak_delta = float(deltas[peak_index])
    high_delta_mask = (np.arange(len(deltas)) > peak_index) & (counts > 0)
    tail_deltas = deltas[high_delta_mask][::-1]
    tail_counts = counts[high_delta_mask][::-1]

    fit = None
    if len(tail_deltas):
        log_inverse_delta = np.log10(1.0 / tail_deltas)
        fit = fit_power_law_break(
            log_inverse_delta, np.log10(tail_counts), min_segment_points)
    if fit and fit["bic_improvement"] >= min_bic_improvement:
        break_delta = 10.0 ** (-fit["x_break"])
        break_delta_low = 10.0 ** (-fit["x_right"])
        break_delta_high = 10.0 ** (-fit["x_left"])
        if break_delta_high < target_delta:
            classification = "breakdown_below_target"
            passes_target = True
        elif break_delta_low > target_delta:
            classification = "breakdown_above_target"
            passes_target = False
        else:
            classification = "breakdown_near_target_refine"
            passes_target = False
    else:
        break_delta = np.nan
        break_delta_low = np.nan
        break_delta_high = np.nan
        classification = (
            "no_break_detected" if run_status == "completed"
            else "incomplete_or_no_break"
        )
        passes_target = False

    return {
        "N": N,
        "rho": 3.0,
        "run_status": run_status,
        "sampled_frontiers": len(deltas),
        "high_delta_tail_points": len(tail_deltas),
        "breakdown_Delta": break_delta,
        "breakdown_Delta_low": break_delta_low,
        "breakdown_Delta_high": break_delta_high,
        "high_delta_power": (
            fit["slope_high_delta"] if fit and
            fit["bic_improvement"] >= min_bic_improvement else np.nan
        ),
        "post_break_power": (
            fit["slope_low_delta"] if fit and
            fit["bic_improvement"] >= min_bic_improvement else np.nan
        ),
        "bic_improvement": (
            fit["bic_improvement"] if fit else np.nan
        ),
        "classification": classification,
        "passes_target": passes_target,
        "target_Delta": target_delta,
        "_tail_deltas": tail_deltas,
        "_tail_counts": tail_counts,
        "_fit": fit if fit and
        fit["bic_improvement"] >= min_bic_improvement else None,
    }


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("campaign", type=Path)
    parser.add_argument("--target-delta", type=float, default=1e-3)
    parser.add_argument("--min-segment-points", type=int, default=4)
    parser.add_argument("--min-bic-improvement", type=float, default=6.0)
    args = parser.parse_args()
    campaign = args.campaign.expanduser().resolve()

    curves = []
    summary = []
    for size_dir in sorted(campaign.glob("N[0-9]*")):
        try:
            N = int(size_dir.name[1:])
        except ValueError:
            continue
        loaded = load_size_curve(size_dir)
        if loaded is None:
            continue
        deltas, counts, status = loaded
        result = analyze_curve(
            N, deltas, counts, status, args.target_delta,
            args.min_segment_points, args.min_bic_improvement)
        curves.append((N, deltas, counts, result))
        summary.append({
            key: value for key, value in result.items()
            if not key.startswith("_")
        })

    if not curves:
        raise SystemExit(f"No rho=3 size-sweep curves found in {campaign}")

    summary_path = campaign / "powerlaw_breakdown_summary.csv"
    with summary_path.open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(summary[0]))
        writer.writeheader()
        writer.writerows(summary)

    colors = plt.get_cmap("viridis")(
        np.linspace(0.08, 0.92, len(curves)))
    figure, (count_axis, exponent_axis) = plt.subplots(
        2, 1, figsize=(10, 8), sharex=True)
    for index, (color, (N, deltas, counts, result)) in enumerate(
            zip(colors, curves)):
        positive = counts > 0
        count_axis.plot(
            deltas[positive], counts[positive], marker="o",
            markersize=3, linewidth=1.4, color=color, label=f"N={N}")
        count_axis.axhline(
            N, color=color, linestyle="--", linewidth=1.0, alpha=0.75,
            label="Expected transition count (=N)" if index == 0 else None)
        tail_deltas = result["_tail_deltas"]
        tail_counts = result["_tail_counts"]
        if len(tail_deltas) >= 2:
            x = np.log10(1.0 / tail_deltas)
            exponent = -np.diff(np.log(tail_counts)) / np.diff(np.log(tail_deltas))
            mid_delta = np.sqrt(tail_deltas[:-1] * tail_deltas[1:])
            exponent_axis.plot(
                mid_delta, exponent, marker=".", linewidth=1.1, color=color)
        if result["_fit"]:
            count_axis.axvline(
                result["breakdown_Delta"], color=color,
                linestyle=":", linewidth=1)
            exponent_axis.axvline(
                result["breakdown_Delta"], color=color,
                linestyle=":", linewidth=1)

    for axis in (count_axis, exponent_axis):
        axis.set_xscale("log")
        axis.axvline(
            args.target_delta, color="black", linestyle="--",
            linewidth=1, label="target Δ=10⁻³")
        axis.grid(True, which="both", alpha=0.25)
    count_axis.set_yscale("log")
    count_axis.set_ylabel("Detected transitions")
    count_axis.set_title("ρ=3 high-Δ flank: transition growth and power-law break")
    count_axis.legend(loc="upper right")
    exponent_axis.set_ylabel(r"Local exponent $-d\log C/d\log\Delta$")
    exponent_axis.set_xlabel("Pairing Δ")
    figure.tight_layout()
    plot_path = campaign / "rho3_powerlaw_breakdown.png"
    figure.savefig(plot_path, dpi=180)
    plt.close(figure)

    print(f"Summary: {summary_path}")
    print(f"Plot: {plot_path}")
    for row in summary:
        point = row["breakdown_Delta"]
        point_text = f"{point:.4g}" if np.isfinite(point) else "not resolved"
        print(
            f"N={row['N']}: {row['classification']}, "
            f"break Δ={point_text}, status={row['run_status']}")


if __name__ == "__main__":
    main()
