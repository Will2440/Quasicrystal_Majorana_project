#!/usr/bin/env python3
"""Summarize dense prediction-enhanced uniform-chain Delta sweeps."""

import csv
import sys
from collections import Counter, defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
import numpy as np


OUTER_EDGE_MU = 2.0
OUTER_EDGE_TOLERANCE = 0.1


def read_csv(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def append_run_rows(curve_rows, run, mu0_by_size_delta, interior_only=False):
    N = int(run["N"])
    run_dir = Path(run["run_root"])
    points = read_csv(run_dir / "point_summary.csv")
    tracks_by_delta = defaultdict(list)
    for row in read_csv(run_dir / "transition_tracks.csv"):
        tracks_by_delta[float(row["Delta"])].append(row)

    lower = float(run["Delta_lo"]) if interior_only else None
    upper = float(run["Delta_hi"]) if interior_only else None
    for point in points:
        delta = float(point["Delta"])
        if interior_only and not lower < delta < upper:
            continue
        transitions = tracks_by_delta[delta]
        outer_candidates = [
            float(row["mu"])
            for row in transitions
            if int(row["phase_lo"]) == 1 and
            int(row["phase_hi"]) == 0 and
            abs(float(row["mu"]) - OUTER_EDGE_MU) <=
            OUTER_EDGE_TOLERANCE
        ]
        has_outer_edge = bool(outer_candidates)
        mu0 = mu0_by_size_delta[(N, delta)]
        total_transitions = int(point["n_transitions"])
        curve_rows.append({
            "N": N,
            "Delta": delta,
            "kappa": float(mu0["kappa"]),
            "mu0_phase": int(mu0["phase_label"]),
            "mu0_topo_fraction": float(mu0["topo_fraction"]),
            "bounded_trivial_gaps": int(point["gap_count"]),
            "total_transitions": total_transitions,
            "outer_bulk_boundary_present": has_outer_edge,
            "outer_bulk_boundary_mu": (
                max(outer_candidates) if has_outer_edge else ""
            ),
            "internal_transition_count": max(
                total_transitions - int(has_outer_edge), 0
            ),
            "scan_points": int(point["n_points"]),
            "seed_points": int(point["n_seed_points"]),
            "predicted_transition_ceiling": int(
                run["expected_pair_boundary_ceiling"]
            ),
            "run_root": str(run_dir),
        })


def main(argv):
    if len(argv) != 2:
        raise SystemExit("Usage: summarize_uniform_transition_curve.py STUDY_DIR")
    study_dir = Path(argv[1]).expanduser().resolve()
    manifest = read_csv(study_dir / "run_manifest.csv")
    mu0_rows = read_csv(study_dir / "mu0_frontiers.csv")
    refinement_manifest_path = study_dir / "refinement_manifest.csv"
    refinement_manifest = (
        read_csv(refinement_manifest_path)
        if refinement_manifest_path.exists() else []
    )
    refinement_mu0_path = study_dir / "mu0_refinements.csv"
    if refinement_mu0_path.exists():
        mu0_rows.extend(read_csv(refinement_mu0_path))
    mu0_by_size_delta = {
        (int(row["N"]), float(row["Delta"])): row for row in mu0_rows
    }
    curve_rows = []
    for run in manifest:
        append_run_rows(curve_rows, run, mu0_by_size_delta)
    for run in refinement_manifest:
        append_run_rows(curve_rows, run, mu0_by_size_delta,
                        interior_only=True)

    curve_rows.sort(key=lambda row: (row["N"], row["Delta"]))
    with (study_dir / "transition_curve.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(curve_rows[0]))
        writer.writeheader()
        writer.writerows(curve_rows)

    sizes = sorted({int(row["N"]) for row in curve_rows})
    colors = plt.get_cmap("tab10")
    figure, axis = plt.subplots(figsize=(11, 6), constrained_layout=True)
    for index, N in enumerate(sizes):
        rows = [row for row in curve_rows if row["N"] == N]
        delta = np.asarray([row["Delta"] for row in rows])
        color = colors(index % 10)
        axis.plot(
            delta, [row["internal_transition_count"] for row in rows],
            color=color, linewidth=1.5, label=f"N={N}",
        )
    axis.set_xscale("log")
    axis.set_xlabel(r"Pairing $\Delta$")
    axis.set_ylabel("Positive-μ transitions, excluding outer μ≈2 edge")
    axis.set_title("Prediction-enhanced internal transition count")
    axis.grid(True, which="both", alpha=0.2)
    axis.legend(loc="best")
    figure.savefig(study_dir / "transition_curve.png", dpi=180)
    plt.close(figure)

    manifest_by_size = {int(row["N"]): row for row in manifest}
    scan_points_by_size = {
        int(row["N"]): int(row["total_scan_points"]) for row in manifest
    }
    for row in refinement_manifest:
        N = int(row["N"])
        scan_points_by_size[N] += int(row["total_scan_points"])
    original_run_roots = {row["run_root"] for row in manifest}
    coverage_rows = []
    report = [
        "Prediction-enhanced uniform-chain transition curve",
        "Unseeded reference scans were disabled.",
        "For even N, there are N/2 positive Delta=0 eigenvalues; if each "
        "gives one bounded feature, two edges per feature imply an "
        "approximately N-transition ceiling.",
        "The raw count retains one outer topological-to-trivial edge near "
        "mu=2 when the connected bulk phase is present. The internal count "
        "subtracts that one edge when found within the stated tolerance.",
        "",
        "N | positive roots | predicted edge ceiling | max transitions / Δ | "
        "max gaps / Δ | first Δ with μ=0 topological | scan points",
    ]
    for N in sizes:
        rows = [row for row in curve_rows if row["N"] == N]
        if not rows:
            continue
        run = manifest_by_size[N]
        max_transitions = max(rows, key=lambda row: row["total_transitions"])
        max_gaps = max(rows, key=lambda row: row["bounded_trivial_gaps"])
        first_topological = next(
            (row["Delta"] for row in rows if row["mu0_phase"] == 1), None
        )
        first_text = (
            f"{first_topological:.7g}" if first_topological is not None
            else "not observed"
        )
        report.append(
            f"{N} | {run['positive_delta_zero_candidates']} | "
            f"{run['expected_pair_boundary_ceiling']} | "
            f"{max_transitions['total_transitions']} / "
            f"{max_transitions['Delta']:.7g} | "
            f"{max_gaps['bounded_trivial_gaps']} / "
            f"{max_gaps['Delta']:.7g} | {first_text} | "
            f"{scan_points_by_size[N]}"
        )
        roots = read_csv(Path(run["run_root"]) / "delta_zero_candidates.csv")
        rank_counts = Counter()
        for transition in read_csv(
                Path(max_transitions["run_root"]) / "transition_tracks.csv"):
            if float(transition["Delta"]) != max_transitions["Delta"]:
                continue
            rank = transition["candidate_rank"]
            if rank not in ("", "missing"):
                rank_counts[int(rank)] += 1
        paired = one_edge = absent = multiple = 0
        single_edge_ranks, absent_ranks = [], []
        for root in roots:
            rank = int(root["candidate_rank"])
            count = rank_counts[rank]
            paired += count == 2
            one_edge += count == 1
            absent += count == 0
            multiple += count > 2
            if count == 1:
                single_edge_ranks.append(rank)
            elif count == 0:
                absent_ranks.append(rank)
            coverage_rows.append({
                "N": N,
                "Delta_at_peak": max_transitions["Delta"],
                "candidate_rank": rank,
                "predicted_mu": root["predicted_mu"],
                "matched_transition_edges": count,
            })
        report.append(
            f"  peak candidate coverage (two/one/zero/>2 edges): "
            f"{paired}/{one_edge}/{absent}/{multiple}"
        )
        if single_edge_ranks or absent_ranks:
            report.append(
                f"  non-paired candidate ranks: one-edge={single_edge_ranks}, "
                f"no-edge={absent_ranks}"
            )

        changes = [
            (rows[index - 1], rows[index])
            for index in range(1, len(rows))
            if rows[index - 1]["total_transitions"] !=
            rows[index]["total_transitions"]
        ]
        report.append(f"  observed transition-count changes: {len(changes)}")
        report.append(
            "  low/high Delta counts: "
            f"{rows[0]['total_transitions']} / {rows[-1]['total_transitions']}"
        )
        report.append(
            f"  total sampled Delta frontiers: {len(rows)}; "
            f"refinement frontiers: "
            f"{sum(row['run_root'] not in original_run_roots for row in rows)}"
        )

    with (study_dir / "peak_candidate_coverage.csv").open("w", newline="") as out:
        writer = csv.DictWriter(out, fieldnames=list(coverage_rows[0]))
        writer.writeheader()
        writer.writerows(coverage_rows)
    report_path = study_dir / "transition_curve_report.txt"
    report_path.write_text("\n".join(report) + "\n")
    print(study_dir / "transition_curve.png")
    print(study_dir / "transition_curve.csv")
    print(study_dir / "peak_candidate_coverage.csv")
    print(report_path)


if __name__ == "__main__":
    main(sys.argv)
