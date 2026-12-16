#!/usr/bin/env python3
"""Map which Delta=0 spectral candidates retain transition edges at each rho peak."""

import csv
import sys
from pathlib import Path

import matplotlib.pyplot as plt


def read_csv(path):
    with path.open(newline="") as source:
        return list(csv.DictReader(source))


def main(argv):
    if len(argv) != 2:
        raise SystemExit(
            "Usage: analyze_rho_peak_transition_locations.py STUDY_DIR"
        )

    study_dir = Path(argv[1]).expanduser().resolve()
    manifests = sorted(
        study_dir.rglob("peak_mu_resolution_209*_manifest.csv")
    )
    if not manifests:
        raise SystemExit(f"Missing 209-point manifest in {study_dir}")
    best_runs = {}
    for manifest in manifests:
        for run in read_csv(manifest):
            rho = float(run["rho"])
            current = best_runs.get(rho)
            if current is None or int(run["high_mu_transition_count"]) > int(
                current["high_mu_transition_count"]
            ):
                best_runs[rho] = run
    runs = [best_runs[rho] for rho in sorted(best_runs)]
    if not runs:
        raise SystemExit(f"No run rows in 209-point manifests under {study_dir}")
    sizes = {int(run["N"]) for run in runs}
    if len(sizes) != 1:
        raise SystemExit(f"Manifest contains multiple system sizes: {sizes}")
    N = sizes.pop()

    candidate_rows = []
    summary_rows = []
    for run in runs:
        rho = float(run["rho"])
        target_delta = float(run["Delta"])
        run_dir = Path(run["run_root"])
        candidates = {
            int(row["candidate_rank"]): float(row["predicted_mu"])
            for row in read_csv(run_dir / "delta_zero_candidates.csv")
        }
        edges = {rank: [] for rank in candidates}
        for track in read_csv(run_dir / "transition_tracks.csv"):
            if abs(float(track["Delta"]) - target_delta) >= 1e-14:
                continue
            rank = int(track["candidate_rank"])
            edges.setdefault(rank, []).append(float(track["mu"]))

        full = partial = absent = anomalous = 0
        missing_mus = []
        for rank, predicted_mu in candidates.items():
            locations = sorted(edges.get(rank, []))
            count = len(locations)
            full += count == 2
            partial += count == 1
            absent += count == 0
            anomalous += count > 2
            if count < 2:
                missing_mus.append(predicted_mu)
            candidate_rows.append({
                "rho": rho,
                "Delta": target_delta,
                "candidate_rank": rank,
                "predicted_mu": predicted_mu,
                "detected_edges": count,
                "edge_mu_1": locations[0] if locations else "",
                "edge_mu_2": locations[1] if count >= 2 else "",
                "pair_separation": (
                    locations[1] - locations[0] if count == 2 else ""
                ),
            })
        summary_rows.append({
            "rho": rho,
            "N": N,
            "Delta": target_delta,
            "detected_transition_edges": sum(map(len, edges.values())),
            "candidates_with_two_edges": full,
            "candidates_with_one_edge": partial,
            "candidates_with_no_edges": absent,
            "candidates_with_more_than_two_edges": anomalous,
            "incomplete_candidate_mu_min": min(missing_mus, default=""),
            "incomplete_candidate_mu_max": max(missing_mus, default=""),
        })

    candidate_rows.sort(key=lambda row: (row["rho"], row["candidate_rank"]))
    summary_rows.sort(key=lambda row: row["rho"])
    candidate_path = study_dir / "peak_candidate_transition_locations.csv"
    summary_path = study_dir / "peak_candidate_transition_summary.csv"
    for path, rows in (
        (candidate_path, candidate_rows),
        (summary_path, summary_rows),
    ):
        with path.open("w", newline="") as output:
            writer = csv.DictWriter(output, fieldnames=list(rows[0]))
            writer.writeheader()
            writer.writerows(rows)

    figure, axis = plt.subplots(figsize=(12, 5.5), constrained_layout=True)
    colors = {0: "#b2182b", 1: "#fdae61", 2: "#1a9850"}
    labels = {0: "No edges", 1: "One edge", 2: "Paired edges"}
    for count in (0, 1, 2):
        selected = [row for row in candidate_rows if row["detected_edges"] == count]
        axis.scatter(
            [row["predicted_mu"] for row in selected],
            [row["rho"] for row in selected],
            s=12,
            marker="s",
            color=colors[count],
            label=labels[count],
            linewidths=0,
            alpha=0.8,
        )
    anomalous_rows = [
        row for row in candidate_rows if row["detected_edges"] > 2
    ]
    if anomalous_rows:
        axis.scatter(
            [row["predicted_mu"] for row in anomalous_rows],
            [row["rho"] for row in anomalous_rows],
            s=20,
            marker="x",
            color="#762a83",
            label="More than two edges",
        )
    axis.set_xlabel("Predicted positive-μ location at Δ=0")
    axis.set_ylabel("Hopping modulation ρ")
    axis.set_title(
        f"Transition-edge survival at each ρ's refined peak Δ (N={N})"
    )
    axis.grid(True, alpha=0.2)
    axis.legend(ncol=4, fontsize="small", loc="lower left")
    plot_path = study_dir / "peak_candidate_transition_map.png"
    figure.savefig(plot_path, dpi=180)
    plt.close(figure)

    print(plot_path)
    print(candidate_path)
    print(summary_path)
    for row in summary_rows:
        print(
            f"rho={row['rho']:g} Delta={row['Delta']:.8g}: "
            f"{row['detected_transition_edges']} edges; "
            f"{row['candidates_with_two_edges']} paired, "
            f"{row['candidates_with_one_edge']} partial, "
            f"{row['candidates_with_no_edges']} absent"
        )


if __name__ == "__main__":
    main(sys.argv)
