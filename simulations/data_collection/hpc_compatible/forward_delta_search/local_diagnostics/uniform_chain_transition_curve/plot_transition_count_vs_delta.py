#!/usr/bin/env python3
"""Plot transition-count curves versus Delta across system sizes."""

import argparse
import csv
import io
import tarfile
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
import numpy as np


MARKERS = {200: "o", 500: "s", 1000: "^"}
LINE_STYLES = {200: "-", 500: "--", 1000: "-."}


def parse_curve(source, label):
    rows = []
    for row in csv.DictReader(source):
        rows.append({
            "N": int(row["N"]),
            "rho": float(row["rho"]),
            "Delta": float(row["Delta"]),
            "count": int(row["total_transitions"]),
            "source": label,
        })
    return rows


def load_curves(path):
    path = path.expanduser().resolve()
    rows = []
    if path.is_dir():
        direct = path / "combined_transition_curves.csv"
        files = [direct] if direct.is_file() else sorted(
            path.rglob("combined_transition_curves.csv"))
        for curve_file in files:
            with curve_file.open(newline="") as source:
                rows.extend(parse_curve(source, str(curve_file)))
    elif path.is_file() and tarfile.is_tarfile(path):
        with tarfile.open(path, "r:*") as archive:
            for member in archive.getmembers():
                if (member.isfile() and
                        Path(member.name).name == "combined_transition_curves.csv"):
                    stream = archive.extractfile(member)
                    if stream is not None:
                        source = io.TextIOWrapper(stream, encoding="utf-8-sig")
                        rows.extend(parse_curve(source, member.name))
    else:
        raise SystemExit(f"Study directory or tar archive not found: {path}")

    if not rows:
        raise SystemExit(f"No combined transition curves found in {path}")
    sizes = {row["N"] for row in rows}
    if len(sizes) != 1:
        raise SystemExit(f"Expected one system size in {path}, found {sizes}")
    size = sizes.pop()

    grouped = {}
    for row in rows:
        key = (row["rho"], row["Delta"])
        current = grouped.get(key)
        if current is None or row["count"] > current["count"]:
            grouped[key] = row

    by_rho = defaultdict(list)
    for row in grouped.values():
        by_rho[row["rho"]].append(row)
    for curve in by_rho.values():
        curve.sort(key=lambda row: row["Delta"])
    return size, dict(by_rho)


def plot_curves(datasets, output):
    rhos = sorted(set().union(*(set(curves) for curves in datasets.values())))
    colors = plt.get_cmap("viridis")(np.linspace(0.05, 0.95, len(rhos)))
    figure, (count_axis, normalized_axis) = plt.subplots(
        2, 1, figsize=(12, 9), sharex=True)

    for rho, color in zip(rhos, colors):
        for N in sorted(datasets):
            curve = datasets[N].get(rho)
            if not curve:
                continue
            deltas = [row["Delta"] for row in curve]
            counts = [row["count"] for row in curve]
            normalized = [count / N for count in counts]
            markevery = max(1, len(curve) // 14)
            options = {
                "color": color,
                "linestyle": LINE_STYLES.get(N, ":"),
                "marker": MARKERS.get(N, "D"),
                "markersize": 3,
                "markevery": markevery,
                "linewidth": 1.15,
            }
            count_axis.plot(deltas, counts, **options)
            normalized_axis.plot(deltas, normalized, **options)

    count_axis.set_xscale("log")
    count_axis.set_ylabel("Detected transitions")
    count_axis.set_title("Transition count vs pairing Δ")
    count_axis.set_ylim(bottom=0)
    count_axis.grid(True, which="both", alpha=0.25)

    normalized_axis.set_xscale("log")
    normalized_axis.set_xlabel("Pairing Δ")
    normalized_axis.set_ylabel("Detected transitions / N")
    normalized_axis.set_ylim(0, 1.05)
    normalized_axis.grid(True, which="both", alpha=0.25)

    rho_handles = [
        Line2D([0], [0], color=color, linewidth=2, label=f"ρ={rho:g}")
        for rho, color in zip(rhos, colors)
    ]
    size_handles = [
        Line2D(
            [0], [0], color="black", marker=MARKERS.get(N, "D"),
            linestyle=LINE_STYLES.get(N, ":"), label=f"N={N}")
        for N in sorted(datasets)
    ]
    missing_n1000 = sorted(
        rho for rho in rhos if rho not in datasets.get(1000, {}))
    availability = (
        "N=1000 unavailable for ρ=" +
        ", ".join(f"{rho:g}" for rho in missing_n1000)
        if missing_n1000 else "All plotted ρ values have N=1000 data"
    )
    figure.text(0.5, 0.965, availability, ha="center", fontsize=9)
    figure.legend(
        handles=rho_handles, loc="upper center", bbox_to_anchor=(0.5, 0.935),
        ncol=min(7, len(rho_handles)), frameon=False)
    figure.legend(
        handles=size_handles, loc="lower center", bbox_to_anchor=(0.5, 0.015),
        ncol=len(size_handles), frameon=False)
    figure.subplots_adjust(top=0.86, bottom=0.12, hspace=0.23)

    output.parent.mkdir(parents=True, exist_ok=True)
    figure.savefig(output, dpi=180)
    plt.close(figure)
    print(output)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("n200_study", type=Path)
    parser.add_argument("n500_study", type=Path)
    parser.add_argument("n1000_study", type=Path,
                        help="N=1000 campaign directory or .tar archive")
    parser.add_argument("--output", type=Path)
    args = parser.parse_args()

    datasets = {}
    for expected_size, path in (
            (200, args.n200_study),
            (500, args.n500_study),
            (1000, args.n1000_study)):
        size, curves = load_curves(path)
        if size != expected_size:
            raise SystemExit(
                f"{path} contains N={size}; expected N={expected_size}")
        datasets[size] = curves

    output = args.output
    if output is None:
        source = args.n1000_study.expanduser().resolve()
        output = source.parent / f"{source.stem}_transitions_vs_delta.png"
    plot_curves(datasets, output.expanduser().resolve())


if __name__ == "__main__":
    main()
