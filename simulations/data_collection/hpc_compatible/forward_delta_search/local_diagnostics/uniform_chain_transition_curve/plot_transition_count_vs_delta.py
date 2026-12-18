#!/usr/bin/env python3
"""Plot transition-count curves versus Delta across system sizes."""

import argparse
import csv
import io
import tarfile
from collections import defaultdict
from pathlib import Path

import matplotlib.pyplot as plt
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from matplotlib.cm import ScalarMappable
import numpy as np


MARKERS = {200: "o", 500: "s", 1000: "^"}
LINE_STYLES = {200: "-", 500: "--", 1000: "-."}
REFERENCE_MARKER = "D"
REFERENCE_LINE_STYLE = ":"


def parse_curve(source, label):
    rows = []
    for row in csv.DictReader(source):
        rows.append({
            "N": int(row["N"]),
            "rho": float(row["rho"]),
            "Delta": float(row["Delta"]),
            "count": int(row["total_transitions"]),
            "kappa": float(row["kappa"]),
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


def plot_curves(datasets, output, reference_curves=None):
    rho_sets = [set(curves) for curves in datasets.values()]
    if reference_curves is not None:
        rho_sets.append(set(reference_curves))
    rhos = sorted(set().union(*rho_sets))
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

    red_colorbar = None
    if reference_curves is not None:
        reference_rhos = sorted(reference_curves)
        red_palette = plt.get_cmap("Reds")(
            np.linspace(0.35, 0.9, len(reference_rhos)))
        red_cmap = ListedColormap(red_palette)
        if len(reference_rhos) == 1:
            boundaries = [reference_rhos[0] - 0.5, reference_rhos[0] + 0.5]
        else:
            midpoints = [
                (left + right) / 2
                for left, right in zip(reference_rhos, reference_rhos[1:])
            ]
            boundaries = [
                reference_rhos[0] - (reference_rhos[1] - reference_rhos[0]) / 2,
                *midpoints,
                reference_rhos[-1] +
                (reference_rhos[-1] - reference_rhos[-2]) / 2,
            ]
        red_norm = BoundaryNorm(boundaries, red_cmap.N)
        red_colors = {
            rho: red_cmap(red_norm(rho)) for rho in reference_rhos
        }
        for rho, curve in reference_curves.items():
            deltas = [row["Delta"] for row in curve]
            counts = [row["count"] for row in curve]
            color = red_colors[rho]
            options = {
                "color": color,
                "linestyle": REFERENCE_LINE_STYLE,
                "marker": REFERENCE_MARKER,
                "markersize": 3,
                "markevery": max(1, len(curve) // 14),
                "linewidth": 1.35,
                "zorder": 4,
            }
            count_axis.plot(deltas, counts, **options)
            normalized_axis.plot(
                deltas, [count / 1000 for count in counts], **options)
        red_colorbar = ScalarMappable(norm=red_norm, cmap=red_cmap)
        red_colorbar.set_array([])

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
            linestyle=LINE_STYLES.get(N, ":"), label=f"N={N}, κ=2Δ/N")
        for N in sorted(datasets)
    ]
    if reference_curves is not None:
        size_handles.append(Line2D(
            [0], [0], color="red", marker=REFERENCE_MARKER,
            linestyle=REFERENCE_LINE_STYLE,
            label="N=1000, κ=2Δ/500"))
    missing_n1000 = sorted(
        rho for rho in rhos if rho not in datasets.get(1000, {}))
    availability_parts = []
    if missing_n1000:
        availability_parts.append(
            "N=1000, κ=2Δ/N unavailable for ρ=" +
            ", ".join(f"{rho:g}" for rho in missing_n1000))
    if reference_curves is not None:
        availability_parts.append(
            "Red curves: N=1000, κ=2Δ/500; red shades encode ρ")
    availability = "; ".join(availability_parts)
    if availability:
        figure.text(0.5, 0.965, availability, ha="center", fontsize=9)
    figure.legend(
        handles=rho_handles, title="ρ, κ=2Δ/N curves",
        loc="upper center", bbox_to_anchor=(0.45, 0.935),
        ncol=min(7, len(rho_handles)), frameon=False)
    figure.legend(
        handles=size_handles, loc="lower center", bbox_to_anchor=(0.5, 0.015),
        ncol=len(size_handles), frameon=False)
    figure.subplots_adjust(
        top=0.80, bottom=0.12, hspace=0.23,
        right=0.88 if red_colorbar is not None else 0.98)
    if red_colorbar is not None:
        colorbar = figure.colorbar(
            red_colorbar, ax=[count_axis, normalized_axis],
            location="right", pad=0.025, ticks=reference_rhos)
        colorbar.set_ticklabels([f"{rho:g}" for rho in reference_rhos])
        colorbar.set_label("ρ for red curves\n(N=1000, κ=2Δ/500)")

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
    parser.add_argument(
        "--n1000-kappa-ref500", type=Path,
        help="Overlay N=1000 curves using the fixed κ=2Δ/500 policy")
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

    reference_curves = None
    if args.n1000_kappa_ref500 is not None:
        reference_size, reference_curves = load_curves(
            args.n1000_kappa_ref500)
        if reference_size != 1000:
            raise SystemExit(
                "Reference-kappa overlay must contain N=1000 data, "
                f"found N={reference_size}")
        for rho, curve in reference_curves.items():
            for row in curve:
                expected_kappa = 2 * row["Delta"] / 500
                if not np.isclose(
                        row["kappa"], expected_kappa, rtol=1e-9, atol=0.0):
                    raise SystemExit(
                        f"Unexpected kappa for rho={rho:g}, "
                        f"Delta={row['Delta']:g}: {row['kappa']:g}")

    output = args.output
    if output is None:
        source_arg = args.n1000_kappa_ref500 or args.n1000_study
        source = source_arg.expanduser().resolve()
        suffix = (
            "_kappa_ref500_overlay_transitions_vs_delta.png"
            if reference_curves is not None else "_transitions_vs_delta.png"
        )
        output = source.parent / f"{source.stem}{suffix}"
    plot_curves(datasets, output.expanduser().resolve(), reference_curves)


if __name__ == "__main__":
    main()
