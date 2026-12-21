#!/usr/bin/env python3
"""Step hierarchy of the boundary slopes g_n = dDelta_n/drho at fixed-n, within a low-rho window.

Uses survival_steps_Delta_n_of_rho.csv from analyze_gap_count_vs_delta.py. For each n the
decay-branch crossing Delta_n(rho) is fitted by a line over a rho window; the fits are used only
up to the first n whose line fit degrades (relative RMSE above --max-rel-rmse). Large downward
steps of ln g_n are then located for a sweep of thresholds and their positions and sizes are
compared with silver, golden and integer-ratio hypotheses.

Usage: python3 analyze_geometric_slope_hierarchy.py <dataset_dir> [--rho-lo 1.5 --rho-hi 2.0]
Output: <dataset_dir>/geometric_slope_hierarchy/
"""
import argparse
from pathlib import Path

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

SILVER = 1 + np.sqrt(2)
GOLD = (1 + np.sqrt(5)) / 2
THRESHOLDS = (0.07, 0.10, 0.15, 0.20, 0.30)


def sequence(kind, count):
    a, b = (1, 2) if kind == "pell" else (1, 2)
    out = [a, b]
    while len(out) < count:
        out.append((2 * out[-1] + out[-2]) if kind == "pell" else out[-1] + out[-2])
    return np.array(out)


def fit_slopes(steps, rho_lo, rho_hi, min_points, max_rel_bracket):
    window = steps[steps.rho.between(rho_lo, rho_hi) & (steps.rel_bracket <= max_rel_bracket)]
    rows = []
    for n, group in window.groupby("n"):
        if len(group) < min_points:
            continue
        rho = group.rho.to_numpy()
        delta = ((group.Delta + group.delta_upper) / 2).to_numpy()
        slope, intercept = np.polyfit(rho, delta, 1)
        resid = delta - slope * rho - intercept
        dof = len(rho) - 2
        se = np.sqrt(resid @ resid / dof / np.sum((rho - rho.mean()) ** 2))
        rows.append(dict(n=int(n), n_points=len(rho), g=slope, g_se=se, rho0=-intercept / slope,
                         rel_rmse=np.sqrt(np.mean(resid**2)) / delta.mean()))
    return pd.DataFrame(rows).sort_values("n").reset_index(drop=True)


def usable_range(fits, max_rel_rmse):
    """Contiguous n range from the first fitted n up to the first line-fit or sign breakdown."""
    bad = (fits.rel_rmse > max_rel_rmse) | (fits.g <= 0)
    first_bad = fits.index[bad].min() if bad.any() else len(fits)
    return fits.iloc[:first_bad].copy()


def locate_steps(fits, threshold, n_min):
    d = np.log(fits.g.shift(1) / fits.g)
    return fits[(d > threshold) & (fits.n > n_min) & (fits.n.diff() == 1)].assign(
        log_drop=d).reset_index(drop=True)


def geometric_fit(positions, values):
    """Least-squares ln(value) = a + b*k and its standard error for the ratio exp(b)."""
    if len(values) < 3:
        return np.nan, np.nan
    k = np.arange(len(values), dtype=float)
    y = np.log(values)
    (b, a), res, *_ = np.polyfit(k, y, 1, full=True)
    dof = len(k) - 2
    se = np.sqrt((res[0] if len(res) else 0.0) / dof / np.sum((k - k.mean()) ** 2)) if dof > 0 else np.nan
    return b, se


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dataset", type=Path)
    parser.add_argument("--rho-lo", type=float, default=1.5)
    parser.add_argument("--rho-hi", type=float, default=2.0)
    parser.add_argument("--max-rel-rmse", type=float, default=0.03)
    parser.add_argument("--min-points", type=int, default=8)
    parser.add_argument("--max-rel-bracket", type=float, default=0.1)
    parser.add_argument("--n-min", type=int, default=3)
    args = parser.parse_args()
    out = args.dataset / "geometric_slope_hierarchy"
    out.mkdir(exist_ok=True)
    steps = pd.read_csv(args.dataset / "gap_count_vs_delta_analysis/survival_steps_Delta_n_of_rho.csv")
    all_fits = fit_slopes(steps, args.rho_lo, args.rho_hi, args.min_points, args.max_rel_bracket)
    fits = usable_range(all_fits[all_fits.n >= 2], args.max_rel_rmse)
    all_fits.to_csv(out / "slope_fits_all_n.csv", index=False)
    fits.to_csv(out / "slope_fits_usable_n.csv", index=False)
    n_max = int(fits.n.max())

    rows, step_tables = [], []
    for threshold in THRESHOLDS:
        found = locate_steps(fits, threshold, args.n_min)
        found["threshold"] = threshold
        step_tables.append(found)
        pos = found.n.to_numpy(float)
        ratios_pos = pos[1:] / pos[:-1]
        # Plateau slope levels: median g between consecutive steps, with the first level starting at n_min.
        edges = [args.n_min, *found.n.astype(int), n_max + 1]
        levels = [fits[(fits.n >= lo) & (fits.n < hi)].g.median() for lo, hi in zip(edges[:-1], edges[1:])]
        levels = np.array([x for x in levels if np.isfinite(x)])
        b_pos, se_pos = geometric_fit(pos, pos)
        b_g, se_g = geometric_fit(levels, levels)
        rows.append(dict(threshold=threshold, n_steps=len(found), step_positions=" ".join(map(str, found.n)),
                         position_ratios=" ".join(f"{r:.2f}" for r in ratios_pos),
                         level_ratios=" ".join(f"{r:.2f}" for r in levels[:-1] / levels[1:]),
                         position_ratio_geomfit=np.exp(b_pos) if len(pos) >= 3 else np.nan,
                         position_ratio_se=np.exp(b_pos) * se_pos if len(pos) >= 3 else np.nan,
                         level_ratio_geomfit=np.exp(-b_g) if len(levels) >= 3 else np.nan))
    summary = pd.DataFrame(rows)
    summary.to_csv(out / "step_threshold_sweep.csv", index=False)
    pd.concat(step_tables).to_csv(out / "steps_by_threshold.csv", index=False)

    # Distance of each step position to Pell / Fibonacci numbers, including +/-1 offsets
    # for the count-versus-boundary labelling convention.
    ref = {"pell": sequence("pell", 12), "fibonacci": sequence("fib", 14)}
    default = pd.concat(step_tables)
    default = default[default.threshold == 0.15]
    cmp_rows = []
    for _, r in default.iterrows():
        row = dict(step_n=int(r.n), log_drop=r.log_drop, g_before=r.g * np.exp(r.log_drop), g_after=r.g)
        for name, seq in ref.items():
            diffs = r.n - seq
            row[f"nearest_{name}"] = int(seq[np.argmin(np.abs(diffs))])
            row[f"offset_{name}"] = int(diffs[np.argmin(np.abs(diffs))])
        cmp_rows.append(row)
    pd.DataFrame(cmp_rows).to_csv(out / "step_positions_vs_pell_fibonacci_threshold_0.15.csv", index=False)

    # Null: random step positions of the same count in the same range; how often do they land as
    # close to Pell numbers (offset within +/-1) as observed?
    rng = np.random.default_rng(0)
    obs = default.n.to_numpy(int)
    pell = ref["pell"]
    fib = ref["fibonacci"]

    def close_fraction(positions, seq):
        return np.mean([np.min(np.abs(p - seq)) <= 1 for p in positions]) if len(positions) else np.nan

    null_pool = np.arange(args.n_min + 1, n_max + 1)
    stats = {}
    for name, seq in (("pell", pell), ("fibonacci", fib)):
        o = close_fraction(obs, seq)
        null = np.array([close_fraction(rng.choice(null_pool, len(obs), replace=False), seq)
                         for _ in range(5000)]) if len(obs) else np.array([np.nan])
        stats[name] = dict(observed_fraction_within_1=o, null_mean=float(np.mean(null)),
                           p_value=float((1 + np.sum(null >= o)) / (len(null) + 1)))
    pd.DataFrame(stats).T.to_csv(out / "pell_fibonacci_proximity_null_test.csv")

    fig, axes = plt.subplots(1, 2, figsize=(15, 5.5))
    ax = axes[0]
    ax.errorbar(fits.n, fits.g, yerr=fits.g_se, fmt="k.", ms=4, lw=0.5)
    for _, r in default.iterrows():
        ax.axvline(r.n, color="tab:red", lw=0.6, alpha=0.7)
    for p in pell[pell <= n_max]:
        ax.axvline(p, color="tab:blue", ls=":", lw=1)
    ax.set(yscale="log", xlabel="n", ylabel="g_n = dDelta_n/drho",
           title=f"rho {args.rho_lo}-{args.rho_hi}; red: steps > 0.15 in ln g; blue dotted: Pell numbers")
    ax = axes[1]
    ax.loglog(fits.n, fits.g * fits.n, "k.-", lw=0.5, ms=4)
    for _, r in default.iterrows():
        ax.axvline(r.n, color="tab:red", lw=0.6, alpha=0.7)
    ax.set(xlabel="n", ylabel="n * g_n", title="n*g_n: flat segments = g ~ 1/n")
    fig.tight_layout()
    fig.savefig(out / "slope_steps_vs_n.png", dpi=140)
    plt.close(fig)

    print(f"usable n: {int(fits.n.min())}-{n_max}; first breakdown is n={int(all_fits.n[all_fits.n > n_max].min()) if (all_fits.n > n_max).any() else 'none'}")
    print(summary.drop(columns=["position_ratio_se"]).to_string(index=False))
    print(pd.DataFrame(cmp_rows).round(4).to_string(index=False))
    print(pd.DataFrame(stats).T.to_string())


if __name__ == "__main__":
    main()
