#!/usr/bin/env python3
"""Cartesian line analysis of N_gaps boundaries and their large-n limiting behaviour.

Reads boundary_observations.csv written by fit_gap_boundary_spirals.jl, re-tracks the
principal smooth boundary Delta_n(rho) of every transition n-1 <-> n by continuity
(rather than by Delta ordering), fits Delta = c + g*rho (and a quadratic for comparison),
converts to Archimedean polar parameters, and studies the n-dependence of the parameters.

Usage:
    python3 analyze_cartesian_boundary_lines.py <dataset_dir>
        [--min-transition 2] [--max-transition 51]

Output: <dataset_dir>/boundary_cartesian_line_analysis/
"""
import argparse
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

DELTA_MIN, DELTA_MAX = 0.001, 1.0
THETA_SPAN = DELTA_MAX - DELTA_MIN
MAX_MISSES = 6


def track_principal_boundary(obs):
    """Follow one smooth curve Delta(rho) from low to high rho by nearest-candidate continuity."""
    cands = {}
    for rho, g in obs.groupby("rho"):
        cands[rho] = (g["Delta"].to_numpy(), (g["delta_upper"] - g["delta_lower"]).to_numpy())
    rhos = sorted(cands)
    pts = []  # (rho, Delta, bracket)
    misses = 0
    for rho in rhos:
        ds, bs = cands[rho]
        if len(pts) == 0:
            i = int(np.argmin(ds))
            pts.append((rho, ds[i], bs[i]))
            continue
        arr = np.array(pts)
        last_rho, last_d = arr[-1, 0], arr[-1, 1]
        if len(pts) >= 3:
            k = arr[-5:]
            slope, icpt = np.polyfit(k[:, 0], k[:, 1], 1)
            pred = icpt + slope * rho
            tol = (0.07 * abs(pred) + 0.5 * abs(slope) * 0.05 + 3 * max(arr[-1, 2], 1e-9)) * (1 + 0.5 * misses)
        else:
            pred = last_d * (rho - 0.95) / (last_rho - 0.95)
            tol = 0.4 * abs(pred)
        i = int(np.argmin(np.abs(ds - pred)))
        if abs(ds[i] - pred) <= tol:
            pts.append((rho, ds[i], bs[i]))
            misses = 0
        else:
            misses += 1
            if misses > MAX_MISSES:
                break
    return pd.DataFrame(pts, columns=["rho", "Delta", "bracket"])


def ols(x, y, deg):
    X = np.vander(x, deg + 1, increasing=True)
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    dof = max(len(x) - deg - 1, 1)
    s2 = res @ res / dof
    cov = s2 * np.linalg.inv(X.T @ X)
    return beta, np.sqrt(np.diag(cov)), res


def block_cv_rmse(x, y, deg, folds=5):
    idx = np.array_split(np.arange(len(x)), folds)
    err = []
    for f in idx:
        tr = np.setdiff1d(np.arange(len(x)), f)
        if len(tr) < deg + 2 or len(f) == 0:
            continue
        beta, _, _ = ols(x[tr], y[tr], deg)
        err.append(y[f] - np.vander(x[f], deg + 1, increasing=True) @ beta)
    return float(np.sqrt(np.mean(np.concatenate(err) ** 2))) if err else np.nan


def jackknife_blocks(x, y, folds=5):
    """Spread of (g, rho0) when each contiguous rho block is left out."""
    gs, r0 = [], []
    for f in np.array_split(np.arange(len(x)), folds):
        tr = np.setdiff1d(np.arange(len(x)), f)
        b, _, _ = ols(x[tr], y[tr], 1)
        gs.append(b[1])
        r0.append(-b[0] / b[1])
    return np.std(gs, ddof=1), np.std(r0, ddof=1)


def fit_transition(n, pts):
    x, y = pts["rho"].to_numpy(), pts["Delta"].to_numpy()
    if len(x) < 8:
        return None
    (c, g), (sc, sg), res = ols(x, y, 1)
    (c2, g2, q2), _, res2 = ols(x, y, 2)
    rmse1, rmse2 = np.sqrt(np.mean(res**2)), np.sqrt(np.mean(res2**2))
    cv1, cv2 = block_cv_rmse(x, y, 1), block_cv_rmse(x, y, 2)
    sg_jk, sr0_jk = jackknife_blocks(x, y)
    # Archimedean polar form r = a + b*theta, theta = 2*pi*(Delta - DELTA_MIN)/THETA_SPAN
    b_pol = THETA_SPAN / (2 * np.pi * g)
    a_pol = (-c + DELTA_MIN) / g  # r at theta=0 (Delta=DELTA_MIN)
    return dict(
        transition_number=n, n_points=len(x), rho_min=x.min(), rho_max=x.max(),
        mean_Delta=y.mean(), g=g, g_se=sg, g_blockjk_sd=sg_jk, c=c, c_se=sc,
        rho0=-c / g, rho0_blockjk_sd=sr0_jk, n_times_g=n * g, rmse_line=rmse1,
        rel_rmse_line=rmse1 / y.mean(), cv_rmse_line=cv1, cv_rmse_quad=cv2,
        quad_curvature=q2, quad_better_cv=bool(cv2 < cv1 * 0.95),
        polar_b=b_pol, polar_a=a_pol, polar_b_over_n=b_pol / n,
    )


def asymptotic_fit(n, y, orders):
    """y = A + B/n + C/n^2 ... (orders = number of correction terms)."""
    X = np.column_stack([n ** (-float(k)) for k in range(orders + 1)])
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    return beta, X


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("dataset")
    ap.add_argument("--max-transition", type=int, default=51)
    ap.add_argument("--min-transition", type=int, default=2)
    a = ap.parse_args()
    src = os.path.join(a.dataset, "boundary_spiral_fit_assessment", "boundary_observations.csv")
    out = os.path.join(a.dataset, "boundary_cartesian_line_analysis")
    os.makedirs(out, exist_ok=True)
    obs = pd.read_csv(src)

    tracked, rows = {}, []
    for n in range(a.min_transition, a.max_transition + 1):
        o = obs[obs.transition_number == n]
        if o.empty:
            continue
        t = track_principal_boundary(o)
        tracked[n] = t
        r = fit_transition(n, t)
        if r:
            rows.append(r)
    fits = pd.DataFrame(rows)
    fits.to_csv(os.path.join(out, "cartesian_line_fits.csv"), index=False)
    pd.concat([t.assign(transition_number=n) for n, t in tracked.items()]).to_csv(
        os.path.join(out, "tracked_principal_boundaries.csv"), index=False)

    # --- plots: tracked curves + fitted lines
    fitted_transitions = set(fits.transition_number.astype(int))
    sel = [n for n in (2, 3, 5, 8, 12, 16, 20, 25, 30, 35, 40, 45, 48, 51)
           if n in tracked and n in fitted_transitions]
    fig, axs = plt.subplots(3, 5, figsize=(20, 11))
    for ax, n in zip(axs.flat, sel):
        t, f = tracked[n], fits[fits.transition_number == n].iloc[0]
        ax.plot(t.rho, t.Delta, "k.", ms=4)
        xs = np.linspace(t.rho.min(), t.rho.max(), 50)
        ax.plot(xs, f.c + f.g * xs, "r-", lw=1)
        ax.set_title(f"n={n}  g={f.g:.4g}  rho0={f.rho0:.3g}")
        ax.set_xlabel("rho")
        ax.set_ylabel("Delta")
    for ax in axs.flat[len(sel):]:
        ax.axis("off")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "tracked_boundaries_with_line_fits.png"), dpi=110)
    plt.close(fig)

    # --- residuals of line fits (curvature structure)
    fig, axs = plt.subplots(2, 4, figsize=(18, 7))
    for ax, n in zip(axs.flat, [3, 8, 15, 25, 35, 42, 48, 51]):
        if n not in tracked or n not in fitted_transitions:
            continue
        t, f = tracked[n], fits[fits.transition_number == n].iloc[0]
        ax.plot(t.rho, (t.Delta - (f.c + f.g * t.rho)) / t.Delta.mean(), "b.-", ms=4)
        ax.axhline(0, c="k", lw=0.5)
        ax.set_title(f"n={n}: relative line-fit residual")
        ax.set_xlabel("rho")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "line_fit_residuals.png"), dpi=110)
    plt.close(fig)

    # --- collapse: n * Delta_n(rho)
    fig, axs = plt.subplots(1, 2, figsize=(15, 6))
    cm = plt.cm.viridis
    for n, t in tracked.items():
        col = cm((n - a.min_transition) / (a.max_transition - a.min_transition))
        axs[0].plot(t.rho, n * t.Delta, ".-", ms=3, lw=0.6, color=col)
        axs[1].plot(t.rho, t.Delta, ".-", ms=3, lw=0.6, color=col)
    axs[0].set_title("collapse test: n * Delta_n(rho)  (colour = n)")
    axs[1].set_title("tracked Delta_n(rho)")
    axs[1].set_yscale("log")
    for ax in axs:
        ax.set_xlabel("rho")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "scaling_collapse_n_times_Delta.png"), dpi=110)
    plt.close(fig)

    # --- parameter trends
    n_arr = fits.transition_number.to_numpy(float)
    fig, axs = plt.subplots(2, 3, figsize=(18, 9))
    axs[0, 0].errorbar(n_arr, fits.g, yerr=fits.g_blockjk_sd, fmt="o-", ms=3)
    axs[0, 0].set_yscale("log"); axs[0, 0].set_title("slope g_n = dDelta/drho")
    axs[0, 1].errorbar(n_arr, fits.n_times_g, yerr=fits.n_times_g * fits.g_blockjk_sd / fits.g, fmt="o-", ms=3)
    axs[0, 1].set_title("n * g_n  (flat => g ~ 1/n)")
    axs[0, 2].errorbar(n_arr, fits.rho0, yerr=fits.rho0_blockjk_sd, fmt="o-", ms=3)
    axs[0, 2].set_title("rho0_n = -c/g (rho-intercept)")
    axs[1, 0].plot(n_arr, fits.polar_b, "o-", ms=3); axs[1, 0].set_title("Archimedean slope b_n (dr/dtheta)")
    axs[1, 1].plot(n_arr, fits.polar_b_over_n, "o-", ms=3); axs[1, 1].set_title("b_n / n")
    axs[1, 2].plot(n_arr, fits.rel_rmse_line, "o-", ms=3, label="line rel rmse")
    axs[1, 2].plot(n_arr, fits.cv_rmse_line / fits.mean_Delta, "s-", ms=3, label="line CV")
    axs[1, 2].plot(n_arr, fits.cv_rmse_quad / fits.mean_Delta, "^-", ms=3, label="quad CV")
    axs[1, 2].set_yscale("log"); axs[1, 2].legend(); axs[1, 2].set_title("relative fit error")
    for ax in axs.flat:
        ax.set_xlabel("transition number n")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "line_parameter_trends.png"), dpi=110)
    plt.close(fig)

    # --- limiting-law tests, with hold-out of the largest transitions
    lim_rows = []
    quantities = {"n_times_g": fits.n_times_g.to_numpy(), "rho0": fits.rho0.to_numpy(),
                  "polar_b_over_n": fits.polar_b_over_n.to_numpy()}
    # fit window starts at n>=8 to avoid early irregular boundaries
    max_fit_n = int(n_arr.max())
    holdout_start = min(41, max(a.min_transition, int(np.floor(max_fit_n * 0.75))))
    for qname, q in quantities.items():
        for n_lo in (8, 15):
            m_all = n_arr >= n_lo
            train = m_all & (n_arr <= holdout_start)
            test = m_all & (n_arr > holdout_start)
            if train.sum() < 3 or not m_all.any():
                continue
            for order in (0, 1, 2):
                beta, X = asymptotic_fit(n_arr[train], q[train], order)
                pred_test = (np.column_stack([n_arr[test] ** (-float(k)) for k in range(order + 1)]) @ beta
                             if test.any() else np.array([]))
                beta_all, Xa = asymptotic_fit(n_arr[m_all], q[m_all], order)
                resid = q[m_all] - Xa @ beta_all
                lim_rows.append(dict(quantity=qname, n_lo=n_lo, corrections=order,
                                     holdout_start_n=holdout_start,
                                     limit_A_train=beta[0], limit_A_all=beta_all[0],
                                     rmse_all=np.sqrt(np.mean(resid**2)),
                                     holdout_rmse=(np.sqrt(np.mean((q[test] - pred_test) ** 2))
                                                   if test.any() else np.nan),
                                     holdout_mean_value=(q[test].mean() if test.any() else np.nan)))
    lim = pd.DataFrame(lim_rows)
    lim.to_csv(os.path.join(out, "limiting_law_fits.csv"), index=False)

    # windowed trend: rolling mean/sd of quantities over blocks of 10 transitions
    win = []
    for lo in range(a.min_transition, a.max_transition - 8, 5):
        m = (n_arr >= lo) & (n_arr < lo + 10)
        if m.sum() < 5:
            continue
        win.append(dict(n_from=lo, n_to=lo + 9, n_times_g_mean=fits.n_times_g[m].mean(),
                        n_times_g_sd=fits.n_times_g[m].std(), rho0_mean=fits.rho0[m].mean(),
                        rho0_sd=fits.rho0[m].std(), polar_b_over_n_mean=fits.polar_b_over_n[m].mean(),
                        polar_b_over_n_sd=fits.polar_b_over_n[m].std()))
    win = pd.DataFrame(win)
    win.to_csv(os.path.join(out, "windowed_parameter_statistics.csv"), index=False)

    # --- polar overlay of tracked + fitted lines
    fig, axs = plt.subplots(1, 2, figsize=(18, 9), subplot_kw=dict(projection="polar"))
    for ax, (lo, hi) in zip(axs, [(2, 15), (16, 51)]):
        for n, t in tracked.items():
            if not lo <= n <= hi or n not in fitted_transitions:
                continue
            f = fits[fits.transition_number == n].iloc[0]
            col = cm((n - a.min_transition) / (a.max_transition - a.min_transition))
            th = 2 * np.pi * (t.Delta - DELTA_MIN) / THETA_SPAN
            ax.plot(th, t.rho, ".", ms=2, color=col)
            xs = np.linspace(t.rho.min(), t.rho.max(), 60)
            ax.plot(2 * np.pi * ((f.c + f.g * xs) - DELTA_MIN) / THETA_SPAN, xs, "-", lw=0.6, color=col)
        ax.set_title(f"tracked boundaries + Archimedean (linear) fits, n={lo}..{min(hi, max_fit_n)}")
    fig.savefig(os.path.join(out, "polar_overlay_tracked_and_line_fits.png"), dpi=110)
    plt.close(fig)


    # --- plateau (step) analysis of the slope g_n
    PHI = (1 + 5**0.5) / 2
    ok = fits[(fits.transition_number >= 4) & (fits.rel_rmse_line < 0.1)].reset_index(drop=True)  # drop n<4 irregular, n=35 mis-track
    ratio = ok.g / ok.g.shift(1)
    starts = [0] + [i for i in range(1, len(ok)) if not 0.93 < ratio[i] < 1.07 or ok.transition_number[i] - ok.transition_number[i - 1] > 1]
    plat = []
    for k, s0 in enumerate(starts):
        s1 = starts[k + 1] if k + 1 < len(starts) else len(ok)
        seg = ok.iloc[s0:s1]
        nn = seg.transition_number.to_numpy(float)
        slope_r0 = np.polyfit(nn, seg.rho0, 1)[0] if len(seg) > 2 else np.nan
        plat.append(dict(plateau=k, n_start=int(nn[0]), n_end=int(nn[-1]), length=len(seg),
                         g_mean=seg.g.mean(), g_sd_within=seg.g.std(), g_first=seg.g.iloc[0],
                         nstart_times_g_first=nn[0] * seg.g.iloc[0], rho0_first=seg.rho0.iloc[0],
                         rho0_last=seg.rho0.iloc[-1], rho0_slope_per_n=slope_r0,
                         dc_jump_at_start=(seg.c.iloc[0] - ok.c.iloc[s0 - 1]) if s0 else np.nan))
    plat = pd.DataFrame(plat)
    if plat.empty:
        print("No reliable slope plateaus; geometric extrapolation is not available.", file=sys.stderr)
        return 1
    plat["g_ratio_to_previous"] = plat.g_mean.shift(1) / plat.g_mean
    plat["n_start_ratio_to_previous"] = plat.n_start / plat.n_start.shift(1)
    plat.to_csv(os.path.join(out, "slope_plateaus.csv"), index=False)
    if len(plat) < 3:
        print(f"Only {len(plat)} slope plateaus; geometric extrapolation requires at least three.", file=sys.stderr)
        return 0
    # geometric law for plateau slopes: ln g_k = ln g_0 - k*ln(r)
    kk = np.arange(len(plat), dtype=float)
    p_g = np.polyfit(kk, np.log(plat.g_mean), 1)
    p_n = np.polyfit(kk, np.log(plat.n_start), 1)
    # leave-last-out prediction of the final plateau and forecast of the next one
    p_g_lo = np.polyfit(kk[:-1], np.log(plat.g_mean[:-1]), 1)
    pred_last = float(np.exp(np.polyval(p_g_lo, kk[-1])))
    forecast = dict(ratio_g_fit=float(np.exp(-p_g[0])), ratio_nstart_fit=float(np.exp(p_n[0])), phi=PHI,
                    leave_last_out_g_pred=pred_last, last_g_actual=float(plat.g_mean.iloc[-1]),
                    next_g_forecast=float(np.exp(np.polyval(p_g, kk[-1] + 1))),
                    next_n_start_forecast=float(np.exp(np.polyval(p_n, kk[-1] + 1))),
                    next_n_start_forecast_phi=float(plat.n_start.iloc[-1] * PHI),
                    next_g_forecast_phi=float(plat.g_mean.iloc[-1] / PHI),
                    mean_nstart_times_g=float(plat.nstart_times_g_first.mean()),
                    sd_nstart_times_g=float(plat.nstart_times_g_first.std()))
    pd.DataFrame([forecast]).to_csv(os.path.join(out, "plateau_geometric_law_and_forecast.csv"), index=False)

    fig, axs = plt.subplots(2, 2, figsize=(15, 10))
    ax = axs[0, 0]
    ax.semilogy(fits.transition_number, fits.g, "ko", ms=3, label="g_n")
    for _, r in plat.iterrows():
        ax.hlines(r.g_mean, r.n_start - 0.4, r.n_end + 0.4, colors="r", lw=2)
    ax.set_title("slope g_n: step function; red = plateau means"); ax.set_xlabel("n"); ax.legend()
    ax = axs[0, 1]
    ax.semilogy(kk, plat.g_mean, "ro-", label="plateau g")
    ax.semilogy(kk, np.exp(np.polyval(p_g, kk)), "k--", label=f"fit ratio={np.exp(-p_g[0]):.3f}")
    ax.semilogy(kk, plat.g_mean.iloc[0] * PHI ** (-kk), "b:", label=f"golden ratio {PHI:.3f}")
    ax.set_xlabel("plateau index"); ax.set_title("plateau slopes: geometric (golden?) law"); ax.legend()
    ax = axs[1, 0]
    ax.plot(fits.transition_number, fits.rho0, "ko-", ms=3)
    for s in plat.n_start:
        ax.axvline(s, c="r", lw=0.5)
    ax.set_title("rho0_n: sawtooth, resets at each plateau start"); ax.set_xlabel("n")
    ax = axs[1, 1]
    ax.semilogy(kk, plat.n_start, "go-", label="plateau start n")
    ax.semilogy(kk, np.exp(np.polyval(p_n, kk)), "k--", label=f"fit ratio={np.exp(p_n[0]):.3f}")
    ax.set_xlabel("plateau index"); ax.set_title("plateau start n: geometric?"); ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(out, "slope_plateaus_and_geometric_law.png"), dpi=110)
    plt.close(fig)
    print(plat.round(5).to_string())
    print(forecast)

    print(fits[["transition_number", "n_points", "rho_min", "rho_max", "g", "n_times_g", "rho0",
                "rel_rmse_line", "cv_rmse_line", "cv_rmse_quad", "quad_curvature"]].to_string())
    print(lim.to_string())
    print(win.to_string())


if __name__ == "__main__":
    sys.exit(main())
