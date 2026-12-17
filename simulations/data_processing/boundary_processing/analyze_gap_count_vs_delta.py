#!/usr/bin/env python3
"""N_gaps(Delta) curves, one per rho: data-range selection, functional-form fits and
links to the boundary-line / golden-ratio plateau analysis.

Usage: python3 analyze_gap_count_vs_delta.py <dataset_dir>
Output: <dataset_dir>/gap_count_vs_delta_analysis/
"""
import os
import sys

import matplotlib

matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

PHI = (1 + 5**0.5) / 2
N_MIN = 2          # N=1 is the censored floor (0<->1 boundary unobservable)
MIN_POINTS = 8


def survival_steps(g):
    """Delta_n = largest sampled Delta with N >= n, for the decaying branch right of the N peak.
    Using the last occurrence makes the staircase monotone and robust to isolated noisy samples."""
    d, n = g.Delta.to_numpy(), g.N_gaps.to_numpy()
    peak_n = n.max()
    d_peak = d[n >= 0.95 * peak_n].max()  # right-most near-peak sample = start of decay
    rows = []
    for k in range(N_MIN, int(peak_n) + 1):
        sel = d[n >= k]
        if len(sel) == 0:
            continue
        dk = sel.max()
        if dk < d_peak:
            break
        # bracket: next sampled Delta above dk
        above = d[d > dk]
        up = above.min() if len(above) else np.nan
        rows.append((k, dk, up))
    return d_peak, pd.DataFrame(rows, columns=["n", "Delta", "delta_upper"])


def lstsq(X, y):
    beta, *_ = np.linalg.lstsq(X, y, rcond=None)
    res = y - X @ beta
    return beta, res


def aicc(res, k):
    n = len(res)
    s = max(res @ res / n, 1e-300)
    return n * np.log(s) + 2 * k + 2 * k * (k + 1) / max(n - k - 1, 1)


def fit_models(n, d, folds=5):
    """Fit ln n against several forms in Delta. Returns {model: dict}."""
    y = np.log(n)
    ones = np.ones_like(d)
    forms = {
        "exponential": (np.column_stack([ones, d]), 2),
        "power_law": (np.column_stack([ones, np.log(d)]), 2),
        "power_x_exp": (np.column_stack([ones, np.log(d), d]), 3),
        "log_quadratic": (np.column_stack([ones, np.log(d), np.log(d) ** 2]), 3),
    }
    out = {}
    idx = np.array_split(np.arange(len(y)), folds)
    for name, (X, k) in forms.items():
        beta, res = lstsq(X, y)
        cv = []
        for f in idx:
            tr = np.setdiff1d(np.arange(len(y)), f)
            b, _ = lstsq(X[tr], y[tr])
            cv.append(y[f] - X[f] @ b)
        out[name] = dict(beta=beta, rmse=float(np.sqrt(np.mean(res**2))), aicc=float(aicc(res, k)),
                         cv_rmse=float(np.sqrt(np.mean(np.concatenate(cv) ** 2))), res=res)
    reciprocal_ln_a = float(np.mean(y + np.log(d)))
    reciprocal_res = y - (reciprocal_ln_a - np.log(d))
    reciprocal_cv = []
    for f in idx:
        tr = np.setdiff1d(np.arange(len(y)), f)
        ln_a = float(np.mean(y[tr] + np.log(d[tr])))
        reciprocal_cv.append(y[f] - (ln_a - np.log(d[f])))
    out["reciprocal"] = dict(
        beta=np.array([reciprocal_ln_a, -1.0]),
        rmse=float(np.sqrt(np.mean(reciprocal_res**2))),
        aicc=float(aicc(reciprocal_res, 1)),
        cv_rmse=float(np.sqrt(np.mean(np.concatenate(reciprocal_cv) ** 2))),
        res=reciprocal_res,
    )
    # stretched exponential ln n = a - (d/lam)^beta  via scan over beta
    best = None
    for b in np.linspace(0.2, 1.5, 66):
        X = np.column_stack([ones, -(d**b)])
        beta, res = lstsq(X, y)
        if beta[1] <= 0:
            continue
        s = res @ res
        if best is None or s < best[0]:
            best = (s, b, beta, res)
    if best:
        s, b, beta, res = best
        X = np.column_stack([ones, -(d**b)])
        cv = []
        for f in idx:
            tr = np.setdiff1d(np.arange(len(y)), f)
            bb, _ = lstsq(X[tr], y[tr])
            cv.append(y[f] - X[f] @ bb)
        out["stretched_exp"] = dict(beta=np.array([beta[0], beta[1], b]), rmse=float(np.sqrt(np.mean(res**2))),
                                    aicc=float(aicc(res, 3)),
                                    cv_rmse=float(np.sqrt(np.mean(np.concatenate(cv) ** 2))), res=res)
    return out


def main():
    ds = sys.argv[1]
    out = os.path.join(ds, "gap_count_vs_delta_analysis")
    os.makedirs(out, exist_ok=True)
    raw = pd.read_csv(os.path.join(ds, "array_N_gaps_rho_Delta.csv")).sort_values(["rho", "Delta"])

    # ---- 1. data-range selection
    steps, rng = {}, []
    for rho, g in raw.groupby("rho"):
        d_peak, s = survival_steps(g)
        steps[rho] = s
        rng.append(dict(rho=rho, n_samples=len(g), delta_sample_min=g.Delta.min(), n_peak=int(g.N_gaps.max()),
                        delta_peak=d_peak, n_steps=len(s),
                        n_max_decay=int(s.n.max()) if len(s) else 0))
    rng = pd.DataFrame(rng)
    rng.to_csv(os.path.join(out, "data_range_per_rho.csv"), index=False)

    # n-range cut: the high-n end is limited by the peak (Delta_n >= Delta_peak) and by noisy
    # staircase (non-monotone raw counts). Choose n_hi per rho = largest n whose step is above the
    # peak and has a bracket narrower than 10% of Delta.
    allsteps = []
    for rho, s in steps.items():
        s = s.copy()
        s["rho"] = rho
        s["rel_bracket"] = (s.delta_upper - s.Delta) / s.Delta
        allsteps.append(s)
    allsteps = pd.concat(allsteps)
    allsteps.to_csv(os.path.join(out, "survival_steps_Delta_n_of_rho.csv"), index=False)

    # ---- 2. functional-form fits per rho, for several n windows (robustness)
    windows = {"n2-10": (2, 10), "n3-30": (3, 30), "n5-40": (5, 40), "n2-all": (2, 10**6)}
    fit_rows = []
    for rho, s in steps.items():
        for wname, (lo, hi) in windows.items():
            w = s[(s.n >= lo) & (s.n <= hi) & (s.Delta > 0)]
            if len(w) < MIN_POINTS:
                continue
            n, d = w.n.to_numpy(float), w.Delta.to_numpy()
            res = fit_models(n, d)
            winner = min(res, key=lambda m: res[m]["cv_rmse"])
            row = dict(rho=rho, window=wname, n_points=len(w), cv_winner=winner)
            for m, r in res.items():
                row[f"{m}_cv_rmse"] = r["cv_rmse"]
                row[f"{m}_aicc"] = r["aicc"]
            row["power_exponent_alpha"] = -res["power_law"]["beta"][1]
            row["power_lnA"] = res["power_law"]["beta"][0]
            row["reciprocal_lnA"] = res["reciprocal"]["beta"][0]
            row["exp_rate"] = -res["exponential"]["beta"][1]
            row["stretched_beta"] = res["stretched_exp"]["beta"][2] if "stretched_exp" in res else np.nan
            fit_rows.append(row)
    fits = pd.DataFrame(fit_rows)
    fits.to_csv(os.path.join(out, "per_rho_fits.csv"), index=False)
    model_names = ["exponential", "power_law", "reciprocal", "stretched_exp", "power_x_exp", "log_quadratic"]
    summ = []
    for wname, grp in fits.groupby("window"):
        r = dict(window=wname, n_rho=len(grp))
        for m in model_names:
            r[f"{m}_median_cv_rmse"] = grp[f"{m}_cv_rmse"].median()
            r[f"{m}_wins"] = int((grp.cv_winner == m).sum())
        r["alpha_median"] = grp.power_exponent_alpha.median()
        r["alpha_p16"] = grp.power_exponent_alpha.quantile(0.16)
        r["alpha_p84"] = grp.power_exponent_alpha.quantile(0.84)
        r["stretched_beta_median"] = grp.stretched_beta.median()
        r["reciprocal_cv_rmse_median"] = grp["reciprocal_cv_rmse"].median()
        r["reciprocal_cv_rmse_p16"] = grp["reciprocal_cv_rmse"].quantile(0.16)
        r["reciprocal_cv_rmse_p84"] = grp["reciprocal_cv_rmse"].quantile(0.84)
        r["reciprocal_wins_vs_free_power"] = int(
            (grp["reciprocal_cv_rmse"] <= grp["power_law_cv_rmse"]).sum()
        )
        summ.append(r)
    summ = pd.DataFrame(summ)
    summ.to_csv(os.path.join(out, "model_comparison_summary.csv"), index=False)

    # ---- 3. rho-dependence of power law parameters (window n3-30)
    main_w = fits[fits.window == "n3-30"].sort_values("rho")
    x = main_w.rho.to_numpy()
    # collective model: ln n = a(rho) - alpha*ln Delta, alpha shared; a(rho)=ln(K) - alpha*ln(rho-rho0)?
    # Equivalent: n*Delta^alpha = K*(rho-rho0)^alpha. Test alpha_shared fit with free a per rho.
    sel = allsteps[(allsteps.n >= 3) & (allsteps.n <= 30)].copy()
    sel = sel[sel.rho.isin(x)]
    rho_ids = {r: i for i, r in enumerate(sorted(sel.rho.unique()))}
    X = np.zeros((len(sel), len(rho_ids) + 1))
    for j, r in enumerate(sel.rho):
        X[j, rho_ids[r]] = 1
    X[:, -1] = -np.log(sel.Delta.to_numpy())
    beta, res = lstsq(X, np.log(sel.n.to_numpy(float)))
    alpha_shared = beta[-1]
    a_rho = pd.DataFrame(dict(rho=sorted(rho_ids), lnA=beta[:-1]))
    a_rho["A_over_rho_minus1"] = np.exp(a_rho.lnA) / 1.0
    # A = n*Delta^alpha ; compare to (rho - rho0)^alpha scaling
    a_rho["ln_A"] = a_rho.lnA
    a_rho.to_csv(os.path.join(out, "shared_alpha_prefactor_vs_rho.csv"), index=False)
    # test A(rho) = K (rho-rho0)^alpha with alpha fixed vs free exponent p: lnA = lnK + p ln(rho - rho0)
    best = None
    for rho0 in np.linspace(0.0, 1.0, 101):
        if rho0 >= a_rho.rho.min():
            continue
        Xp = np.column_stack([np.ones(len(a_rho)), np.log(a_rho.rho - rho0)])
        b, r = lstsq(Xp, a_rho.lnA.to_numpy())
        s = r @ r
        if best is None or s < best[0]:
            best = (s, rho0, b)
    _, rho0_best, b_best = best
    prefactor = dict(alpha_shared=alpha_shared, shared_fit_rmse=float(np.sqrt(np.mean(res**2))),
                     rho0_best=rho0_best, lnK=b_best[0], exponent_p=b_best[1],
                     rmse_lnA=float(np.sqrt(best[0] / len(a_rho))))
    pd.DataFrame([prefactor]).to_csv(os.path.join(out, "collective_scaling_fit.csv"), index=False)

    # ---- 4. log-periodic test: residual of ln n vs ln Delta (shared power law), vs ln Delta
    # collapse: u = ln(Delta/(rho-rho0)) so that all rho overlay; residual r = ln n + alpha*u - const.
    sel = sel.copy()
    u = np.log(sel.Delta.to_numpy() / (sel.rho.to_numpy() - rho0_best))
    ln_n = np.log(sel.n.to_numpy(float))
    bb, rr = lstsq(np.column_stack([np.ones(len(u)), u]), ln_n)
    sel["u"], sel["resid"] = u, rr
    alpha_collapse = -bb[1]
    sel.to_csv(os.path.join(out, "collapsed_residuals.csv"), index=False)
    # periodogram of residual in ln n (n of the staircase): bin by ln n, average over rho
    bylnn = sel.groupby("n").resid.mean().reset_index()
    t = np.log(bylnn.n.to_numpy(float))
    r = bylnn.resid.to_numpy() - bylnn.resid.mean()
    periods = np.linspace(0.15, 2.5, 400)
    power = []
    for p in periods:
        c, s = np.cos(2 * np.pi * t / p), np.sin(2 * np.pi * t / p)
        A = np.column_stack([c, s])
        b, *_ = np.linalg.lstsq(A, r, rcond=None)
        power.append(1 - np.sum((r - A @ b) ** 2) / np.sum(r**2))
    power = np.array(power)
    best_p = periods[np.argmax(power)]
    pd.DataFrame(dict(period_in_ln_n=periods, variance_explained=power)).to_csv(
        os.path.join(out, "log_periodogram_residual_vs_ln_n.csv"), index=False)

    # ---- 5. link to boundary-line analysis: predicted n*Delta from piecewise line law
    lin_path = os.path.join(ds, "boundary_cartesian_line_analysis", "cartesian_line_fits.csv")
    link = {}
    if os.path.exists(lin_path):
        lf = pd.read_csv(lin_path)
        # compare survival-step Delta_n(rho) with line law g_n (rho - rho0_n)
        m = allsteps.merge(lf[["transition_number", "g", "c"]], left_on="n", right_on="transition_number")
        m["Delta_line"] = m.c + m.g * m.rho
        m = m[(m.n >= 4) & (m.n <= 51) & (m.Delta_line > 0.002) & (m.n != 35)]
        m["rel_err"] = (m.Delta - m.Delta_line) / m.Delta_line
        link = dict(median_rel_err=m.rel_err.median(), p16=m.rel_err.quantile(0.16), p84=m.rel_err.quantile(0.84),
                    frac_within_10pct=float((m.rel_err.abs() < 0.1).mean()), n_pairs=len(m))
        pd.DataFrame([link]).to_csv(os.path.join(out, "link_to_line_law.csv"), index=False)

    # ---- 5b. local exponent alpha_eff(n) in octave windows, and detrended log-periodicity with permutation test
    loc = []
    for lo in (2, 3, 4, 6, 8, 12, 16, 24):
        hi = 2 * lo
        al = []
        for rho, s in steps.items():
            if rho < 1.5:
                continue
            w = s[(s.n >= lo) & (s.n <= hi)]
            if len(w) >= 3:
                al.append(-np.polyfit(np.log(w.Delta), np.log(w.n.to_numpy(float)), 1)[0])
        if not al:
            continue
        loc.append(dict(n_lo=lo, n_hi=hi, n_rho=len(al), alpha_median=np.median(al),
                        alpha_p16=np.quantile(al, 0.16), alpha_p84=np.quantile(al, 0.84)))
    loc = pd.DataFrame(loc)
    loc.to_csv(os.path.join(out, "local_exponent_by_n_window.csv"), index=False)

    tn = np.log(bylnn.n.to_numpy(float))
    rn = bylnn.resid.to_numpy()
    base = np.polyval(np.polyfit(tn, rn, 4), tn)
    dr = rn - base

    def best_period(y):
        best = (0, 0)
        for p in periods:
            A = np.column_stack([np.cos(2 * np.pi * tn / p), np.sin(2 * np.pi * tn / p)])
            b, *_ = np.linalg.lstsq(A, y, rcond=None)
            v = 1 - np.sum((y - A @ b) ** 2) / np.sum(y**2)
            if v > best[0]:
                best = (v, p)
        return best

    v_obs, p_obs = best_period(dr)
    rng_ = np.random.default_rng(0)
    null = np.array([best_period(rng_.permutation(dr))[0] for _ in range(300)])
    perm = dict(detrended_best_period=p_obs, variance_explained=v_obs, ln_phi=np.log(PHI),
                perm_p_value=float((null >= v_obs).mean()), null_median=float(np.median(null)))
    pd.DataFrame([perm]).to_csv(os.path.join(out, "log_periodicity_permutation_test.csv"), index=False)

    # n_times_Delta ("alpha=1 collapse") sawtooth across n: mean over rho in [2,4] of n*Delta/(rho-rho0)
    sub = allsteps[(allsteps.rho >= 2.0) & (allsteps.n >= 3) & (allsteps.n <= 45)].copy()
    sub["q"] = sub.n * sub.Delta / (sub.rho - rho0_best)
    qn = sub.groupby("n").q.agg(["mean", "std"]).reset_index()
    qn.to_csv(os.path.join(out, "n_times_Delta_over_rho_minus_rho0_by_n.csv"), index=False)

    # n*Delta_n at fixed rho vs ln n: sawtooth if steps of g_k ~ 1/n_start
    sawt = allsteps[(allsteps.n >= 3) & (allsteps.n <= 51) & (allsteps.rho.isin([2.0, 3.0, 4.0]))].copy()
    sawt["n_times_Delta"] = sawt.n * sawt.Delta

    # ---- plots
    cm = plt.cm.plasma
    rhos = sorted(steps)
    sel_rho = [r for r in rhos if round(r * 20) % 4 == 0]
    fig, axs = plt.subplots(1, 3, figsize=(20, 6.5))
    for r in sel_rho:
        g = raw[raw.rho == r]
        col = cm((r - 1) / 3)
        for ax in axs:
            ax.step(g.Delta, g.N_gaps, where="post", color=col, lw=0.8, label=f"{r:.1f}")
    axs[0].set_title("N_gaps vs Delta (linear)")
    axs[1].set(xscale="log", title="semilog-x")
    axs[2].set(xscale="log", yscale="log", title="log-log")
    axs[0].legend(ncol=2, fontsize=7, title="rho")
    for ax in axs:
        ax.set_xlabel("Delta")
        ax.set_ylabel("N_gaps")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "N_gaps_vs_Delta_per_rho.png"), dpi=110)
    plt.close(fig)

    fig, axs = plt.subplots(1, 3, figsize=(20, 6.5))
    for r in sel_rho:
        s = steps[r]
        s = s[(s.n >= 2)]
        col = cm((r - 1) / 3)
        axs[0].semilogy(s.Delta, s.n, ".", ms=3, color=col)
        axs[1].loglog(s.Delta, s.n, ".", ms=3, color=col)
        w = s[(s.n >= 3) & (s.n <= 30)]
        if len(w) >= MIN_POINTS:
            res = fit_models(w.n.to_numpy(float), w.Delta.to_numpy())
            dd = np.geomspace(w.Delta.min(), w.Delta.max(), 40)
            axs[1].loglog(dd, np.exp(res["power_law"]["beta"][0] + res["power_law"]["beta"][1] * np.log(dd)), "-", lw=0.7, color=col)
            axs[1].loglog(dd, np.exp(res["reciprocal"]["beta"][0]) / dd, "--", lw=0.7, color=col)
            axs[0].semilogy(dd, np.exp(res["exponential"]["beta"][0] + res["exponential"]["beta"][1] * dd), "--", lw=0.7, color=col)
    axs[0].set(title="survival steps n(Delta): dashed = exponential fit (n 3-30)", xlabel="Delta", ylabel="n", xlim=(0, 0.35))
    axs[1].set(title="log-log with power-law fit (solid)", xlabel="Delta", ylabel="n")
    for r in sel_rho:
        cl = sel[sel.rho == r]
        axs[2].plot(cl.u, np.log(cl.n.to_numpy(float)), ".", ms=3, color=cm((r - 1) / 3))
    ul = np.linspace(sel.u.min(), sel.u.max(), 10)
    axs[2].plot(ul, bb[0] + bb[1] * ul, "k-")
    axs[2].set(title=f"collapse: ln n vs ln(Delta/(rho-{rho0_best:.2f})), alpha={alpha_collapse:.3f}", xlabel="u", ylabel="ln n")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "survival_steps_exp_vs_power_and_collapse.png"), dpi=110)
    plt.close(fig)

    # Focused comparison: per-rho reciprocal (fixed alpha=1) and free-exponent power fits.
    plot_rhos = [r for r in (1.5, 2.0, 2.5, 3.0, 3.5, 4.0) if r in steps]
    fig, axs = plt.subplots(2, 3, figsize=(17, 10), constrained_layout=True)
    reciprocal_rows = fits[fits.window == "n3-30"].set_index("rho")
    for ax, rho in zip(axs.flat, plot_rhos):
        w = steps[rho]
        w = w[(w.n >= 3) & (w.n <= 30)]
        n, d = w.n.to_numpy(float), w.Delta.to_numpy(float)
        ax.loglog(d, n, "ko", ms=3, label="observed survival steps")
        xx = np.geomspace(d.min(), d.max(), 100)
        row = reciprocal_rows.loc[rho]
        ax.loglog(xx, np.exp(row.power_lnA) * xx ** (-row.power_exponent_alpha),
                  "-", lw=1.5, label=f"free power: alpha={row.power_exponent_alpha:.3f}")
        ax.loglog(xx, np.exp(row.reciprocal_lnA) / xx, "--", lw=1.5,
                  label=f"fixed reciprocal: alpha=1")
        ax.set(title=f"rho={rho:.1f}", xlabel="Delta", ylabel="n")
        ax.legend(fontsize=8)
    fig.suptitle("Per-rho fit on n=3..30: n = A/Delta vs free power law")
    fig.savefig(os.path.join(out, "reciprocal_vs_free_power_by_rho.png"), dpi=140)
    plt.close(fig)

    fig, axs = plt.subplots(1, 2, figsize=(14, 5), constrained_layout=True)
    main_fits = fits[fits.window == "n3-30"].sort_values("rho")
    axs[0].plot(main_fits.rho, main_fits.power_exponent_alpha, "o-", ms=3, label="free alpha")
    axs[0].axhline(1, color="k", ls="--", label="reciprocal: alpha=1")
    axs[0].set(xlabel="rho", ylabel="power-law exponent alpha",
               title="Does each rho curve have exponent 1?")
    axs[0].legend()
    axs[1].plot(main_fits.rho, main_fits.reciprocal_cv_rmse, "o-", ms=3, label="fixed alpha=1")
    axs[1].plot(main_fits.rho, main_fits.power_law_cv_rmse, "o-", ms=3, label="free alpha")
    axs[1].set(xlabel="rho", ylabel="held-out RMSE of ln n",
               title="Reciprocal vs free power fit (n=3..30)")
    axs[1].legend()
    fig.savefig(os.path.join(out, "reciprocal_fit_diagnostics.png"), dpi=140)
    plt.close(fig)

    fig, axs = plt.subplots(2, 3, figsize=(20, 10))
    ax = axs[0, 0]
    for wname, grp in fits.groupby("window"):
        ax.plot(grp.rho, grp.power_exponent_alpha, "o-", ms=3, label=wname)
    ax.axhline(1, c="k", lw=0.5)
    ax.set(title="power-law exponent alpha(rho)", xlabel="rho"); ax.legend()
    ax = axs[0, 1]
    for m in model_names:
        ax.semilogy(main_w.rho, main_w[f"{m}_cv_rmse"], "o-", ms=3, label=m)
    ax.set(title="CV RMSE of ln n (n 3-30)", xlabel="rho"); ax.legend(fontsize=7)
    ax = axs[0, 2]
    ax.plot(main_w.rho, main_w.exp_rate, "o-", ms=3)
    ax.set(title="exponential rate g(rho) = -d ln n/dDelta (n 3-30)", xlabel="rho")
    ax = axs[1, 0]
    ax.plot(a_rho.rho, a_rho.lnA, "o-", ms=3, label="ln A(rho), shared alpha")
    ax.plot(a_rho.rho, prefactor["lnK"] + prefactor["exponent_p"] * np.log(a_rho.rho - rho0_best), "r--",
            label=f"lnK+p ln(rho-{rho0_best:.2f}), p={prefactor['exponent_p']:.2f}")
    ax.set(title=f"prefactor A(rho)=n*Delta^alpha, alpha={alpha_shared:.3f}", xlabel="rho"); ax.legend()
    ax = axs[1, 1]
    ax.plot(periods, power, "k-")
    ax.axvline(np.log(PHI), c="r", ls="--", label=f"ln phi = {np.log(PHI):.3f}")
    ax.axvline(np.log(1.6), c="g", ls=":", label="ln 1.6")
    ax.set(title=f"log-periodic test of collapse residual (best period {best_p:.3f})", xlabel="period in ln n",
           ylabel="variance explained"); ax.legend()
    ax = axs[1, 2]
    for r, grp in sawt.groupby("rho"):
        ax.plot(grp.n, grp.n_times_Delta, ".-", ms=3, label=f"rho={r:.1f}")
    ax.set(xscale="log", title="n*Delta_n at fixed rho (sawtooth?)", xlabel="n"); ax.legend()
    fig.tight_layout()
    fig.savefig(os.path.join(out, "fit_behaviour_summary.png"), dpi=110)
    plt.close(fig)

    pd.set_option("display.width", 250)
    qstat = sub.groupby("n").q.agg(lambda v: v.std() / v.mean())
    fig, axs = plt.subplots(1, 2, figsize=(17, 6))
    ax = axs[0]
    for r in (2.0, 2.5, 3.0, 3.5, 4.0):
        g = sub[sub.rho == r]
        ax.plot(g.n, g.q, ".-", ms=3, lw=0.6, label=f"rho={r}")
    for s0 in (4, 7, 9, 15, 22, 36):
        ax.axvline(s0, c="r", lw=0.6, ls="--")
    ax.set(xlabel="n", ylabel=f"n*Delta_n/(rho-{rho0_best:.2f})",
           title="rho-collapsed prefactor q(n): same sawtooth for every rho; red = slope-plateau starts"); ax.legend()
    ax = axs[1]
    ax.semilogy(qn.n, qstat.reindex(qn.n).to_numpy(), "ko-", ms=3)
    ax.set(xlabel="n", ylabel="std over rho / mean", title="residual rho-dependence of q(n) (rho in [2,4])")
    fig.tight_layout()
    fig.savefig(os.path.join(out, "rho_collapse_sawtooth_q_of_n.png"), dpi=110)
    plt.close(fig)
    pd.DataFrame(dict(n=qn.n, rel_spread_over_rho=qstat.reindex(qn.n).to_numpy())).to_csv(
        os.path.join(out, "rho_collapse_spread_by_n.csv"), index=False)
    print("median rel spread over rho", qstat.median())
    print(rng.iloc[::6].round(4).to_string())
    print(summ.round(4).T.to_string())
    print(fits[fits.window == "n3-30"][[
        "rho", "power_exponent_alpha", "power_law_cv_rmse", "reciprocal_cv_rmse",
        "reciprocal_lnA"
    ]].iloc[::4].round(4).to_string(index=False))
    print(prefactor)
    print("alpha_collapse", alpha_collapse, "best log period", best_p, "periodogram max", power.max())
    print(link)
    print(loc.round(4).to_string()); print(perm); print(qn.round(4).T.to_string())
    print(fits[fits.window == "n3-30"][["rho", "n_points", "cv_winner", "power_exponent_alpha", "exp_rate", "stretched_beta"]].iloc[::4].round(4).to_string())


if __name__ == "__main__":
    main()
