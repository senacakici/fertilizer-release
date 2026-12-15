"""Every result table of the project. Each function takes the tidy release table with fit columns
(see data.add_fit_columns) and returns pandas DataFrames."""
import numpy as np
import pandas as pd
from scipy.integrate import solve_ivp
from scipy.optimize import brentq, least_squares

from . import data as D
from .fitting import akaike_weights, fit, metrics, standard_errors
from .models import FULL_CURVE_MODELS, GLOBAL, SINGLE, g_michaelis_menten, g_two_step


# ---------------------------------------------------------------- Stage 2: model-free descriptors
def plateau(d):
    """Mean of the 48-80 h points at 1 and 10 mU/mL (uM) and their mean."""
    p = {e: d[(d.enzyme_mU_per_mL == e) & (d.time_h >= 48)].P_uM_mean.mean() for e in (1.0, 10.0)}
    return p, float(np.mean(list(p.values())))


def model_free_timescales(d):
    """Time to half of the shared plateau (linear interpolation) and the pNPP-based enzyme-capacity time."""
    _, p_shared = plateau(d)
    target = 0.5 * p_shared
    rows = []
    for e in D.ACTIVE_LEVELS:
        s = d[d.enzyme_mU_per_mL == e].sort_values("time_h")
        t, c = s.time_h.values, s.P_uM_mean.values
        i = np.where((c[:-1] < target) & (c[1:] >= target))[0][-1]
        th = t[i] + (target - c[i]) * (t[i + 1] - t[i]) / (c[i + 1] - c[i])
        vmax = e * 1e-3 * D.CASSETTE_ML * 60                 # umol/h: 1 U = 1 umol pNPP per min
        tcap = 0.5 * p_shared * (D.V_IN + D.V_OUT) / vmax
        rows.append(dict(enzyme_mU_per_mL=e, t_half_plateau_h=th, bracket_lo_h=t[i], bracket_hi_h=t[i + 1],
                         vmax_pNPP_equiv_umol_per_h=vmax, t_half_capacity_h=tcap, observed_over_capacity=th / tcap))
    ts = pd.DataFrame(rows)
    slope = float(np.polyfit(np.log10(ts.enzyme_mU_per_mL), np.log10(ts.t_half_plateau_h), 1)[0])
    return ts, slope


# ---------------------------------------------------------------- Stage 4: single curves
def single_curve_fits(d):
    rows, fits = [], {}
    for e in D.ACTIVE_LEVELS:
        c = d[d.enzyme_mU_per_mL == e].sort_values("time_h")
        for name, (fun, starts, bnds, pn) in SINGLE.items():
            cc = c[(c.time_h > 0) & (c.F > 0) & (c.F <= 0.60)] if name == "Korsmeyer-Peppas" else c
            t, y, s = cc.time_h.values, cc.F.values, cc.sigF.values
            k = len(pn)
            if len(t) < k + 1:
                rows.append(dict(enzyme=e, model=name, n=len(t), note="too few points (F<=0.6)"))
                continue
            r = fit(lambda p: (fun(p, t) - y) / s, starts, bnds, max_nfev=20000)
            m = metrics(fun(r.x, t), y, s, k)
            se = standard_errors(r, len(t), k)
            fits[(e, name)] = dict(p=r.x, se=se)
            row = dict(enzyme=e, model=name, **m, note="")
            for i, (pp, v, sv) in enumerate(zip(pn, r.x, se)):
                row[f"p{i + 1}"] = f"{pp} = {v:.4g} ± {sv:.2g}"
                row[f"par{i + 1}_value"] = v
                row[f"par{i + 1}_se"] = sv
            rows.append(row)
    cls = pd.DataFrame(rows)
    cls["dAICc"] = np.nan
    cls["Akaike_w"] = np.nan
    for e in D.ACTIVE_LEVELS:
        m = (cls.enzyme == e) & cls.model.isin(FULL_CURVE_MODELS) & cls.AICc.notna()
        dA, w = akaike_weights(cls.loc[m, "AICc"])
        cls.loc[m, "dAICc"] = dA
        cls.loc[m, "Akaike_w"] = w
    return cls, fits


def best_single_model(cls):
    full = cls[cls.model.isin(FULL_CURVE_MODELS)]
    return {e: full[full.enzyme == e].sort_values("AICc").model.iloc[0] for e in D.ACTIVE_LEVELS}


def derived_metrics(d, cls, fits):
    """Release at 4 h, peak rate, and t50 (50 % of total P) from data and from the best single-curve model."""
    best = best_single_model(cls)
    tt = np.linspace(0, 200, 20001)
    rows = []
    for e in D.ACTIVE_LEVELS:
        c = d[d.enzyme_mU_per_mL == e].sort_values("time_h")
        t, f = c.time_h.values, c.F.values
        fun = SINGLE[best[e]][0]
        p = fits[(e, best[e])]["p"]
        F = fun(p, tt)
        rate = np.gradient(F, tt)
        in80 = tt <= 80
        j = np.where((f[:-1] < 0.5) & (f[1:] >= 0.5))[0]
        t50_data = t[j[0]] + (0.5 - f[j[0]]) * (t[j[0] + 1] - t[j[0]]) / (f[j[0] + 1] - f[j[0]]) if len(j) else np.nan
        t50_model = tt[np.argmax(F >= 0.5)] if F.max() >= 0.5 else np.nan
        r4 = c[c.time_h == 4].iloc[0]
        rows.append(dict(enzyme_mU_per_mL=e, best_single_curve_model=best[e],
                         F4h_obs_pct=100 * r4.F, F4h_sd_pct=100 * r4.P_uM_sd / D.C100_EQ,
                         F4h_model_pct=100 * fun(p, np.array([4.0]))[0],
                         max_rate_pct_per_h=100 * rate[in80].max(), t_max_rate_h=tt[in80][np.argmax(rate[in80])],
                         t50_totalP_data_h=t50_data, t50_totalP_model_h=t50_model,
                         t50_model_extrapolated=bool(t50_model > 80) if not np.isnan(t50_model) else None))
    return pd.DataFrame(rows)


# ---------------------------------------------------------------- Stage 4: global models
def global_arrays(d):
    g = d[d.enzyme_mU_per_mL > 0].sort_values(["enzyme_mU_per_mL", "time_h"])
    return g.time_h.values, g.enzyme_mU_per_mL.values, g.F.values, g.sigF.values


def fit_global(name, t, e, y, s):
    fun, starts, bnds, pn = GLOBAL[name]
    return fit(lambda p: (fun(p, t, e) - y) / s, starts, bnds)


def global_fits(d):
    t, e, y, s = global_arrays(d)
    rows, gfits = [], {}
    for name, (fun, starts, bnds, pn) in GLOBAL.items():
        r = fit_global(name, t, e, y, s)
        k = len(pn)
        m = metrics(fun(r.x, t, e), y, s, k)
        se = standard_errors(r, len(t), k)
        gfits[name] = dict(p=r.x, se=se)
        row = dict(model=name, **m)
        res = y - fun(r.x, t, e)
        for lev in D.ACTIVE_LEVELS:
            row[f"RMSE_{lev:g}"] = 100 * np.sqrt(np.mean(res[e == lev] ** 2))
        for i, (pp, v, sv) in enumerate(zip(pn, r.x, se)):
            row[f"p{i + 1}"] = f"{pp} = {v:.4g} ± {sv:.2g}"
            row[f"par{i + 1}_value"] = v
            row[f"par{i + 1}_se"] = sv
        rows.append(row)
    glob = pd.DataFrame(rows)
    glob["dAICc"], glob["Akaike_w"] = akaike_weights(glob.AICc)
    return glob, gfits


# ---------------------------------------------------------------- Stage 5: validation
LOLO_MODELS = ["G3 rate proportional to E^alpha", "G4 saturating enzyme", "G5 two-step"]


def leave_one_level_out(d):
    t, e, y, s = global_arrays(d)
    rows = []
    for name in LOLO_MODELS:
        fun = GLOBAL[name][0]
        for held in D.ACTIVE_LEVELS:
            tr = e != held
            r = fit_global(name, t[tr], e[tr], y[tr], s[tr])
            pred = fun(r.x, t[~tr], e[~tr])
            res = y[~tr] - pred
            rows.append(dict(model=name, held_out=held, RMSE_pred_pct=100 * np.sqrt(np.mean(res ** 2)),
                             MAE_pred_pct=100 * np.mean(np.abs(res)), F80_obs=y[~tr][-1], F80_pred=pred[-1],
                             params=str(np.round(r.x, 4).tolist())))
    return pd.DataFrame(rows)


def membrane_bound(d):
    """Lowest membrane transfer rate compatible with the 10 mU/mL, 4 h point even if release were instantaneous."""
    _, p_shared = plateau(d)
    f_inf = p_shared / D.C100_EQ
    r = d[(d.enzyme_mU_per_mL == 10) & (d.time_h == 4)].iloc[0]
    rows = []
    for label, conc in [("mean", r.P_uM_mean), ("mean - 1 SD", r.P_uM_mean - r.P_uM_sd)]:
        f4 = conc / D.C100_EQ
        kd = -np.log(1 - f4 / f_inf) / (4 * (1 + D.R_VOL))
        rows.append(dict(basis=label, F_4h=f4, fraction_of_plateau=f4 / f_inf, kd_min_per_h=kd,
                         half_time_max_h=np.log(2) / (kd * (1 + D.R_VOL))))
    return pd.DataFrame(rows)


def two_pool_profile(d, a0_values=(0, 0.1, 0.2, 0.3, 0.4, 0.5)):
    from .models import g_two_pool
    t, e, y, s = global_arrays(d)
    rows = []
    for a0 in a0_values:
        f = lambda p, tt, ee: g_two_pool([p[0], p[1], a0, p[2]], tt, ee)
        r = fit(lambda p: (f(p, t, e) - y) / s, [[0.65, 0.1, 0.05], [0.65, 0.5, 0.02], [0.65, 0.05, 0.1]],
                ([0, 0, 1e-4], [1, 100, 10]))
        res = y - f(r.x, t, e)
        rows.append(dict(a0=a0, WSS=2 * r.cost, RMSE_10=100 * np.sqrt(np.mean(res[e == 10] ** 2)),
                         RMSE_01=100 * np.sqrt(np.mean(res[e == 0.1] ** 2)), F_inf=r.x[0], k=r.x[1], k_open=r.x[2]))
    prof = pd.DataFrame(rows)
    prof["dAICc_vs_a0_0"] = len(t) * np.log(prof.WSS / prof.WSS.iloc[0])
    return prof


SENS_MODELS = ["G1 rate proportional to E", "G3 rate proportional to E^alpha", "G4 saturating enzyme", "G5 two-step"]


def sensitivity(d):
    t, e, y, s = global_arrays(d)
    rows = []
    for label, mask, weighted in [("all points, weighted", np.ones_like(t, bool), True),
                                  ("without 1 h, weighted", t != 1, True),
                                  ("all points, unweighted", np.ones_like(t, bool), False)]:
        for name in SENS_MODELS:
            fun, _, _, pn = GLOBAL[name]
            ss = s[mask] if weighted else np.full(mask.sum(), s.mean())
            r = fit_global(name, t[mask], e[mask], y[mask], ss)
            m = metrics(fun(r.x, t[mask], e[mask]), y[mask], ss, len(pn))
            rows.append(dict(setting=label, model=name, AICc=m["AICc"], RMSE_pct=m["RMSE_pct"],
                             params=str(np.round(r.x, 4).tolist())))
    sens = pd.DataFrame(rows)
    sens["dAICc"] = sens.groupby("setting").AICc.transform(lambda a: a - a.min())
    return sens


def bootstrap(d, gfits, models=("G3 rate proportional to E^alpha", "G5 two-step"), B=1000, seed=20261214):
    """Parametric bootstrap: simulate data from the fitted model with the measurement SDs, refit B times."""
    t, e, y, s = global_arrays(d)
    rng = np.random.default_rng(seed)
    out = []
    for name in models:
        fun, _, bnds, pn = GLOBAL[name]
        p0 = gfits[name]["p"]
        base = fun(p0, t, e)
        P = []
        for _ in range(B):
            yb = base + rng.normal(0, s)
            P.append(least_squares(lambda p: (fun(p, t, e) - yb) / s, p0, bounds=bnds, x_scale="jac",
                                   max_nfev=20000).x)
        lo, hi = np.percentile(np.array(P), [2.5, 97.5], axis=0)
        out.append(pd.DataFrame(dict(model=name, param=pn, estimate=p0, ci95_lo=lo, ci95_hi=hi)))
    return pd.concat(out, ignore_index=True)


# ---------------------------------------------------------------- inverse problem
def t_half_model(name, p, E):
    fun = GLOBAL[name][0]
    f = lambda tt: fun(p, np.array([tt]), np.array([E]))[0] - 0.5 * p[0]
    return brentq(f, 1e-3, 5000)


def inverse_targets(ts, gfits, targets=(6, 12, 24, 48)):
    """Activity needed for a target time to half plateau, within the tested range 0.1-10 mU/mL only."""
    sl, ic = np.polyfit(np.log10(ts.enzyme_mU_per_mL), np.log10(ts.t_half_plateau_h), 1)
    grid = np.logspace(-1, 1, 201)
    curves = pd.DataFrame({"E": grid, "model_free": 10 ** (ic + sl * np.log10(grid)),
                           "G3": [t_half_model("G3 rate proportional to E^alpha", gfits["G3 rate proportional to E^alpha"]["p"], E) for E in grid],
                           "G5": [t_half_model("G5 two-step", gfits["G5 two-step"]["p"], E) for E in grid]})
    rows = []
    for target in targets:
        row = dict(target_t_half_plateau_h=target)
        for col in ["model_free", "G3", "G5"]:
            yv = curves[col].values
            row[col] = float(np.interp(-target, -yv, grid)) if yv.min() <= target <= yv.max() else np.nan
        rows.append(row)
    return curves, pd.DataFrame(rows)


# ---------------------------------------------------------------- numerical cross-checks
def ode_checks(gfits):
    """Compare the analytic solutions of G2 and G5 with direct numerical integration (solve_ivp)."""
    tt = np.linspace(0, 80, 161)
    rows = []
    finf, k, kd = gfits["G5 two-step"]["p"]
    for E in D.ACTIVE_LEVELS:
        a = k * E

        def rhs(_, z):
            x, yv = z
            return [a * (finf - x), kd * ((x - yv) - D.R_VOL * yv)]
        sol = solve_ivp(rhs, (0, 80), [0, 0], t_eval=tt, rtol=1e-10, atol=1e-12)
        num = (1 + D.R_VOL) * sol.y[1]
        ana = g_two_step([finf, k, kd], tt, np.full_like(tt, E))
        rows.append(dict(model="G5 two-step", enzyme=E, max_abs_diff=float(np.max(np.abs(num - ana)))))
    finf, v, km = 0.6, 0.05, 0.05      # a test point with real curvature (the fitted Km sits at its bound)
    for E in D.ACTIVE_LEVELS:
        sol = solve_ivp(lambda _, x: [v * E * (finf - x[0]) / (km + finf - x[0])], (0, 80), [0], t_eval=tt,
                        rtol=1e-10, atol=1e-12)
        ana = g_michaelis_menten([finf, v, km], tt, np.full_like(tt, E))
        rows.append(dict(model="G2 Michaelis-Menten (test parameters)", enzyme=E,
                         max_abs_diff=float(np.max(np.abs(sol.y[0] - ana)))))
    return pd.DataFrame(rows)
