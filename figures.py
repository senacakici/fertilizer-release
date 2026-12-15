"""Figures of the report. Plain matplotlib; each function returns a Figure sized for a 7.2 in page width."""
import numpy as np
import matplotlib
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

from . import data as D
from .analysis import fit_global, global_arrays
from .models import GLOBAL, SINGLE, FULL_CURVE_MODELS

STYLE = {
    # DejaVu Sans ships with matplotlib, so the figures come out identical on any machine.
    "font.family": "sans-serif", "font.sans-serif": ["DejaVu Sans"], "mathtext.fontset": "dejavusans",
    "font.size": 9, "axes.titlesize": 9, "axes.labelsize": 9, "legend.fontsize": 7,
    "xtick.labelsize": 7, "ytick.labelsize": 7, "axes.spines.top": False, "axes.spines.right": False,
    "xtick.direction": "out", "ytick.direction": "out", "legend.frameon": False,
    "axes.titlelocation": "left", "axes.titleweight": "normal", "savefig.dpi": 400,
    "savefig.bbox": "tight", "pdf.fonttype": 42, "ps.fonttype": 42, "axes.linewidth": 0.8,
}
COL = {0.0: "#8C8C8C", 0.1: "#9ECAE1", 1.0: "#4292C6", 10.0: "#08306B"}     # sequential blue ramp
EDGE = {0.0: "#8C8C8C", 0.1: "#08306B", 1.0: "#4292C6", 10.0: "#08306B"}
TXT = {0.0: "#6B6B6B", 0.1: "#08306B", 1.0: "#2171B5", 10.0: "#08306B"}
LINE = {0.1: "#6BAED6", 1.0: "#4292C6", 10.0: "#08306B"}
MK = {0.0: "o", 0.1: "s", 1.0: "^", 10.0: "D"}
GREY = "#6B6B6B"


def apply_style():
    matplotlib.rcParams.update(STYLE)


def panel_letter(ax, letter):
    ax.text(-0.18, 1.02, letter, transform=ax.transAxes, fontsize=10, fontweight="bold", va="bottom", ha="left")


def _points(ax, d, e, ms=4):
    s = d[d.enzyme_mU_per_mL == e].sort_values("time_h")
    ax.errorbar(s.time_h, 100 * s.F, yerr=100 * s.P_uM_sd / D.C100_EQ, fmt=MK[e], color=COL[e], mec=EDGE[e],
                ms=ms, mew=0.6, capsize=1.5, elinewidth=0.7, zorder=3)


def fig1_release_data(d, ts, slope):
    """(a) measured release at four activities; (b) time to half plateau versus activity."""
    apply_style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(width_ratios=[1.35, 1], wspace=0.6))
    for e in D.ENZYME_LEVELS:
        s = d[d.enzyme_mU_per_mL == e].sort_values("time_h")
        a.errorbar(s.time_h, s.P_uM_mean, yerr=s.P_uM_sd, color=COL[e], marker=MK[e], ms=4, lw=1.1, capsize=1.5,
                   elinewidth=0.7, mec=EDGE[e], mew=0.6, zorder=3)
    a.axhline(0, color="#BDBDBD", lw=0.6, zorder=1)
    a.set_xlabel("Time (h)"); a.set_ylabel("Phosphate in dialysate (µM)")
    a.set_xlim(-3, 112); a.set_ylim(-1.8, 16.5); a.set_xticks([0, 24, 48, 72])
    sec = a.secondary_yaxis("right", functions=(lambda c: c / D.C100_EQ * 100, lambda p: p * D.C100_EQ / 100))
    sec.set_ylabel("% of total P")
    last = {e: d[(d.enzyme_mU_per_mL == e) & (d.time_h == 80)].P_uM_mean.item() for e in D.ENZYME_LEVELS}
    ypos = {0.0: last[0.0] + 0.9, 0.1: last[0.1], 1.0: last[1.0] - 1.1, 10.0: last[10.0] + 0.9}
    for e in D.ENZYME_LEVELS:
        a.text(84, ypos[e], f"{e:g} mU/mL", color=TXT[e], fontsize=7, va="center")
    a.set_title("Enzyme sets both speed and curve shape")
    panel_letter(a, "a")

    x, y = ts.enzyme_mU_per_mL.values, ts.t_half_plateau_h.values
    for xi, yi, lo, hi in zip(x, y, ts.bracket_lo_h.values, ts.bracket_hi_h.values):
        b.errorbar([xi], [yi], yerr=[[yi - lo], [hi - yi]], fmt=MK[xi], color=COL[xi], mec=EDGE[xi], ms=5,
                   capsize=2, elinewidth=0.8, zorder=3)
    xx = np.logspace(np.log10(0.06), np.log10(16), 50)
    y1 = ts.loc[ts.enzyme_mU_per_mL == 1.0, "t_half_plateau_h"].item()
    c1 = ts.loc[ts.enzyme_mU_per_mL == 1.0, "t_half_capacity_h"].item()
    b.plot(xx, y1 / xx, color=GREY, lw=0.8, zorder=1)
    b.plot(xx, c1 / xx, color=GREY, lw=0.8, ls="--", zorder=1)
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xticks([0.1, 1, 10]); b.set_xticklabels(["0.1", "1", "10"])
    b.set_yticks([0.1, 1, 10, 100]); b.set_yticklabels(["0.1", "1", "10", "100"])
    b.set_ylim(0.03, 500); b.set_xlim(0.06, 16)
    b.set_xlabel("Acid phosphatase activity (mU/mL)"); b.set_ylabel("Time to half plateau (h)")
    b.text(1.5, 200, f"observed slope {slope:.2f}".replace("-", "−"), fontsize=7, color="#08306B")
    b.legend([Line2D([], [], color=GREY, lw=0.8), Line2D([], [], color=GREY, lw=0.8, ls="--")],
             ["rate ∝ activity", "Vmax limit"], loc="lower left", fontsize=7, handlelength=1.6, borderaxespad=0.2)
    b.set_title("Release scales sub-linearly")
    panel_letter(b, "b")
    return fig


def fig2_kinetic_models(d, cls, fits, gfits, sens):
    """(a) best single-curve and global fits; (b) single-curve ΔAICc; (c) global ΔAICc under three
    settings; (d) prediction of 0.1 mU/mL from models calibrated on 1 and 10 mU/mL."""
    apply_style()
    best = {e: cls[(cls.enzyme == e) & cls.model.isin(FULL_CURVE_MODELS)].sort_values("AICc").model.iloc[0]
            for e in D.ACTIVE_LEVELS}
    fig, axs = plt.subplots(2, 2, figsize=(7.2, 5.8), gridspec_kw=dict(hspace=0.75, wspace=0.55))
    a, b, c, dd = axs.ravel()
    tf = np.linspace(0, 80, 400)
    g5 = GLOBAL["G5 two-step"][0]
    for e in D.ACTIVE_LEVELS:
        _points(a, d, e)
        a.plot(tf, 100 * SINGLE[best[e]][0](fits[(e, best[e])]["p"], tf), color=LINE[e], lw=1.2, zorder=2)
        a.plot(tf, 100 * g5(gfits["G5 two-step"]["p"], tf, np.full_like(tf, e)), color=LINE[e], lw=0.9, ls="--", zorder=2)
    a.set_xlim(-3, 112); a.set_ylim(-6, 98); a.set_xticks([0, 24, 48, 72]); a.set_yticks([0, 20, 40, 60])
    a.set_xlabel("Time (h)"); a.set_ylabel("P released (% of total)")
    for e, yy in [(10.0, 73), (1.0, 62), (0.1, 51)]:
        a.text(84, yy, f"{e:g} mU/mL", color=TXT[e], fontsize=7, va="center")
    a.legend([Line2D([], [], color=GREY, lw=1.2), Line2D([], [], color=GREY, lw=0.9, ls="--")],
             ["best single-curve fit", "best global fit"], loc="upper left", fontsize=7, handlelength=1.8,
             borderaxespad=0.1, ncol=2, columnspacing=0.8)
    a.set_title("Shape shifts from sigmoidal to first-order"); panel_letter(a, "a")

    order = ["zero-order", "first-order", "Higuchi", "Weibull"]
    for j, e in enumerate(D.ACTIVE_LEVELS):
        s = cls[(cls.enzyme == e) & cls.model.isin(order)].set_index("model").loc[order]
        b.plot(np.arange(4) + (j - 1) * 0.18, s.dAICc, MK[e], color=COL[e], mec=EDGE[e], ms=5, ls="none",
               label=f"{e:g} mU/mL")
    b.axhline(2, color="#BDBDBD", lw=0.6, ls=":")
    b.set_xticks(range(4)); b.set_xticklabels(["zero", "first", "Higuchi", "Weibull"])
    b.set_ylabel("ΔAICc (per curve, n = 9)"); b.set_ylim(-1.5, 36); b.margins(x=0.08)
    b.legend(loc="upper right", fontsize=7, handletextpad=0.2, borderaxespad=0.1)
    b.text(0.02, 0.97, "↓ lower = better", transform=b.transAxes, fontsize=8, color=GREY, va="top")
    b.set_title("Higuchi fails at every activity"); panel_letter(b, "b")

    gm = ["G1 rate proportional to E", "G3 rate proportional to E^alpha", "G4 saturating enzyme", "G5 two-step"]
    setmk = {"all points, weighted": ("o", "#08306B"), "without 1 h, weighted": ("v", "#4292C6"),
             "all points, unweighted": ("x", GREY)}
    for j, (lab, ds) in enumerate(sens.groupby("setting", sort=False)):
        ds = ds.set_index("model").loc[gm]
        c.plot(np.arange(4) + (j - 1) * 0.18, ds.AICc - ds.AICc.min(), setmk[lab][0], color=setmk[lab][1], ms=5,
               ls="none", label=lab)
    c.axhline(2, color="#BDBDBD", lw=0.6, ls=":")
    c.set_xticks(range(4)); c.set_xticklabels([r"$\propto E$", r"$\propto E^{\alpha}$", "saturating", "two-step"])
    c.set_ylabel("ΔAICc (global, n = 27)"); c.set_ylim(-3, 56); c.margins(x=0.08)
    c.legend(loc="upper right", fontsize=7, handletextpad=0.2, borderaxespad=0.1)
    c.set_title("Rate ∝ enzyme is rejected"); panel_letter(c, "c")

    _points(dd, d, 0.1)
    t, e, y, s = global_arrays(d)
    tr = e != 0.1
    for name, cc, ls, lb in [("G3 rate proportional to E^alpha", "#2171B5", "-", r"$\propto E^{\alpha}$"),
                             ("G4 saturating enzyme", GREY, ":", "saturating"),
                             ("G5 two-step", "#08306B", "--", "two-step")]:
        r = fit_global(name, t[tr], e[tr], y[tr], s[tr])
        dd.plot(tf, 100 * GLOBAL[name][0](r.x, tf, np.full_like(tf, 0.1)), color=cc, ls=ls, lw=1.1, label=lb)
    dd.axhline(0, color="#BDBDBD", lw=0.6, zorder=1)
    dd.set_xlim(-3, 88); dd.set_ylim(-6, 66); dd.set_xticks([0, 24, 48, 72])
    dd.set_xlabel("Time (h)"); dd.set_ylabel("P released (% of total)")
    dd.legend(loc="upper left", fontsize=7, handlelength=1.8, borderaxespad=0.1,
              title="calibrated on 1 and 10 mU/mL", title_fontsize=7, alignment="left")
    dd.set_title("Prediction of 0.1 mU/mL is model-dependent"); panel_letter(dd, "d")
    return fig


def figS1_residuals(d, cls, fits, gfits):
    """Residuals (observed − fitted) of the best single-curve model and of the two-step global model."""
    apply_style()
    best = {e: cls[(cls.enzyme == e) & cls.model.isin(FULL_CURVE_MODELS)].sort_values("AICc").model.iloc[0]
            for e in D.ACTIVE_LEVELS}
    fig, axs = plt.subplots(1, 3, figsize=(7.2, 2.4), sharey=True, gridspec_kw=dict(wspace=0.08))
    g5 = GLOBAL["G5 two-step"][0]
    for ax, e, letter in zip(axs, D.ACTIVE_LEVELS, "abc"):
        s = d[d.enzyme_mU_per_mL == e].sort_values("time_h")
        t = s.time_h.values
        r1 = 100 * (s.F.values - SINGLE[best[e]][0](fits[(e, best[e])]["p"], t))
        r2 = 100 * (s.F.values - g5(gfits["G5 two-step"]["p"], t, np.full_like(t, e)))
        ax.axhspan(-100 * s.sigF.values.mean(), 100 * s.sigF.values.mean(), color="#EEEEEE", zorder=0)
        ax.axhline(0, color="#BDBDBD", lw=0.6)
        ax.plot(t - 1, r1, MK[e], color=COL[e], mec=EDGE[e], ms=4, ls="none", label=f"best single ({best[e]})")
        ax.plot(t + 1, r2, MK[e], mfc="white", mec=EDGE[e], ms=4, ls="none", label="two-step global")
        ax.set_xticks([0, 24, 48, 72]); ax.set_xlim(-5, 85); ax.set_ylim(-22, 22)
        ax.set_xlabel("Time (h)")
        ax.set_title(f"{e:g} mU/mL")
        ax.legend(loc="lower left", fontsize=7, handletextpad=0.2, borderaxespad=0.1)
        panel_letter(ax, letter)
    axs[0].set_ylabel("Residual (% of total P)")
    return fig


def fig_summary(d, gfits, ts, curves):
    """Compact two-panel figure for the one-page summary."""
    apply_style()
    fig, (a, b) = plt.subplots(1, 2, figsize=(7.0, 2.35), gridspec_kw=dict(width_ratios=[1.25, 1], wspace=0.5))
    tf = np.linspace(0, 80, 400)
    g5 = GLOBAL["G5 two-step"][0]
    for e in D.ACTIVE_LEVELS:
        _points(a, d, e, ms=3.5)
        a.plot(tf, 100 * g5(gfits["G5 two-step"]["p"], tf, np.full_like(tf, e)), color=LINE[e], lw=1.0, zorder=2)
    a.set_xlim(-3, 108); a.set_ylim(-6, 80); a.set_xticks([0, 24, 48, 72])
    a.set_xlabel("Time (h)"); a.set_ylabel("P released (% of total)")
    for e, yy in [(10.0, 72), (1.0, 62), (0.1, 50)]:
        a.text(83, yy, f"{e:g} mU/mL", color=TXT[e], fontsize=7, va="center")
    a.set_title("Data and two-step global fit"); panel_letter(a, "a")
    for xi, yi, lo, hi in zip(ts.enzyme_mU_per_mL, ts.t_half_plateau_h, ts.bracket_lo_h, ts.bracket_hi_h):
        b.errorbar([xi], [yi], yerr=[[yi - lo], [hi - yi]], fmt=MK[xi], color=COL[xi], mec=EDGE[xi], ms=4.5,
                   capsize=2, elinewidth=0.8, zorder=3)
    b.plot(curves.E, curves.G5, color="#08306B", lw=1.0, ls="--", label="two-step model")
    b.plot(curves.E, curves.G3, color="#2171B5", lw=1.0, label=r"$\propto E^{\alpha}$ model")
    xx = np.logspace(-1, 1, 20)
    y1 = ts.loc[ts.enzyme_mU_per_mL == 1.0, "t_half_plateau_h"].item()
    b.plot(xx, y1 / xx, color=GREY, lw=0.8, ls=":", label="rate ∝ activity")
    b.set_xscale("log"); b.set_yscale("log")
    b.set_xticks([0.1, 1, 10]); b.set_xticklabels(["0.1", "1", "10"])
    b.set_yticks([1, 10, 100]); b.set_yticklabels(["1", "10", "100"]); b.set_ylim(1.5, 400); b.set_xlim(0.08, 12.5)
    b.set_xlabel("Acid phosphatase (mU/mL)"); b.set_ylabel("Time to half plateau (h)")
    b.legend(loc="upper right", fontsize=7, handlelength=1.6, borderaxespad=0.1)
    b.set_title("100× enzyme, ~12× faster"); panel_letter(b, "b")
    return fig
