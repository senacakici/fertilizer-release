"""Rate laws. F is the fraction of the particles' total phosphorus found in the dialysate.

Single-curve models take (p, t); global models take (p, t, e) with e the acid phosphatase
activity in mU/mL and share one plateau F_inf across all activities.
Each registry entry is (function, starting points, bounds, parameter names).
"""
import numpy as np
from scipy.special import lambertw

from .data import R_VOL


# ---------------------------------------------------------------- single-curve models
def zero_order(p, t):
    return p[0] * t


def first_order(p, t):
    return p[0] * (1 - np.exp(-p[1] * t))


def higuchi(p, t):
    return p[0] * np.sqrt(t)


def weibull(p, t):
    return p[0] * (1 - np.exp(-(np.maximum(t, 0) / p[1]) ** p[2]))


def korsmeyer_peppas(p, t):
    return p[0] * np.power(np.maximum(t, 1e-12), p[1])


SINGLE = {
    "zero-order": (zero_order, [[0.01]], ([0], [np.inf]), ["k0 (1/h)"]),
    "first-order": (first_order, [[0.65, 0.05], [0.6, 0.5], [1.0, 0.01]], ([0, 0], [1, 10]), ["F_inf", "k1 (1/h)"]),
    "Higuchi": (higuchi, [[0.05]], ([0], [np.inf]), ["kH (1/h^0.5)"]),
    "Weibull": (weibull, [[0.65, 20, 1], [0.65, 50, 2], [0.9, 80, 1.5], [0.65, 5, 0.7]],
                ([0, 0.1, 0.1], [1, 1e4, 6]), ["F_inf", "tau (h)", "b"]),
    "Korsmeyer-Peppas": (korsmeyer_peppas, [[0.01, 0.8], [0.05, 0.5], [0.001, 1.5]],
                         ([0, 0.05], [10, 3]), ["k (1/h^n)", "n"]),
}
FULL_CURVE_MODELS = ["zero-order", "first-order", "Higuchi", "Weibull"]


# ---------------------------------------------------------------- global models
def g_rate_prop(p, t, e):
    """G1: first-order, rate constant proportional to enzyme activity."""
    finf, k = p
    return finf * (1 - np.exp(-k * e * t))


def g_michaelis_menten(p, t, e):
    """G2: dF/dt = V e (F_inf - F) / (Km + F_inf - F), integrated with the Lambert W function."""
    finf, v, km = p
    s = km * np.real(lambertw((finf / km) * np.exp((finf - v * e * t) / km)))
    return finf - s


def g_rate_power(p, t, e):
    """G3: first-order, rate constant proportional to e**alpha."""
    finf, k, alpha = p
    return finf * (1 - np.exp(-k * e ** alpha * t))


def g_saturating(p, t, e):
    """G4: first-order, rate constant kmax e / (K_E + e) (enzyme saturates accessible sites)."""
    finf, kmax, ke = p
    return finf * (1 - np.exp(-kmax * e / (ke + e) * t))


def two_step_curve(finf, a, kd, t):
    """Release x = finf (1 - exp(-a t)) followed by first-order transfer at kd into the outer reservoir.

    Analytic solution of y' = kd [(x - y) - R_VOL y]; returns the measured fraction (1 + R_VOL) y.
    The curve is symmetric in the two rates, so the same function also describes an enzyme-independent
    step that comes first (see g_two_pool with a0 = 0).
    """
    b = kd * (1 + R_VOL)
    b = np.where(np.abs(b - a) < 1e-9, a * (1 + 1e-6), b)
    y = kd * finf * ((1 - np.exp(-b * t)) / b - (np.exp(-a * t) - np.exp(-b * t)) / (b - a))
    return (1 + R_VOL) * y


def g_two_step(p, t, e):
    """G5: enzyme step (k e) in series with an enzyme-independent first-order step (k_d)."""
    finf, k, kd = p
    t = np.asarray(t, float); e = np.asarray(e, float)
    return two_step_curve(finf, k * e, kd, t)


def g_two_pool(p, t, e):
    """G6: accessible pool (fraction a0) cleaved at k e; the rest opens to it at k_open (enzyme-independent)."""
    finf, k, a0, ko = p
    t = np.asarray(t, float); e = np.asarray(e, float)
    c = k * e
    c = np.where(np.abs(c - ko) < 1e-9, ko * (1 + 1e-6), c)
    a_0, b_0 = a0 * finf, (1 - a0) * finf
    bt = b_0 * np.exp(-ko * t)
    at = a_0 * np.exp(-c * t) + b_0 * ko / (c - ko) * (np.exp(-ko * t) - np.exp(-c * t))
    return finf - at - bt


GLOBAL = {
    "G1 rate proportional to E": (g_rate_prop, [[0.65, 0.05], [0.65, 0.01]], ([0, 0], [1, 10]),
                                  ["F_inf", "k (mL/mU/h)"]),
    "G2 Michaelis-Menten": (g_michaelis_menten, [[0.65, 0.02, 0.1], [0.65, 0.05, 1.0], [0.65, 0.01, 0.01]],
                            ([0.3, 1e-5, 1e-4], [1, 10, 100]), ["F_inf", "V (mL/mU/h)", "Km (fraction)"]),
    "G3 rate proportional to E^alpha": (g_rate_power, [[0.65, 0.02, 0.5], [0.65, 0.05, 1.0]],
                                        ([0, 0, 0], [1, 10, 3]), ["F_inf", "k", "alpha"]),
    "G4 saturating enzyme": (g_saturating, [[0.65, 0.1, 1.0], [0.65, 0.5, 10], [0.65, 0.05, 0.1]],
                             ([0, 0, 1e-4], [1, 100, 1e3]), ["F_inf", "kmax (1/h)", "K_E (mU/mL)"]),
    "G5 two-step": (g_two_step, [[0.65, 0.02, 0.5], [0.65, 0.05, 0.1], [0.65, 0.02, 5]],
                    ([0, 0, 1e-3], [1, 10, 100]), ["F_inf", "k (mL/mU/h)", "k_d (1/h)"]),
    "G6 two-pool": (g_two_pool, [[0.65, 0.05, 0.5, 0.05], [0.65, 0.1, 0.3, 0.02], [0.65, 0.02, 0.7, 0.1]],
                    ([0, 0, 0, 1e-4], [1, 100, 1, 10]), ["F_inf", "k (mL/mU/h)", "a0", "k_open (1/h)"]),
}
SHORT = {"G1 rate proportional to E": "∝ E", "G2 Michaelis-Menten": "Michaelis-Menten",
         "G3 rate proportional to E^alpha": "∝ E^α", "G4 saturating enzyme": "saturating",
         "G5 two-step": "two-step", "G6 two-pool": "two-pool"}
