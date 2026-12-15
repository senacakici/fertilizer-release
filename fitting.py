"""Weighted nonlinear least squares, AICc and parameter uncertainty."""
import numpy as np
from scipy.optimize import least_squares


def fit(resid, starts, bounds, max_nfev=50000):
    """Least squares from several starting points; returns the result with the lowest cost."""
    best = None
    for x0 in starts:
        r = least_squares(resid, x0, bounds=bounds, x_scale="jac", max_nfev=max_nfev)
        if best is None or r.cost < best.cost:
            best = r
    return best


def aicc(wss, n, k):
    """AICc for least squares with unknown residual scale: K = k parameters + 1 variance."""
    K = k + 1
    aic = n * np.log(wss / n) + 2 * K
    return aic + (2 * K * (K + 1) / (n - K - 1) if n - K - 1 > 0 else np.nan)


def metrics(pred, y, s, k):
    """RMSE, MAE and R2 on unweighted residuals (in % of total P for RMSE and MAE); AICc on weighted ones."""
    res = y - pred
    n = len(y)
    wss = float(np.sum((res / s) ** 2))
    return dict(n=n, k=k, RMSE_pct=100 * np.sqrt(np.mean(res ** 2)), MAE_pct=100 * np.mean(np.abs(res)),
                R2=1 - np.sum(res ** 2) / np.sum((y - y.mean()) ** 2), WSS=wss, AICc=aicc(wss, n, k))


def standard_errors(r, n, k):
    """Asymptotic standard errors from the Jacobian of the weighted residuals."""
    J = r.jac
    s2 = 2 * r.cost / max(n - k, 1)
    try:
        return np.sqrt(np.diag(np.linalg.inv(J.T @ J) * s2))
    except np.linalg.LinAlgError:
        return np.full(k, np.nan)


def akaike_weights(aicc_values):
    a = np.asarray(aicc_values, float)
    d = a - np.nanmin(a)
    w = np.exp(-d / 2)
    return d, w / np.nansum(w)
