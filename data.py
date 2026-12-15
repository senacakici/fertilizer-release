"""Constants of the release experiment and readers for the Zenodo workbooks.

All constants are taken from the Experimental Section of Boarino et al. (2026):
30 mg freeze-dried powder = 6 mg nanoparticles + 24 mg sucrose, P content 11.13 wt % (ICP-MS),
29 mL MES buffer + 1 mL enzyme solution inside a 30 mL Slide-A-Lyzer 10 kDa cassette,
cassette immersed in 1 L MES buffer, phosphate measured outside the cassette (malachite green).
"""
from pathlib import Path

import numpy as np
import pandas as pd

M_NP_MG = 6.0            # mg nanoparticles in the cassette
W_P = 0.1113             # P mass fraction (ICP-MS)
M_P = 30.974             # g/mol
V_IN, V_OUT = 0.030, 1.000   # L, cassette and outer reservoir
R_VOL = V_IN / V_OUT

N_P_UMOL = M_NP_MG * W_P / M_P * 1000          # total P in the cassette, umol (21.56)
C100_EQ = N_P_UMOL / (V_IN + V_OUT)            # uM in the dialysate if 100 % were free and equilibrated (20.93)
C100_1L = N_P_UMOL / V_OUT                     # uM on a 1 L basis (21.56)

ENZYME_LEVELS = [0.0, 0.1, 1.0, 10.0]          # mU/mL in the cassette
ACTIVE_LEVELS = [0.1, 1.0, 10.0]
CASSETTE_ML = 30.0                             # mL, volume that holds the enzyme

RELEASE_FILE = ("Figure 4_P release", "Figure 4B_P release.xlsx")


def load_release(zenodo: Path) -> pd.DataFrame:
    """Measured means and SDs of Figure 4B (columns A-I). The 1000-point curves in columns K-O are not used."""
    raw = pd.read_excel(Path(zenodo).joinpath(*RELEASE_FILE), header=None)
    meas = raw.iloc[1:10, 0:9].astype(float)
    meas.columns = ["t_h", "0", "sd0", "0.1", "sd0.1", "1", "sd1", "10", "sd10"]
    rows = [dict(enzyme_mU_per_mL=float(e), time_h=r.t_h, P_uM_mean=r[e], P_uM_sd=r["sd" + e])
            for e in ["0", "0.1", "1", "10"] for _, r in meas.iterrows()]
    tidy = pd.DataFrame(rows)
    tidy["frac_totalP_eq"] = tidy.P_uM_mean / C100_EQ
    tidy["frac_totalP_1L"] = tidy.P_uM_mean / C100_1L
    tidy["frac_sd_eq"] = tidy.P_uM_sd / C100_EQ
    tidy["below_zero"] = tidy.P_uM_mean < 0
    return tidy


def load_display_curves(zenodo: Path) -> pd.DataFrame:
    """The 1000-point curves stored beside the measurements (columns K-O); kept only to document them."""
    raw = pd.read_excel(Path(zenodo).joinpath(*RELEASE_FILE), header=None)
    cur = raw.iloc[1:, 10:15].dropna(how="all").astype(float)
    cur.columns = ["t_h", "10", "1", "0.1", "0"]
    return cur


def control_noise(tidy: pd.DataFrame) -> float:
    """SD of the enzyme-free control means after t = 0 (uM); used as the floor of the measurement SD."""
    c = tidy[(tidy.enzyme_mU_per_mL == 0) & (tidy.time_h > 0)].P_uM_mean
    return float(c.std(ddof=1))


def add_fit_columns(tidy: pd.DataFrame) -> pd.DataFrame:
    """F = fraction of total P released; sigF = SD floored at the control noise, as a fraction."""
    d = tidy.copy()
    noise = control_noise(d)
    d["F"] = d.P_uM_mean / C100_EQ
    d["sigF"] = np.maximum(d.P_uM_sd, noise) / C100_EQ
    return d


def load_dls_summary(zenodo: Path) -> pd.DataFrame:
    """Intensity-weighted size statistics of the retentate (Figure 5 workbooks)."""
    rows = []
    for f, e in [("Figure 5A.xlsx", 0), ("Figure 5B.xlsx", 1), ("Figure 5C.xlsx", 10), ("Figure 5D.xlsx", 50)]:
        df = pd.read_excel(Path(zenodo) / "Figure 5_size distribution" / f)
        d = df.iloc[:, 0].astype(float).values
        for col, t in zip(df.columns[1:], [1, 24, 72]):
            w = np.clip(df[col].astype(float).values, 0, None)
            if w.sum() == 0:
                continue
            p = w / w.sum()
            rows.append(dict(enzyme_mU_per_mL=e, time_h=t, mode_nm=d[np.argmax(w)],
                             geo_mean_nm=float(np.exp(np.sum(p * np.log(d)))),
                             intensity_frac_above_1um=float(p[d > 1000].sum())))
    return pd.DataFrame(rows)


def load_zeta(zenodo: Path) -> pd.DataFrame:
    z = pd.read_excel(Path(zenodo) / "Figure S2_Z potential" / "Z potential.xlsx")
    cols = [(0, "0 mU/mL", "standard deviation"), (1, "1 mU/mL", "standard deviation.1"),
            (10, "10 mU/mL", "standard deviation.2"), (200, "200 mU/mL", "standard deviation.3")]
    return pd.DataFrame([dict(enzyme_mU_per_mL=e, time_h=r["Time (h)"], zeta_mV=r[c], zeta_sd_mV=r[s])
                         for e, c, s in cols for _, r in z.iterrows()])


INVENTORY = [
    ("Figure 4_P release/Figure 4B_P release.xlsx", "Phosphate in dialysate vs time, 0/0.1/1/10 mU/mL; mean and SD (n=3); 9 times 0-80 h", "core input (kinetic modelling)"),
    ("Figure 4_P release/Figure 4B_P release.xlsx (cols K-O)", "1000-point curves of unstated origin, 0-80 h", "excluded: not measurements; non-monotone"),
    ("Figure 5_size distribution/Figure 5A-D.xlsx", "DLS intensity size distributions of retentate at 1/24/72 h; 0/1/10/50 mU/mL", "auxiliary (particle disintegration)"),
    ("Figure S2_Z potential/Z potential.xlsx", "Zeta potential of retentate at 1/24/72 h; 0/1/10/200 mU/mL; mean and SD", "auxiliary; 200 mU/mL not described in paper"),
    ("Figure 6_AFM/Figure 6A-D.tif", "AFM height images at 0/24/48/72 h, 10 mU/mL", "qualitative only"),
    ("Figure 7_plant/Figure 7B-D.xlsx", "A. thaliana shoot weight (n=7-9), shoot Pi (n=3-4), marker-gene expression (n=3)", "not used (plant response, not release)"),
    ("Figure 1_DLS_SEM/*.xlsx, *.tif", "DLS of covalent NPs in water and MES; SEM particle sizes (53 particles)", "particle descriptors"),
    ("Figure S1_DLS ionic/Figure S1.xlsx", "DLS of ionically cross-linked particles", "particle descriptors"),
    ("Figure 2_FTIR, Figure 3_XPS", "FTIR spectra; N 1s XPS fits", "chemistry context only"),
    ("Figure S4_GPC/GPC.xlsx", "GPC traces of soda, phenolated, aminated lignin", "chemistry context only"),
    ("Figure S3_H_NMR, Figure S5_P_NMR (*.mnova)", "NMR raw files (MestReNova)", "not used (proprietary format)"),
]


def inventory() -> pd.DataFrame:
    return pd.DataFrame(INVENTORY, columns=["file", "content", "role_in_project"])
