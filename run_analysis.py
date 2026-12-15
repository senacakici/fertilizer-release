"""Run the complete analysis: from the unzipped Zenodo record to every table and figure.

    python run_analysis.py --zenodo data/raw/Zenodo

Outputs
    data/processed/   tidy data and data descriptors
    data/results/     model-fitting and validation tables
    figures/          report figures (PNG, 400 dpi)
"""
import argparse
import sys
from pathlib import Path

ROOT = Path(__file__).resolve().parent
sys.path.insert(0, str(ROOT / "src"))

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

from release_kinetics import analysis as A
from release_kinetics import data as D
from release_kinetics import figures as Fg


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--zenodo", default=ROOT / "data" / "raw" / "Zenodo", type=Path,
                    help="folder of the unzipped Zenodo record (contains 'Figure 4_P release')")
    ap.add_argument("--out", default=ROOT, type=Path, help="project root to write data/ and figures/ into")
    ap.add_argument("--boot", default=1000, type=int, help="bootstrap refits per model")
    a = ap.parse_args()
    proc, res, fig = a.out / "data" / "processed", a.out / "data" / "results", a.out / "figures"
    for p in (proc, res, fig):
        p.mkdir(parents=True, exist_ok=True)

    # ---- data
    tidy = D.load_release(a.zenodo)
    tidy.to_csv(proc / "p_release_tidy.csv", index=False)
    D.inventory().to_csv(proc / "zenodo_inventory.csv", index=False)
    D.load_dls_summary(a.zenodo).to_csv(proc / "dls_retentate_summary.csv", index=False)
    D.load_zeta(a.zenodo).to_csv(proc / "zeta_retentate.csv", index=False)
    d = D.add_fit_columns(tidy)
    print(f"total P {D.N_P_UMOL:.2f} umol; 100 % = {D.C100_EQ:.2f} uM; control noise {D.control_noise(tidy):.3f} uM")

    # ---- Stage 2
    plat, p_shared = A.plateau(d)
    ts, slope = A.model_free_timescales(d)
    ts.to_csv(proc / "model_free_timescales.csv", index=False)
    print(f"plateau 1 / 10 mU/mL: {plat[1.0]:.2f} / {plat[10.0]:.2f} uM ({100 * p_shared / D.C100_EQ:.1f} % of total P);"
          f" log-log slope {slope:.2f}")

    # ---- Stages 3-4
    cls, fits = A.single_curve_fits(d)
    cls.to_csv(res / "classical_fits.csv", index=False)
    A.derived_metrics(d, cls, fits).to_csv(res / "derived_release_metrics.csv", index=False)
    glob, gfits = A.global_fits(d)
    glob.to_csv(res / "global_fits.csv", index=False)
    print(glob[["model", "k", "RMSE_pct", "AICc", "dAICc"]].round(2).to_string(index=False))

    # ---- Stage 5
    A.leave_one_level_out(d).to_csv(res / "leave_one_level_out.csv", index=False)
    A.membrane_bound(d).to_csv(res / "membrane_bound.csv", index=False)
    A.two_pool_profile(d).to_csv(res / "two_pool_profile.csv", index=False)
    sens = A.sensitivity(d)
    sens.to_csv(res / "sensitivity.csv", index=False)
    A.bootstrap(d, gfits, B=a.boot).to_csv(res / "bootstrap_ci.csv", index=False)
    curves, inv = A.inverse_targets(ts, gfits)
    curves.to_csv(res / "t_half_vs_activity_curves.csv", index=False)
    inv.to_csv(res / "target_activity_inverse.csv", index=False)
    chk = A.ode_checks(gfits)
    chk.to_csv(res / "ode_checks.csv", index=False)
    print(f"largest analytic-vs-numerical difference: {chk.max_abs_diff.max():.2e}")

    # ---- figures
    for name, f in [("fig1_release_data.png", Fg.fig1_release_data(d, ts, slope)),
                    ("fig2_kinetic_models.png", Fg.fig2_kinetic_models(d, cls, fits, gfits, sens)),
                    ("figS1_residuals.png", Fg.figS1_residuals(d, cls, fits, gfits)),
                    ("fig_summary.png", Fg.fig_summary(d, gfits, ts, curves))]:
        f.savefig(fig / name)
        plt.close(f)
    print("done")


if __name__ == "__main__":
    main()
