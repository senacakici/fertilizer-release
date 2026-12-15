# Kinetic modelling of enzyme-triggered phosphorus release from lignin nanofertilizers

A reproducible re-analysis of the open data of Boarino et al. (2026), *Biomacromolecules* 27, 3176–3187
([doi:10.1021/acs.biomac.5c02594](https://doi.org/10.1021/acs.biomac.5c02594); data
[doi:10.5281/zenodo.19659130](https://doi.org/10.5281/zenodo.19659130)).
Prepared by Sena Çakıcı as a computational project for the AGRIPOLYS doctoral position at KTH (Prof. Eva Malmström).
No new experiments were done: every number comes from the public record and can be regenerated with one command.

## The question

Lignin nanoparticles cross-linked with sodium tripolyphosphate (TPP) release orthophosphate when acid phosphatase,
an enzyme secreted by phosphate-starved roots, cleaves the cross-links. The source study reports release curves at
0, 0.1, 1 and 10 mU mL⁻¹ enzyme but fits no kinetic model. This project asks which rate law describes the curves,
how release time scales with enzyme activity, and what the curves imply about the rate-limiting steps.

## Key results

![Summary figure](figures/fig_summary.png)

1. **The extent stays constant; the rate depends on the enzyme.** Release levels off at 64–65 % of total phosphorus
   at both 1 and 10 mU mL⁻¹; there is no release without enzyme.
2. **Release is sub-linear in enzyme activity.** The time to half of the plateau falls from 63 h to 26 h to 5 h
   over a 100-fold increase in activity (log–log slope −0.55, not −1). A rate proportional to activity is rejected
   (ΔAICc ≈ 50, and still 26–32 without the 1 h point or without weights).
3. **Two steps in series give the best mathematical fit.** An enzymatic step (k = 0.18 mL mU⁻¹ h⁻¹) followed by an
   enzyme-independent step (k_d = 0.049 h⁻¹, half-time ≈ 14 h) has 71 % of the Akaike weight. A model-free bound
   puts the dialysis membrane at ≥ 0.12 h⁻¹, so the slow step is unlikely to be the membrane. **The physical
   mechanism behind the two steps has not been verified experimentally**: enzyme access to TPP in a swelling,
   disintegrating particle is a hypothesis consistent with the data, not a demonstrated mechanism.
4. **Classical release models do not apply mechanistically.** Higuchi is 12.9–14.1 AICc units worse than the best
   model at every activity; Korsmeyer–Peppas and Weibull exponents describe curve shape only.
5. **Limits.** The best model leaves systematic residuals (7 of 27 points beyond 2 SD) and fails to extrapolate to
   an untested activity: calibrated on 1 and 10 mU mL⁻¹, models predict 21–45 % release at 80 h for 0.1 mU mL⁻¹
   where 52 % was measured.

| Global model (n = 27, shared plateau) | Parameters | RMSE (% of total P) | ΔAICc | Akaike weight |
|---|---|---|---|---|
| G1 rate ∝ E | 2 | 11.3 | 49.9 | 0.00 |
| G2 Michaelis–Menten | 3 | 11.3 | 52.7 | 0.00 |
| G3 rate ∝ E^α (α = 0.34) | 3 | 7.1 | 3.4 | 0.13 |
| G4 saturating in E | 3 | 7.1 | 10.5 | 0.00 |
| **G5 two-step (enzymatic → enzyme-independent)** | 3 | 6.3 | **0** | **0.71** |
| G6 two-pool (reduces to G5) | 4 | 6.3 | 3.0 | 0.16 |

Full write-up: [`reports/technical_report.pdf`](reports/technical_report.pdf) (3 pages) and
[`reports/research_summary.pdf`](reports/research_summary.pdf) (1 page).

## Repository layout

```
run_analysis.py                 one command: raw data -> every table and figure
src/release_kinetics/
    data.py                     loading, constants of the experiment, mass balance
    models.py                   single-curve and global rate laws (analytic solutions)
    fitting.py                  weighted least squares, AICc, standard errors, Akaike weights
    analysis.py                 fits, validation, bootstrap, inverse problem, ODE cross-checks
    figures.py                  report figures
notebooks/
    fertilizer_release_analysis.ipynb   annotated walk-through of the whole analysis, executed
data/
    raw/                        put the unzipped Zenodo record here (not redistributed)
    processed/                  tidy release data, DLS and zeta summaries, model-free time scales
    results/                    fit, validation and inverse-problem tables (one CSV per analysis)
figures/                        PNG figures (400 dpi)
reports/                        technical report, one-page summary, Markdown sources and build script
docs/                           working notes of each project stage (feasibility, literature, data, modelling)
```

## Installation

Python 3.10 or newer. The analysis was run and checked with Python 3.13 and the versions pinned in
`requirements.txt`.

```bash
python -m venv .venv
source .venv/bin/activate          # Windows: .venv\Scripts\activate
pip install -r requirements.txt
```

## Data

The source data are not redistributed here because the Zenodo record states no license. Download the archive from
[doi:10.5281/zenodo.19659130](https://doi.org/10.5281/zenodo.19659130) and unzip it so that this file exists:

```
data/raw/Zenodo/Figure 4_P release/Figure 4B_P release.xlsx
```

The analysis also reads `Figure 5_size distribution/` (DLS) and `Figure S2_Z potential/` (zeta potential).
See [`data/raw/README.md`](data/raw/README.md).

## Reproduce

```bash
python run_analysis.py                          # or: python run_analysis.py --zenodo PATH/TO/Zenodo
jupyter nbconvert --to notebook --execute --inplace notebooks/fertilizer_release_analysis.ipynb
bash reports/build_reports.sh                   # optional: rebuild the PDFs (needs pandoc and XeLaTeX)
```

`run_analysis.py` rewrites `data/processed/`, `data/results/` and `figures/` in about 10 seconds (8 s on the test machine).
The bootstrap uses a fixed seed (20261214), so a rerun gives the same numbers. The notebook can also be opened
interactively (`pip install jupyterlab`, then `jupyter lab`); set `ZENODO_DIR` if the data are elsewhere.

## Methods in brief

- **Data and normalisation.** Means and SDs (n = 3 experiments) at nine times, 0–80 h. Release is expressed as the
  fraction of total particle phosphorus (6 mg × 11.13 wt % P = 21.56 µmol; 20.93 µM at full release over 1.03 L),
  not normalised to each curve's maximum. 1000-point curves stored beside the data in the workbook are of unstated
  origin and were excluded.
- **Fitting.** Weighted least squares with SDs floored at the noise of the enzyme-free control (0.38 µM);
  multi-start optimisation; asymptotic standard errors; model selection by AICc and Akaike weights.
- **Models.** Zero-order, first-order, Higuchi, Korsmeyer–Peppas (F ≤ 0.6) and Weibull per curve, used as benchmarks
  and shape descriptors. Six global models sharing one plateau across enzyme levels (table above).
- **Validation.** Residual analysis; refits without the 1 h point and without weights; parametric bootstrap
  (1000 refits); leave-one-activity-out prediction; a model-free lower bound on the membrane rate; a profile of the
  accessible pool in G6; analytic solutions checked against numerical integration (maximum difference 9 × 10⁻¹¹).
- **Inverse problem.** Enzyme activity needed for a target half-plateau time, within the tested range only:
  24 h needs 0.6–1.1 mU mL⁻¹, 48 h needs 0.14–0.21 mU mL⁻¹.

## Strengths and limitations

Strengths: the mass balance matches the source paper; the rejection of proportional scaling holds under every
weighting tested; every number is regenerated from the public record by one script with fixed seeds; analytic
solutions are verified numerically.

Limitations: only means and SDs are deposited, so replicate-level uncertainty is approximated; three active enzyme
levels and one formulation; a 4–24 h sampling gap; the best model misfits early release at 10 mU mL⁻¹ and
overestimates the plateau (0.71 vs 0.65); extrapolation to new activities is unreliable; the membrane rate and the
enzyme's turnover on TPP (activity units are defined on p-nitrophenyl phosphate) were not measured; G5 and G6 cannot
be told apart with these data. The best-fitting model is a mathematical description: no experiment here or in the
source study identifies the physical processes behind its two steps.

## Citation

If you use this code, cite the source study and data (above) and this repository (see `CITATION.cff`).

## License

Code: MIT (see `LICENSE`). The derived tables in `data/processed/` and `data/results/` are computed from the
Boarino et al. (2026) record, which states no license; cite the source when reusing them.
