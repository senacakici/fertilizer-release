# Stages 3-5: kinetic model fitting and validation (fertilizer project)

> **Working note.** This is the stage note written while the analysis was done. The final, checked versions of these results are in `reports/technical_report.pdf` and the notebook; all code now lives in `run_analysis.py` and `src/release_kinetics/`, which regenerate every table and figure. Statements about mechanism here are hypotheses: the two-step model is the best mathematical fit of the models tested, and its physical mechanism has not been verified experimentally.

Data: phosphate-release curves of [Boarino 2026](https://doi.org/10.1021/acs.biomac.5c02594), Zenodo
10.5281/zenodo.19659130, prepared in Stage 2. Code: `run_analysis.py` and `src/release_kinetics/`. Tables: `data/results/`.

## Stage 3: method

**Response variable.** F(t) = fraction of the particles' total phosphorus released (ICP-MS P content; dialysate
concentration × 1.03 L / 21.56 µmol). Fractions are reported as % P.

**Fitting.** Weighted nonlinear least squares (SciPy `least_squares`, several starting points), weight 1/σ with σ = the
reported SD floored at the enzyme-free control noise (0.38 µM, 1.8 % P), so the near-zero SDs at t = 0 do not dominate.
Model selection by AICc = n ln(WSS/n) + 2K + 2K(K+1)/(n−K−1), with K = parameters + 1
([Hurvich 1989](https://doi.org/10.1093/biomet/76.2.297) (not read in full)); RMSE, MAE and R² on unweighted residuals.
Akaike weights compare models fitted to the same points only.

| Model | Equation | Physical premise | Validity here |
|---|---|---|---|
| Zero-order | F = k₀t | constant rate (e.g. enzyme saturated with substrate) | possible before the plateau only |
| First-order | F = F∞(1 − e^(−kt)) | rate proportional to the P still releasable | possible; F∞ free |
| Higuchi | F = k_H t^(1/2) | diffusion of dispersed solute from a non-swelling, non-dissolving planar matrix into a perfect sink | premises violated: chemically controlled release, disintegrating spheres, finite reservoir ([Siepmann 2011](https://doi.org/10.1016/j.ijpharm.2011.03.051)); fitted as a benchmark only |
| Korsmeyer-Peppas | F = k tⁿ | short-time Fickian solution extended; first 60 % only; sphere limit n = 0.43 | n is a shape descriptor only: polydisperse particles and a rising reservoir concentration void the mechanistic limits ([Ritger 1987](https://doi.org/10.1016/0168-3659%2887%2990034-4)) |
| Weibull | F = F∞(1 − exp(−(t/τ)^b)) | empirical; b > 1 sigmoidal, b = 1 first-order, b < 1 fast-then-slow | descriptor of shape |

Global models fit all three activities at once (27 points) with one shared plateau F∞, testing how the rate depends
on enzyme activity E:

| Global model | Rate law | Hypothesis |
|---|---|---|
| ∝ E | F = F∞(1 − e^(−kEt)) | enzyme-limited homogeneous kinetics |
| Michaelis-Menten | dF/dt = V·E·(F∞ − F)/(K_m + F∞ − F) | enzyme-limited with substrate saturation |
| ∝ E^α | F = F∞(1 − e^(−kE^α t)) | empirical scaling |
| saturating | k(E) = k_max·E/(K_E + E) | enzyme saturates accessible surface sites ([Kari 2017](https://doi.org/10.1021/acscatal.7b00838) (not read in full)) |
| two-step | E-proportional cleavage (kE) in series with an enzyme-independent first-order step (k_d) | a slow step not driven by the enzyme: membrane transport or particle opening |

## Stage 4: results for single curves

|   Enzyme (mU/mL) | Model       |   RMSE (% P) |   MAE (% P) |    R² |   AICc |   ΔAICc |   Akaike weight |
|-----------------:|:------------|-------------:|------------:|------:|-------:|--------:|----------------:|
|              0.1 | zero-order  |         6.57 |        5.65 | 0.877 |   18.1 |     1.4 |           0.334 |
|              0.1 | first-order |         8.09 |        6.85 | 0.813 |   26.7 |    10   |           0.004 |
|              0.1 | Higuchi     |        11.33 |       10    | 0.634 |   30.8 |    14.1 |           0.001 |
|              0.1 | Weibull     |         2.14 |        1.69 | 0.987 |   16.7 |     0   |           0.661 |
|              1   | zero-order  |         9.83 |        8.14 | 0.871 |   19.4 |    13.5 |           0.001 |
|              1   | first-order |         5.25 |        3.99 | 0.963 |   13.6 |     7.7 |           0.02  |
|              1   | Higuchi     |         7.69 |        5.9  | 0.921 |   19.6 |    13.7 |           0.001 |
|              1   | Weibull     |         2.6  |        2.09 | 0.991 |    5.9 |     0   |           0.977 |
|             10   | zero-order  |        19.31 |       15.18 | 0.462 |   41.7 |    26   |           0     |
|             10   | first-order |         5.38 |        3.07 | 0.958 |   15.8 |     0   |           0.959 |
|             10   | Higuchi     |         9.47 |        8.08 | 0.871 |   28.7 |    12.9 |           0.002 |
|             10   | Weibull     |         6.17 |        3.24 | 0.945 |   22.2 |     6.4 |           0.039 |

Table: `data/results/classical_fits.csv`

|   Enzyme (mU/mL) | Model       | Parameter 1                     | Parameter 2                 | Parameter 3      |
|-----------------:|:------------|:--------------------------------|:----------------------------|:-----------------|
|              0.1 | zero-order  | k0 (1/h) = 0.006056 ± 0.00039   |                             |                  |
|              0.1 | first-order | F_inf = 1 ± 1.4                 | k1 (1/h) = 0.007775 ± 0.015 |                  |
|              0.1 | Higuchi     | kH (1/h^0.5) = 0.04731 ± 0.0066 |                             |                  |
|              0.1 | Weibull     | F_inf = 1 ± 1.5                 | tau (h) = 91.94 ± 94        | b = 2.298 ± 0.97 |
|              1   | zero-order  | k0 (1/h) = 0.00999 ± 0.0008     |                             |                  |
|              1   | first-order | F_inf = 0.866 ± 0.16            | k1 (1/h) = 0.0197 ± 0.0063  |                  |
|              1   | Higuchi     | kH (1/h^0.5) = 0.07159 ± 0.0058 |                             |                  |
|              1   | Weibull     | F_inf = 0.6497 ± 0.021          | tau (h) = 30.08 ± 1.4       | b = 2.283 ± 0.4  |
|             10   | zero-order  | k0 (1/h) = 0.01247 ± 0.0015     |                             |                  |
|             10   | first-order | F_inf = 0.6644 ± 0.026          | k1 (1/h) = 0.06956 ± 0.012  |                  |
|             10   | Higuchi     | kH (1/h^0.5) = 0.09188 ± 0.0052 |                             |                  |
|             10   | Weibull     | F_inf = 0.6543 ± 0.026          | tau (h) = 14.64 ± 2.5       | b = 1.146 ± 0.26 |

Parameters are estimate ± asymptotic standard error.

- At 0.1 mU/mL the Weibull fit is best but F∞ runs to its upper bound (100 %): without a plateau in 80 h the curve
  cannot pin it, and zero-order is statistically equivalent (ΔAICc 1.4). Korsmeyer-Peppas on the six points below
  60 % gives n = 1.89 ± 0.08.
- At 1 mU/mL Weibull wins clearly (Akaike weight 0.98) with F∞ = 65.0 %,
  τ = 30.1 h and b = 2.28 ± 0.40.
  Korsmeyer-Peppas has only three eligible points (n = 1.12); no AICc is possible.
- At 10 mU/mL first-order wins (weight 0.96), F∞ = 66.4 %, k = 0.070 h⁻¹;
  Weibull b = 1.15 ± 0.26 is consistent with 1. Korsmeyer-Peppas cannot be fitted (two points below 60 %).
- Higuchi is 12.9-14.1 AICc units worse than the best model at every activity.

The shape exponent therefore falls from about 2.3 (sigmoidal) at 0.1 and 1 mU/mL to about 1 (first-order) at
10 mU/mL. Korsmeyer-Peppas exponents above 1 say the same thing (accelerating release); by
[Ritger 1987](https://doi.org/10.1016/0168-3659%2887%2990034-4) they cannot be read as a transport mechanism here.

**Release metrics.**

|   Enzyme (mU/mL) | Best single-curve model   |   Released at 4 h, observed (% P) |   SD |   At 4 h, model |   Peak rate (% P/h) |   Time of peak rate (h) |   t50, data (h) |   t50, model (h) |
|-----------------:|:--------------------------|----------------------------------:|-----:|----------------:|--------------------:|------------------------:|----------------:|-----------------:|
|              0.1 | Weibull                   |                             -1.34 | 1.21 |            0.07 |                1.03 |                   71.7  |           78.27 |            78.39 |
|              1   | Weibull                   |                              6.53 | 5.98 |            0.65 |                2.03 |                   23.37 |           37.72 |            35.6  |
|             10   | first-order               |                             31.05 | 6.39 |           16.14 |                4.62 |                    0    |           20.92 |            20.08 |

Table: `data/results/derived_release_metrics.csv`. t50 = time to release 50 % of total P. There is no burst: at 1 h all
curves are at or below baseline. The first-order fit at 10 mU/mL underestimates the 4 h point by 15 percentage points
(2.3 SD); the weighted fit gives more weight to the precise later points.

## Stage 4: results for global models

| Global model                      |   Parameters |   RMSE all (% P) |   RMSE 0.1 |   RMSE 1 |   RMSE 10 |   AICc |   ΔAICc |   Akaike weight |
|:----------------------------------|-------------:|-----------------:|-----------:|---------:|----------:|-------:|--------:|----------------:|
| G1 first-order, rate ∝ E          |            2 |            11.27 |      13.23 |     7.38 |     12.3  |  91.99 |   49.86 |            0    |
| G2 Michaelis-Menten, rate ∝ E     |            3 |            11.27 |      13.24 |     7.38 |     12.31 |  94.77 |   52.65 |            0    |
| G3 first-order, rate ∝ E^α        |            3 |             7.08 |       8.95 |     6.05 |      5.81 |  45.57 |    3.45 |            0.13 |
| G4 first-order, enzyme saturation |            3 |             7.11 |       8.35 |     6.1  |      6.68 |  52.65 |   10.53 |            0    |
| G5 two-step                       |            3 |             6.31 |       5.7  |     5.95 |      7.18 |  42.12 |    0    |            0.71 |
| G6 two-pool: access opening + ∝ E |            4 |             6.31 |       5.7  |     5.95 |      7.18 |  45.16 |    3.04 |            0.16 |

Table: `data/results/global_fits.csv`

| Model                         | Parameter   |   Estimate |   95 % CI low |   95 % CI high |
|:------------------------------|:------------|-----------:|--------------:|---------------:|
| G3 first-order, rate ∝ E^α    | F_inf       |     0.6892 |        0.6573 |         0.725  |
| G3 first-order, rate ∝ E^α    | k           |     0.0284 |        0.0248 |         0.0325 |
| G3 first-order, rate ∝ E^α    | alpha       |     0.3377 |        0.3058 |         0.3766 |
| G5 two-step                   | F_inf       |     0.7086 |        0.6721 |         0.7493 |
| G5 two-step                   | k (mL/mU/h) |     0.1842 |        0.1634 |         0.208  |
| G5 two-step                   | k_d (1/h)   |     0.0488 |        0.0414 |         0.0576 |

Table: `data/results/bootstrap_ci.csv` (parametric bootstrap, 1000 refits; reruns differ in the third digit through Monte Carlo variation).

1. **Rate proportional to enzyme activity is rejected.** The ∝ E and Michaelis-Menten models are about 50 AICc units
   worse than the best model; Michaelis-Menten collapses onto first-order (K_m at its bound), so substrate saturation
   adds nothing. The rejection holds without the 1 h point (ΔAICc 26) and without weights (ΔAICc 32)
   (`data/results/sensitivity.csv`).
2. **Empirical scaling.** With a first-order shape, the rate constant scales as E^α with
   α = 0.338 (95 % CI 0.306-0.377); without weights α = 0.52, so α is weight-sensitive. The model-free estimate from Stage 2
   (log-log slope of the half-plateau time) is −0.55.
3. **Best description: two first-order steps in series.** One step scales with enzyme activity
   (k = 0.184 (95 % CI 0.163-0.208) mL mU⁻¹ h⁻¹) and one does not (k_d = 0.0488 (95 % CI 0.0414-0.0576) h⁻¹, half-time about
   14 h). Two steps in series produce a sigmoidal curve when their rates are similar (low
   activity) and an almost first-order curve when the enzyme step is fast (high activity), which is the shape change
   seen in the single-curve fits. It ranks first in all three sensitivity settings.
4. **What the enzyme-independent step is cannot be decided from these data.** The two-pool model (enzyme-accessible
   fraction a₀ plus an inaccessible pool that opens at k_open) converges to a₀ = 0 and k_open = 0.050 h⁻¹, the same
   curves as the membrane version. Forcing a₀ ≥ 0.1 costs ≥ 5 AICc units overall even though it improves the 10 mU/mL
   fit. The membrane, however, is ruled out as the slow step by the data themselves: 31 % of total P (48 % of the
   plateau) was already in the outer reservoir at 4 h at 10 mU/mL, which requires k_d ≥ 0.16 h⁻¹ (≥ 0.12 h⁻¹ at the
   mean − 1 SD) even if release were instantaneous, three times faster than the fitted 0.049 h⁻¹. The slow step is
   therefore more likely inside the particles (access of the enzyme to buried TPP as the network swells), consistent
   with the swelling seen by DLS, but this is an inference, not a measurement.

## Stage 5: validation

Each global model was calibrated on two activities and used to predict the third:

| Global model                      |   Held-out activity (mU/mL) |   Prediction RMSE (% P) |   Observed at 80 h (% P) |   Predicted at 80 h (% P) |
|:----------------------------------|----------------------------:|------------------------:|-------------------------:|--------------------------:|
| G3 first-order, rate ∝ E^α        |                         0.1 |                     9.2 |                     52.1 |                      45   |
| G3 first-order, rate ∝ E^α        |                         1   |                     6.1 |                     63.5 |                      61.4 |
| G3 first-order, rate ∝ E^α        |                        10   |                    15.5 |                     67.4 |                      92   |
| G4 first-order, enzyme saturation |                         0.1 |                    13.5 |                     52.1 |                      21   |
| G4 first-order, enzyme saturation |                         1   |                     7.3 |                     63.5 |                      66.4 |
| G4 first-order, enzyme saturation |                        10   |                    12.7 |                     67.4 |                      75.2 |
| G5 two-step                       |                         0.1 |                    13   |                     52.1 |                      22.4 |
| G5 two-step                       |                         1   |                     7.4 |                     63.5 |                      67.6 |
| G5 two-step                       |                        10   |                    12.1 |                     67.4 |                      73.4 |

Table: `data/results/leave_one_level_out.csv`

Interpolation (held-out 1 mU/mL) is predicted with 6.1-7.4 % P RMSE by the three models. Extrapolation fails in both
directions: no model calibrated on 1 and 10 mU/mL predicts the accelerating 0.1 mU/mL curve (the best, the power law,
reaches 45 % P at 80 h against 52 % observed; the mechanistic models reach about 22 %), and models calibrated on 0.1
and 1 mU/mL overshoot at 10 mU/mL. With three activity levels, three-parameter models are identified but not
validated. This is the main limitation of the data set, not of the models.

**Activity needed for a target release time (inverse problem, within 0.1-10 mU/mL only).**

|   Target time to half plateau (h) |   Model-free power law (mU/mL) |   Power-law first-order model (mU/mL) |   Two-step model (mU/mL) |
|----------------------------------:|-------------------------------:|--------------------------------------:|-------------------------:|
|                                 6 |                           9.25 |                                outside 0.1-10    |                   outside 0.1-10    |
|                                12 |                           2.6  |                                  8.19 |                   outside 0.1-10    |
|                                24 |                           0.73 |                                  1.05 |                     0.57 |
|                                48 |                           0.21 |                                  0.14 |                     0.14 |

Table: `data/results/target_activity_inverse.csv`. A half-plateau time of 24 h needs roughly 0.6-1.1 mU/mL and 48 h
roughly 0.13-0.21 mU/mL across the three descriptions; 12 h ranges from 2.6 to 8.2 mU/mL, or lies outside the tested
range for the two-step model. The spread between models is the honest uncertainty of this inversion. No formulation
optimisation was attempted (Stage 2).

## Interpretation

- The particle sets how much P can be released (about 65 %, Stage 2) and the enzyme sets how fast, but not in
  proportion: a hundredfold increase in activity shortens release roughly twelvefold.
- Release is chemically controlled and passes through a slow step that the enzyme does not accelerate, with a
  half-time of about half a day. For a plant-synchronised fertilizer this is a design handle: the enzyme-independent
  step bounds how fast P can come out even under strong phosphate starvation, and it is the step a polymer chemist
  can change (cross-link density, particle size, hydrophilicity).
- The empirical exponents (Weibull b, Korsmeyer-Peppas n) describe shape; they do not identify a transport mechanism
  in this system.

## Limitations

1. Only means and SDs are deposited; replicate-level variance and correlations are unknown.
2. Three non-zero activity levels and nine time points per level; the 4-24 h gap hides the early phase at 10 mU/mL.
3. One formulation; no particle variable was varied.
4. The membrane transfer rate was not measured; the bound above assumes first-order membrane transport.
5. Enzyme units are defined on pNPP; turnover on TPP is unknown.

## Experiments that would decide between the hypotheses

1. Free orthophosphate (no particles) in the same cassette: measures k_d directly.
2. Activities between and beyond the tested ones (e.g. 0.03, 0.3, 3, 30 mU/mL) and sampling at 2, 8 and 12 h: tests the
   two-step prediction that release time levels off at high activity.
3. Particles of two sizes or two cross-link densities: if the slow step is particle opening, its rate should change
   with size or cross-linking; a membrane step would not.
4. ³¹P NMR of the retentate at the plateau: tests whether the unreleased 35 % is P bound through P-N bonds.

## Link to AGRIPOLYS

The analysis separates a trigger-controlled step (here enzymatic cleavage) from a material-controlled step and from
the measurement set-up. The same separation applies to particles made by radical ring-opening polymerization, where
ester hydrolysis gates release and polymer architecture sets the hydrolysis rate
([Mousa 2023](https://doi.org/10.1039/d3py00630a)).
