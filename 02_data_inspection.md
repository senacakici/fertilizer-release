# Stage 2: data and feasibility inspection (fertilizer project)

> **Working note.** This is the stage note written while the analysis was done. The final, checked versions of these results are in `reports/technical_report.pdf` and the notebook; all code now lives in `run_analysis.py` and `src/release_kinetics/`, which regenerate every table and figure. Statements about mechanism here are hypotheses: the two-step model is the best mathematical fit of the models tested, and its physical mechanism has not been verified experimentally.

Input: Zenodo record 10.5281/zenodo.19659130 of [Boarino 2026](https://doi.org/10.1021/acs.biomac.5c02594), processed
with `run_analysis.py` (module `src/release_kinetics/data.py`), which recomputes every table and number below.

## What the record contains

| file                                                   | content                                                                             | role_in_project                             |
|:-------------------------------------------------------|:------------------------------------------------------------------------------------|:--------------------------------------------|
| Figure 4_P release/Figure 4B_P release.xlsx            | Phosphate in dialysate vs time, 0/0.1/1/10 mU/mL; mean and SD (n=3); 9 times 0-80 h | core input (kinetic modelling)              |
| Figure 4_P release/Figure 4B_P release.xlsx (cols K-O) | 1000-point smoothed display curves, 0-80 h                                          | excluded: not measurements; non-monotone    |
| Figure 5_size distribution/Figure 5A-D.xlsx            | DLS intensity size distributions of retentate at 1/24/72 h; 0/1/10/50 mU/mL         | auxiliary (particle disintegration)         |
| Figure S2_Z potential/Z potential.xlsx                 | Zeta potential of retentate at 1/24/72 h; 0/1/10/200 mU/mL; mean and SD             | auxiliary; 200 mU/mL not described in paper |
| Figure 6_AFM/Figure 6A-D.tif                           | AFM height images at 0/24/48/72 h, 10 mU/mL                                         | qualitative only                            |
| Figure 7_plant/Figure 7B-D.xlsx                        | A. thaliana shoot weight (n=7-9), shoot Pi (n=3-4), marker-gene expression (n=3)    | validation of data handling; not release    |
| Figure 1_DLS_SEM/*.xlsx, *.tif                         | DLS of covalent NPs in water and MES; SEM particle sizes (53 particles)             | particle descriptors                        |
| Figure S1_DLS ionic/Figure S1.xlsx                     | DLS of ionically cross-linked particles                                             | particle descriptors                        |
| Figure 2_FTIR, Figure 3_XPS                            | FTIR spectra; N 1s XPS fits                                                         | chemistry context only                      |
| Figure S4_GPC/GPC.xlsx                                 | GPC traces of soda, phenolated, aminated lignin                                     | chemistry context only                      |
| Figure S3_H_NMR, Figure S5_P_NMR (*.mnova)             | NMR raw files (MestReNova)                                                          | not used (proprietary format)               |

Table: `data/processed/zenodo_inventory.csv`

## Experimental conditions taken from the paper

- Particles: aminated soda lignin (Mn 2200 g/mol, Đ 1.50 by GPC) ionically cross-linked with sodium TPP at N/P = 1.25,
  then covalently with EDC (0.4 equiv. per TPP). DLS 184 ± 1 nm in water and 203 ± 3 nm in 2.5 mM MES pH 5.7; SEM
  (dry) 42.3 ± 6.3 nm; zeta potential +21.9 mV (water), +14.3 mV (MES). P 11.13 wt % (ICP-MS), N 6.3 wt %.
  The freeze-dried powder is 20 wt % particles and 80 wt % sucrose.
- Release test: 30 mg powder (6 mg particles) in 30 mL MES buffer pH 5.7 (0.2 mg/mL) inside a 10 kDa Slide-A-Lyzer
  cassette, immersed in 1 L stirred MES buffer; acid phosphatase from wheat germ at 0, 0.1, 1 or 10 mU/mL inside the
  cassette; 80 µL of outer medium per time point, malachite green assay at 620 nm; triplicate experiments.
  The release temperature is not stated; enzyme activity (0.192 ± 0.006 U/mg, pNPP, pH 5.7) was measured at room
  temperature.
- Sampling times: 0, 1, 4, 24, 32, 48, 56, 72 and 80 h.

## The release data

Each enzyme level has nine means with SD; the individual replicates are not deposited. The sheet also holds 1000-point
curves on a 0-80 h grid. They are display smoothings, not data: the 10 mU/mL curve falls to 12.8 µM at 80 h where
the measured mean is 14.1 µM. They are excluded from all analysis.

**Mass balance.** 6 mg particles × 11.13 wt % P = 21.56 µmol P. If all of it were free and equilibrated
across the membrane (1.03 L), the dialysate would read 20.93 µM; on a 1 L basis 21.56 µM.
Fractions below use the equilibrated basis; the 1 L basis lowers every fraction by about 3 % of its value.

**Noise and baseline.** The enzyme-free control stays between -0.62 and 0.44 µM
(SD of its means 0.38 µM). All four levels read below zero at 1 h, and the 0 and 0.1 mU/mL levels again at
4 h, while every t = 0 value is about 0.1 µM with a much smaller SD. Values at or below 1 h are treated as baseline,
and a detection level of about 1 µM (three times the control SD) is assumed.

**Plateau.** The 48-80 h means are 13.40 µM at 1 mU/mL and 13.63 µM at 10 mU/mL,
64.0% and 65.1% of total P. The tenfold change in enzyme leaves the final
extent unchanged, so the extent is set by the particles, not by the enzyme dose; this agrees with the paper's 65 wt %.
At 0.1 mU/mL release is still rising at 80 h (10.91 µM, 52.1% of total P).

**Curve shape.** The shape, not only the speed, changes with enzyme activity (figure, panel a):

| Enzyme (mU/mL) | Interval rates, µM/h (from 4 h on) | Shape |
|---|---|---|
| 0.1 | 0.080 (4-24 h) rising to 0.260 (72-80 h) | accelerating, sigmoidal onset |
| 1 | 0.24-0.33 up to 48 h, then about 0 | near-linear, abrupt plateau |
| 10 | 1.60 over 0-4 h, 0.23 (4-24 h), then about 0 | fast, saturating |

A single empirical rate law with fixed shape (zero- or first-order) cannot describe all three.

**Time scale versus activity.** The time to reach half of the shared plateau (6.76 µM), by linear
interpolation, is 63.2 h at 0.1 mU/mL (between 56 and 72 h),
25.7 h at 1 mU/mL (24-32 h) and 5.1 h at 10 mU/mL (4-24 h).
On log-log axes the slope is −0.55, not −1: a hundredfold increase in activity shortens the release time about
12-fold. The 10 mU/mL value is the least certain
because its crossing falls in the long 4-24 h sampling gap.

**Enzyme capacity.** One unit hydrolyses 1 µmol pNPP per minute, so the cassette's activity could at most liberate
0.18, 1.8 and 18 µmol P per hour at the three levels. Releasing half of the plateau amount would then take
38.7, 3.9 and 0.39 h.
The observed times are 1.6, 6.7 and
13 times longer. At 0.1 mU/mL release runs close to the enzyme's turnover
limit; at higher activity another step limits it. Candidates are access of the enzyme to TPP inside the particles,
transport through the dialysis membrane, and a lower turnover on TPP than on pNPP. This is an order-of-magnitude bound,
since the unit is defined on pNPP, not TPP.

![Release overview](../figures/fig1_release_data.png)

**Figure.** (a) Phosphate in the dialysate (mean ± SD, n = 3 experiments per the paper) at four acid phosphatase
activities; right axis, % of total particle P. (b) Time to half of the shared plateau versus activity; bars span the
sampling interval containing the crossing. Solid line, slope −1 (rate proportional to activity) through the 1 mU/mL
point; dashed line, the enzyme-capacity limit.

Tables: `data/processed/p_release_tidy.csv`, `data/processed/model_free_timescales.csv`

## Particle data

The DLS distributions of the retentate (intensity-weighted, so large aggregates dominate) change little at 0 and
1 mU/mL: geometric means span 216-325 nm in the control
over 72 h, which sets the noise. At 10 mU/mL the 72 h geometric mean rises to 505 nm with
12.3% of intensity above 1 µm; at 50 mU/mL it reaches 1059 nm
with 77.5% above 1 µm. Zeta potential rises from about 15 to 23-25 mV within 24 h
at 1 and 10 mU/mL and stays between 9 and 12 mV without enzyme. With three time points per level these data can support
a qualitative link between released fraction and particle disintegration, not a regression.

Tables: `data/processed/dls_retentate_summary.csv`, `data/processed/zeta_retentate.csv`

## Which kinetic models are defensible

F = fraction of total P released, from the equilibrated mass balance.

| Model | Equation | Premise | Premise met here? | Usable points (0.1 / 1 / 10 mU/mL) | Role in Stage 3 |
|---|---|---|---|---|---|
| Zero-order | F = k₀t | constant rate, e.g. enzyme saturated with substrate | 0.1 and pre-plateau 1 only | 9 / 5 (to 48 h) / 4 | fit on pre-plateau windows |
| First-order | F = F∞(1 − e^(−kt)) | rate proportional to remaining releasable P | plausible at 10 | 9 / 9 / 9 | fit all |
| Higuchi | F = k_H t^(1/2) | diffusion of dispersed solute from a non-degrading film into a perfect sink | no: release is enzymatic and stops at a chemistry-set plateau | 9 / 9 / 9 | benchmark only, flagged as physically inappropriate |
| Korsmeyer-Peppas | F = k tⁿ, F ≤ 0.6 | diffusion from non-swellable devices | no; n is a shape descriptor only | 6 / 3 / 2 | 0.1 and 1 only; 10 has too few points |
| Weibull | F = F∞(1 − exp(−(t/τ)^b)) | empirical | yes, as a descriptor (b > 1 sigmoidal) | 9 / 9 / 9 | main empirical comparator |
| Enzyme + membrane (proposed) | Michaelis-Menten hydrolysis of an accessible P pool, first-order membrane transfer | mechanistic | to be tested | 27 jointly | global fit across activities |

## Optimisation

No formulation variable was varied, and enzyme activity is set by the plant and soil, not by the chemist. A
formulation optimisation would have to extrapolate from a single formulation and is not attempted. In its place,
Stage 3 will fit how the release time depends on activity and invert it: which rhizosphere activity gives a chosen
release window, with its uncertainty, and how sensitive the answer is to the model's parameters.

## Decisions carried into Stage 3

1. Basis for fractions: total P from ICP-MS over 1.03 L (the 1 L basis is reported as a check).
2. Points at t ≤ 1 h are kept as measured; fits are repeated without the 1 h point.
3. Weighted least squares with each SD floored at the control noise (0.38 µM), so that the tiny t = 0 SDs
   do not dominate; unweighted fits as a check.
4. Model comparison by AICc with RMSE, MAE and R², plus residual plots; parameter intervals by profile likelihood or
   parametric bootstrap.
5. Calibration and validation separated: global models are calibrated on 1 and 10 mU/mL and then predict 0.1 mU/mL.

## Points to raise with the authors

1. The zeta-potential workbook contains a 200 mU/mL series (−1.5 mV at 72 h) that the paper does not describe,
   while the DLS figure uses 50 mU/mL.
2. A free-phosphate control through the dialysis membrane would give the membrane time constant.
3. The individual replicate curves would allow fits with proper replicate variance.
