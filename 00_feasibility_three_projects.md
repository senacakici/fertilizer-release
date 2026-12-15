# Feasibility of the three computational projects

Project numbers follow the original brief; the working order is 3, 1, 2.
Status: Stages 1-2 of the fertilizer project (Project 3) complete; Projects 1 and 2 checked for data sufficiency only.
Date of check: 14 December 2026. KTH application deadline for the AGRIPOLYS position: 31 December 2026.

## Project 3 (worked first): kinetic modelling of enzyme-triggered P release from lignin/TPP nanofertilizers

**Feasibility: medium-high for kinetic analysis, low for optimisation.**
The Zenodo record of [Boarino 2026](https://doi.org/10.1021/acs.biomac.5c02594) holds the phosphate-release data behind Figure 4B:
one nanoparticle formulation, four acid-phosphatase activities (0, 0.1, 1, 10 mU/mL), nine sampling times (0-80 h),
mean and SD of three experiments; raw replicates are not deposited. That is enough to compare kinetic models
and to quantify how the release time scale depends on enzyme activity, but each curve has only nine points, so
three-parameter models leave few degrees of freedom and global (shared-parameter) fits across activities are preferable.
No formulation variable (particle size, N/P ratio, cross-link density) was varied, so a formulation optimisation
cannot be fitted from these data. Enzyme activity is an environmental input, not a design variable; the defensible
substitute is a response curve of release time versus activity and its inverse (which rhizosphere activity gives a
target release window), plus a sensitivity analysis of a mechanistic model.

## Project 1 (worked second): machine learning on the PLGA microparticle dataset

**Feasibility: medium.** Checked in `mp_dataset_initial.xlsx` ([Bao 2025](https://doi.org/10.1038/s41597-025-04621-9)):
321 release curves from 113 publications (DOIs), 89 drugs, 4913 time points; median
13 points per curve; median 2 and at most 19 formulations per DOI, so a DOI-grouped split is possible.

| Target | Curves with data spanning the time (interpolation only) | DOIs |
|---|---|---|
| Release at day 1 | 321 | 113 |
| Release at day 7 | 308 | 106 |
| Release at day 30 | 128 | 50 |
| t50 (time to 50 %) | 321 | 113 |

Risks found in the data: polymer molecular weight is reported inconsistently (Mw missing for 40.8 % of curves,
Mn for 94.7 %, unspecified type for 60.4 %), PDI is missing for 96 % and cannot be used; 52 curves exceed 100 %
release at their maximum (digitisation or normalisation artefacts that need a stated rule); release-test conditions
(medium, temperature, agitation, method) are not in the dataset apart from the solubility-enhancer concentration,
which is a likely confounder between publications. The dataset paper itself reports weak linear correlations between
formulation descriptors and release. A modest, honestly validated R² under a DOI-grouped split is the realistic outcome.

## Project 2 (worked third): degradation-diffusion simulation of biodegradable particles

**Feasibility: high for the simulation, medium for validation.** The PLGA dataset already contains digitised release
curves from three mechanistic-modelling papers: [Siepmann 2004](https://doi.org/10.1016/j.jconrel.2004.01.011) (not read in full)
(5-fluorouracil, six particle sizes 28.5-78.2 µm), [Siepmann 2005](https://doi.org/10.1021/bm050228k) (not read in full)
(lidocaine, four formulations) and [Busatto 2018](https://doi.org/10.1016/j.ijpharm.2017.12.006) (not read in full)
(progesterone, three formulations). These give independent release data for a size-effect validation. Polymer
molecular-weight-versus-time data, needed to set a degradation rate constant independently of release, must come
from those papers themselves; whether they report it has not been checked yet. If they do not, the degradation rate
will be labelled an apparent, release-derived parameter, as the project rules require.

## Recommended sequence before the deadline

1. Fertilizer project: Stages 3-8 (model fitting, validation, figures, report, repository).
2. PLGA project: a compact version (day-1, day-7 and t50 targets, DOI-grouped validation).
3. Diffusion project: a working simulation with one validated size series, then extensions.
