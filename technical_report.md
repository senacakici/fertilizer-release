# Kinetic modelling of enzyme-triggered phosphorus release from lignin/TPP nanofertilizers

Sena Çakıcı · AGRIPOLYS doctoral position, KTH · December 2026 · [GitHub repository URL]

## Summary

Lignin nanoparticles cross-linked with sodium tripolyphosphate (TPP) release orthophosphate when acid phosphatase, an enzyme secreted by phosphate-starved roots, cleaves the cross-links [1]. The source study shows release curves at four enzyme activities but fits no kinetic model. Re-analysing the deposited data [2], we find that (i) the released fraction levels off at about 65 % of total phosphorus whatever the enzyme activity, while the rate depends on it; (ii) a 100-fold increase in activity shortens release only about 12-fold, and a rate proportional to activity is rejected (ΔAICc ≈ 50); (iii) of the models tested, an enzymatic step in series with an enzyme-independent step (half-time ≈ 14 h) fits best. This is the best mathematical description, not a demonstrated mechanism; a model-free bound argues against the membrane as the slow step, whose physical nature is untested. No model extrapolates reliably from three activities.

## 1. Data and methods

**Data.** Phosphate outside a 10 kDa dialysis cassette at 0, 0.1, 1 and 10 mU mL⁻¹ acid phosphatase: means and SDs of triplicate experiments at nine times, 0–80 h [1, 2]. Replicate curves are not deposited; 1000-point curves stored beside the data were excluded as non-data. F is the fraction of total particle P (6 mg × 11.13 wt % P = 21.56 µmol; 20.93 µM when fully released into 1.03 L).

**Models.** Zero-order, first-order, Higuchi, Korsmeyer–Peppas (F ≤ 0.6) and Weibull equations were fitted to each curve as benchmarks and shape descriptors only: their mechanistic readings assume diffusion from a non-swelling matrix or a monodisperse device under constant boundary conditions [3, 4], which enzymatic cleavage of disintegrating, polydisperse particles violates. Six global models with a shared plateau tested how the rate depends on activity E: ∝ E (G1); Michaelis–Menten (G2); ∝ E^α (G3); saturating in E, as for enzymes on insoluble substrates [8] (G4); an enzymatic step (k·E) in series with an enzyme-independent step (k_d) (G5); accessible plus opening pools (G6).

**Fitting and validation.** Weighted least squares (SD floored at the control noise, 0.38 µM); AICc [5]; residuals; refits without the 1 h point and unweighted; parametric bootstrap (1000 refits); prediction of each activity from the other two; a model-free membrane bound; numerical checks of the analytic solutions.

## 2. Results

**Without a model.** The 1 and 10 mU mL⁻¹ curves level off at 64 % and 65 % of total P [1]: a tenfold change in enzyme leaves the extent unchanged (Fig. 1a). Half of this plateau is reached after 63, 26 and 5 h at 0.1, 1 and 10 mU mL⁻¹, a log–log slope of −0.55 instead of −1 (Fig. 1b). Release is 1.6 times slower than the enzyme's maximum rate on its assay substrate allows at 0.1 mU mL⁻¹, but 6.7 and 13 times slower at 1 and 10 mU mL⁻¹, consistent with a second, enzyme-independent step at high activity. There is no burst.

![(a) Phosphate in the dialysate (mean ± SD, n = 3 experiments); right axis, % of total P. (b) Time to half of the shared plateau versus activity (bars: sampling interval containing the crossing); solid, slope −1 (rate ∝ activity); dashed, time needed at the enzyme's pNPP-based maximum rate.](../figures/fig1_release_data.png)

**Table 1.** Single-curve fits (n = 9 per curve): ΔAICc against the best model, shape descriptors, t50 (time to 50 % of total P).

| | 0.1 mU mL⁻¹ | 1 mU mL⁻¹ | 10 mU mL⁻¹ |
|----------------------------------------|----------------------|----------------------|----------------------|
| ΔAICc zero / first / Higuchi / Weibull | 1.4 / 10.0 / 14.1 / **0** | 13.5 / 7.7 / 13.7 / **0** | 26.0 / **0** / 12.9 / 6.4 |
| Weibull shape b | 2.3 ± 1.0 | 2.28 ± 0.40 | 1.15 ± 0.26 |
| Korsmeyer–Peppas n (points) | 1.89 ± 0.08 (6) | 1.12 (3) | not fitted (2) |
| t50 from data (h) | 78 | 38 | 21 |

**Single curves.** Higuchi trails the best model by 12.9–14.1 AICc units at every activity, and the shape turns from sigmoidal (Weibull b ≈ 2.3) to first-order (b ≈ 1) as activity rises; Korsmeyer–Peppas n > 1 can arise from a changing boundary condition alone [3].

**Table 2.** Global models (n = 27); intervals are 95 % parametric-bootstrap intervals.

| Model | k | RMSE (% P) | ΔAICc | Weight | Key parameter |
|--------------------------|-----|--------------|---------|---------|----------------------------------|
| G1 rate ∝ E | 2 | 11.3 | 49.9 | 0.00 | – |
| G2 Michaelis–Menten | 3 | 11.3 | 52.7 | 0.00 | reduces to G1 |
| G3 rate ∝ E^α | 3 | 7.1 | 3.4 | 0.13 | α = 0.34 (0.31–0.38) |
| G4 saturating enzyme | 3 | 7.1 | 10.5 | 0.00 | K_E = 0.34 mU mL⁻¹ |
| **G5 two-step** | 3 | 6.3 | **0** | **0.71** | k_d = 0.049 (0.041–0.058) h⁻¹ |
| G6 two-pool | 4 | 6.3 | 3.0 | 0.16 | accessible pool → 0: same as G5 |

**Global models.** Rate ∝ E is rejected, also without the 1 h point (ΔAICc 26) and unweighted (ΔAICc 32); G5 ranks first in all three settings (Fig. 2c). Two steps in series give a sigmoidal curve when their rates are similar (low activity) and a near first-order curve when the enzymatic step is fast, reproducing the change of shape (Fig. 2a).

![(a) Best single-curve fits (solid) and the two-step global fit (dashed). (b) Single-curve ΔAICc. (c) Global ΔAICc with all points, without the 1 h point, and unweighted. (d) Prediction of 0.1 mU mL⁻¹ by global models calibrated on 1 and 10 mU mL⁻¹.](../figures/fig2_kinetic_models.png)

**Validation.** G5 is the best model tested, not an adequate one: 7 of 27 points lie beyond 2 SD, it misses the fast early release at 10 mU mL⁻¹ (+20 % of total P at 4 h) and it overestimates the plateau (0.71 vs 0.65). The middle activity is predicted from the other two within 6.1–7.4 % RMSE, but extrapolation fails: calibrated on 1 and 10 mU mL⁻¹, the models predict 21–45 % release at 80 h for 0.1 mU mL⁻¹ (52 % observed; Fig. 2d). At 10 mU mL⁻¹, 48 % of the plateau amount had crossed the membrane by 4 h, which needs a membrane rate of at least 0.12–0.16 h⁻¹, 2.4–3.3 times k_d: if membrane transport is first order, the slow step is unlikely to be the membrane. Within the tested range, a half-plateau time of 24 h needs 0.6–1.1 mU mL⁻¹, and 48 h needs 0.14–0.21.

## 3. Discussion and conclusions

**Interpretation (hypotheses, not tested).** The two-step model fits best, but no experiment here or in [1] identifies its two steps. A constant extent suggests that particle chemistry caps release. One candidate: TPP is bound to lignin amines by P–N bonds [1] and phosphatases cleave P–O–P bonds from chain ends [6], so a TPP anchored by one P–N bond could free at most two of its three P atoms (66.7 %). The enzyme-independent step could be enzyme access to TPP in a network that swells and breaks up as it is cleaved [1]; other readings are not excluded.

**Literature.** The results agree with [1] on the absence of release without enzyme, the plateau and particle disintegration, but release is sub-linear, not proportional, in activity. Higuchi and Korsmeyer–Peppas parameters should not be read mechanistically here [3, 4], dialysis can distort kinetics [7, 10], and enzyme saturation on insoluble substrates [8] gives sub-linear scaling but fits less well.

**Strengths and weaknesses.** The mass balance matches [1], the rejection of proportionality is robust, and one script reproduces every number from public data. But only means exist, for one formulation at three activities with a 4–24 h gap; the best model misfits and does not extrapolate; membrane rate and TPP turnover are unmeasured.

**Next experiments.** If the slow step belongs to the particle, a polymer chemist can tune it, through cross-link density or, in radical ring-opening polymers, the branching and side groups that set hydrolysis rates [9]. A free-phosphate membrane control, activities of 0.03–30 mU mL⁻¹ sampled at 2, 8 and 12 h, two particle sizes or cross-link densities, and ³¹P NMR of the plateau retentate would test these hypotheses.

## References

<small>
[1] Boarino et al., *Biomacromolecules* 2026, 27, 3176–3187, doi:10.1021/acs.biomac.5c02594 ·
[2] Boarino et al., source data, Zenodo 2026, doi:10.5281/zenodo.19659130 ·
[3] Ritger, Peppas, *J. Control. Release* 1987, 5, 23–36, doi:10.1016/0168-3659(87)90034-4 ·
[4] Siepmann, Peppas, *Int. J. Pharm.* 2011, 418, 6–12, doi:10.1016/j.ijpharm.2011.03.051 ·
[5] Hurvich, Tsai, *Biometrika* 1989, 76, 297, doi:10.1093/biomet/76.2.297 ·
[6] Huang et al., *Environ. Sci. Technol.* 2018, doi:10.1021/acs.est.7b04553 ·
[7] Lombardo et al., *Int. J. Pharm.* 2021, 609, 121215, doi:10.1016/j.ijpharm.2021.121215 ·
[8] Kari et al., *ACS Catal.* 2017, 7, 4904–4914, doi:10.1021/acscatal.7b00838 ·
[9] Mousa et al., *Polym. Chem.* 2023, doi:10.1039/d3py00630a ·
[10] Modi, Anderson, *Mol. Pharm.* 2013, doi:10.1021/mp400154a.
References [5], [8] and [10] were not read in full.
</small>
