# Enzyme-triggered phosphorus release from lignin nanoparticles

Sena Çakıcı · for Prof. Eva Malmström (AGRIPOLYS, KTH) · December 2026 · [email] · [GitHub URL]

**Why.** A controlled-release fertilizer should deliver nutrients when the plant needs them. Boarino et al. (2026) made lignin nanoparticles cross-linked with tripolyphosphate (TPP) that release phosphate only when acid phosphatase, an enzyme secreted by phosphate-starved roots, cleaves the cross-links [1]. They published release curves at four enzyme activities but fitted no kinetic model.

**What I did.** Using only their open data [2], I built a reproducible Python analysis: mass balance and data checks; five classical models per curve; six global models across enzyme levels, ranked by AICc, with bootstrap intervals and leave-one-level-out prediction; a model-free membrane bound; and the activity needed for a target release time. One script regenerates every number and figure.

**What I found.**

1. **The extent stays constant; the rate depends on the enzyme.** Release levels off at about 65 % of total phosphorus at both 1 and 10 mU mL⁻¹; without enzyme nothing is released.
2. **Release is sub-linear in enzyme activity.** 100 times more enzyme gives only about 12 times faster release; a rate proportional to activity is rejected (ΔAICc ≈ 50).
3. **Two steps in series fit best.** An enzymatic step followed by an enzyme-independent step (half-time ≈ 14 h) is the best mathematical description. A model-free bound argues that the slow step is not the membrane; that it is enzyme access to TPP in a swelling, disintegrating particle is a hypothesis not yet tested.
4. **Limits, stated plainly.** Only means at three activities and one formulation are available; the best model leaves systematic residuals and does not extrapolate to the lowest activity.

![](../figures/fig_summary.png)

**Figure.** (a) Phosphate released (mean ± SD, n = 3) with the two-step model (lines). (b) Time to half of the plateau versus enzyme activity (bars: sampling interval containing the crossing); dashed, two-step model; solid, power-law model; dotted, the slope expected if rate were proportional to activity.

**Relevance to AGRIPOLYS.** If the enzyme-independent step belongs to the material, it is the part polymer design controls: cross-link density, particle size and, for degradable polymers from radical ring-opening polymerization, the backbone, branching and side groups that set hydrolysis rates [3]. The analysis can be reused on any triggered particle.

**Proposed next step.** Degradable particles from radical ring-opening polymerization with cleavable cross-links, made at two cross-link densities or sizes; release measured at five or more trigger levels (enzyme activity or pH), sampled at 1–48 h without long gaps, with a free-solute membrane control and molar-mass loss followed alongside release. This tests the model directly: if the slow step is a material step, cross-link density should change it and leave the enzymatic step unchanged.

<small>
[1] Boarino et al., *Biomacromolecules* 2026, 27, 3176–3187, doi:10.1021/acs.biomac.5c02594 ·
[2] Source data, Zenodo 2026, doi:10.5281/zenodo.19659130 ·
[3] Mousa et al., *Polym. Chem.* 2023, doi:10.1039/d3py00630a
</small>
