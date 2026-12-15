# Stage 1: literature review for the fertilizer-release project

## Background

### The question this project asks

Lignin nanoparticles cross-linked with sodium tripolyphosphate (TPP) release orthophosphate when acid phosphatase,
an enzyme that plant roots secrete under phosphate starvation, cleaves the TPP cross-links
([Boarino 2026](https://doi.org/10.1021/acs.biomac.5c02594)). The authors showed that release needs the enzyme and
grows with its activity, and that the particles feed *Arabidopsis thaliana* under phosphate deficiency. They did not
fit kinetic models to the release curves. This project asks what the published curves say quantitatively: which rate
law describes them, how the release time scale scales with enzyme activity, and what limits release.

### Enzyme-triggered phosphorus release

Release in this system is a chemical reaction, not dissolution of a stored salt, and that changes which models are
meaningful. In the source study, phosphate appears in the dialysate only when acid phosphatase is present, its rate
rises with enzyme activity across 0.1-10 mU/mL (levels the authors chose to resemble rhizosphere activity, citing
[Tarafdar 1987](https://doi.org/10.1007/bf00640630) (not read in full)), and the 1 and 10 mU/mL experiments level off
near 14 µM, which the authors equate with 65 wt % of the particles' phosphorus; DLS, zeta potential and AFM show
the particles swelling and breaking up as cross-links are cut ([Boarino 2026](https://doi.org/10.1021/acs.biomac.5c02594)).
How phosphatases cut condensed phosphates is known from work on linear polyphosphates: acid phosphatase (potato) and
alkaline phosphatase removed one terminal orthophosphate per step, rates depended on the number of chain ends rather
than on chain length, Ca²⁺ slowed hydrolysis, and no rate law was fitted
([Huang 2018](https://doi.org/10.1021/acs.est.7b04553)). That study did not test tripolyphosphate itself and ran acid
phosphatase at pH 7 rather than near its optimum, so its rates do not transfer directly to pH 5.7. A later synthesis
by the same group reports that phosphatases differ in preference between phosphate monoesters and phosphoanhydrides
([Wan 2022](https://doi.org/10.1016/j.scitotenv.2022.155187) (not read in full)). Terminal-wise cleavage matters for
interpreting the plateau: a TPP anchored to lignin through one P-N bond could free at most two of its three
phosphorus atoms by P-O-P hydrolysis. That is a hypothesis for later testing, not a finding of any paper read here.

## Modelling and measurement

### Kinetic modelling practice

Mechanistic models exist for coated fertilizer granules, whereas the nanoparticle and hydrogel fertilizer studies
examined here describe release with empirical equations. For polymer-coated granules, Shaviv and
co-workers derived a diffusion model with three stages (an initial lag, a near-constant release while the core concentration
stays constant, and a decaying phase once it falls) ([Shaviv 2003](https://doi.org/10.1021/es011462v) (not read in full)).
Review work on coated and lignin-based fertilizers covers materials more than modelling
([Kassem 2024](https://doi.org/10.1016/j.pmatsci.2024.101269) (not read in full);
[Chen 2020](https://doi.org/10.1002/cssc.202000455) (not read in full)), and stimuli-responsive nanofertilizers,
enzyme-responsive ones in particular, are still few ([Shen 2023](https://doi.org/10.1016/j.eehl.2023.07.005) (not read in full)).
A recent aminated-lignin hydrogel for struvite delivery illustrates common practice: zero-order, first-order, Higuchi
and Korsmeyer-Peppas models were ranked by R² alone, release was normalised to its own maximum, and mechanism was
read from the fitted exponent ([Khan 2025](https://doi.org/10.1002/gch2.202500288)).

The pharmaceutical literature sets rules that this practice skips. The power law Mt/M∞ = ktⁿ was derived as an
extension of the short-time solution of Fick's law under perfect-sink conditions and holds only for the first 60 % of
release; for Fickian release its exponent is 0.50 for slabs, 0.45 for cylinders and 0.43 for spheres, and a pure
square-root-of-time law fits only the first 10-15 % of release from a sphere ([Ritger 1987](https://doi.org/10.1016/0168-3659%2887%2990034-4)).
The same paper shows two limits that bear directly on nanoparticle data: a particle-size distribution shifts the exponent
(to 0.30 for one broad mixture), so no mechanistic limits can be set for polydisperse samples, and when the
concentration at the device surface changes with time, as in a dynamic experiment where solute accumulates in a
liquid reservoir, the power law cannot describe the release correctly. Higuchi's equation rests on nine conditions, among them a large excess of dispersed drug over its
solubility, perfect sink, one-dimensional diffusion with constant diffusivity and a matrix that neither swells nor
dissolves; release systems are grouped as diffusion-, swelling- or chemically controlled, and applying the equation
outside its assumptions is a recognised misuse ([Siepmann 2011](https://doi.org/10.1016/j.ijpharm.2011.03.051);
[Siepmann 2012](https://doi.org/10.1016/j.jconrel.2011.10.006) (not read in full)). Release from the lignin/TPP
particles is chemically controlled, occurs from polydisperse nanoparticles that disintegrate, and is measured in a
finite reservoir across a membrane, so it violates the premises of both equations. The Weibull function fits whole
curves, and its shape exponent b has been linked to transport mechanism (b ≤ 0.75 Fickian, 0.75-1 combined, above 1
complex) ([Papadopoulou 2006](https://doi.org/10.1016/j.ijpharm.2005.10.044) (not read in full)); those thresholds come
from diffusion simulations and do not carry over to reaction-controlled release. For choosing between models,
nonlinear fitting with information criteria is established ([Costa 2001](https://doi.org/10.1016/s0928-0987%2801%2900095-1) (not read in full);
[Zhang 2010](https://doi.org/10.1208/s12248-010-9185-1) (not read in full)), and with nine points per curve the
small-sample correction AICc is required ([Hurvich 1989](https://doi.org/10.1093/biomet/76.2.297) (not read in full)).
Enzymes acting on an insoluble substrate can saturate the accessible surface sites, so that the rate stops rising in
proportion to enzyme concentration; an inverse Michaelis-Menten treatment, with the roles of enzyme and substrate
swapped, has been proposed for such interfacial reactions ([Kari 2017](https://doi.org/10.1021/acscatal.7b00838) (not read in full)).

### What a dialysis set-up measures

The released phosphate was measured outside a 10 kDa dialysis cassette, so each curve is enzymatic release convolved
with membrane transport. When free drug crosses the membrane slowly, dialysis hides a burst: retinoic acid that was
80 % released from PLGA nanocapsules at 1 h by a separate-and-sample method appeared as 5 % by dialysis, and free and
encapsulated drug gave the same dialysis curves, so the membrane, not the carrier, set the measured rate
([Lombardo 2021](https://doi.org/10.1016/j.ijpharm.2021.121215)). Mechanism-based corrections for dynamic dialysis
have been proposed ([Modi 2013](https://doi.org/10.1021/mp400154a) (not read in full)), and sink conditions and
membrane binding are recurrent sources of error ([Abouelmagd 2015](https://doi.org/10.1021/mp500817h) (not read in full)).
Orthophosphate is small and hydrophilic, so the delay is likely shorter than for retinoic acid, but the source study
reports no free-phosphate control, so the membrane time constant is unknown.

## Relevance and gaps

### Link to the Malmström group

The KTH position asks for radical polymerization methods that set polymer architecture and degradation, and particles
for controlled release of small molecules such as fertilizers. The group's radical ring-opening polymerization (rROP)
work shows that architecture controls degradation: poly(2-methylene-1,3-dioxepane) with more branching hydrolysed
slightly more slowly than polycaprolactone, and a methyl side group slowed both chemical hydrolysis and
biodegradation markedly, while the paper reports curves without fitted kinetics
([Mousa 2023](https://doi.org/10.1039/d3py00630a)). rROP of cyclic ketene acetals is reviewed by
[Tardy 2017](https://doi.org/10.1021/acs.chemrev.6b00319) (not read in full), and degradable vinyl particles have been
made by aqueous emulsion copolymerization with a cyclic ketene acetal ([Galanopoulo 2023](https://doi.org/10.1039/d3py00040k) (not read in full)).
A kinetic framework that separates a trigger rate (here, an enzyme) from the accessible payload fraction carries over
directly to particles whose release is gated by ester hydrolysis.

### Gaps this project can fill

1. The source paper fits no kinetic model to its curves, so the scaling of release time with enzyme activity is
   described only qualitatively.
2. The lignin-fertilizer modelling example examined here ranked models by R² alone and normalised to the observed
   maximum; a comparison with AICc, residuals and a mass-balance normalisation is a methodological contribution.
3. The source study did not separate the dialysis membrane's contribution from the particles' release.

## Reference table

| Paper | Journal | DOI | Method | Data available | Use in this project | Read |
|---|---|---|---|---|---|---|
| Boarino et al. 2026, lignin/TPP P nanofertilizers | Biomacromolecules | 10.1021/acs.biomac.5c02594 | Synthesis, dialysis release with malachite green, DLS, AFM, plant trial | Zenodo 10.5281/zenodo.19659130 | Source of all release data | full |
| Huang et al. 2018, phosphatase hydrolysis of polyphosphates | Environ. Sci. Technol. | 10.1021/acs.est.7b04553 | Batch enzyme assays, ³¹P NMR | Figures and SI | Mechanism of P-O-P cleavage | full (accepted manuscript) |
| Wan et al. 2022, remineralization of complex phosphates | Sci. Total Environ. | 10.1016/j.scitotenv.2022.155187 | Synthesis of hydrolysis rates | Published rates | Enzyme substrate preference | snippet |
| Tarafdar and Jungk 1987, rhizosphere phosphatase | Biol. Fertil. Soils | 10.1007/bf00640630 | Soil enzyme assays | Paper | Realistic activity range | no |
| Shaviv et al. 2003, coated fertilizer model | Environ. Sci. Technol. | 10.1021/es011462v | Diffusion model, granules | Paper | Mechanistic CRF precedent | abstract |
| Khan et al. 2025, aminated lignin hydrogel struvite | Global Challenges | 10.1002/gch2.202500288 | Four empirical models, R² | Paper | Example of current practice | full (PMC) |
| Kassem et al. 2024, coated CRF review | Prog. Mater. Sci. | 10.1016/j.pmatsci.2024.101269 | Review | n/a | Context | no |
| Chen et al. 2020, lignin-based CRF review | ChemSusChem | 10.1002/cssc.202000455 | Review | n/a | Context | no |
| Shen et al. 2023, stimuli-responsive CRF review | Eco-Environ. Health | 10.1016/j.eehl.2023.07.005 | Review | n/a | Context | snippet |
| Ritger and Peppas 1987, power law | J. Control. Release | 10.1016/0168-3659(87)90034-4 | Fickian solutions, slab/cylinder/sphere/disc, polydispersity, variable boundary | n/a | Validity range of Korsmeyer-Peppas | full (PDF) |
| Siepmann and Peppas 2011, Higuchi | Int. J. Pharm. | 10.1016/j.ijpharm.2011.03.051 | Review of derivation | n/a | When Higuchi is a misuse | full (PDF) |
| Siepmann and Siepmann 2012, diffusion models | J. Control. Release | 10.1016/j.jconrel.2011.10.006 | Review | n/a | Mechanistic alternatives | no |
| Papadopoulou et al. 2006, Weibull | Int. J. Pharm. | 10.1016/j.ijpharm.2005.10.044 | Monte Carlo and data fits | Paper | Meaning of Weibull b | abstract |
| Costa and Sousa Lobo 2001, dissolution models | Eur. J. Pharm. Sci. | 10.1016/s0928-0987(01)00095-1 | Review | n/a | Model comparison practice | no |
| Zhang et al. 2010, DDSolver | AAPS J. | 10.1208/s12248-010-9185-1 | Software, model library | Free program | Fitting and AIC practice | snippet |
| Hurvich and Tsai 1989, AICc | Biometrika | 10.1093/biomet/76.2.297 | Statistics | n/a | Small-sample model selection | no |
| Kari et al. 2017, inverse Michaelis-Menten | ACS Catal. | 10.1021/acscatal.7b00838 | Interfacial enzyme kinetics, cellulases | Paper | Rationale for a saturating-enzyme model | abstract |
| Lombardo et al. 2021, NanoDis vs dialysis | Int. J. Pharm. | 10.1016/j.ijpharm.2021.121215 | Release-method comparison | Paper | Dialysis artefact | full (PMC) |
| Modi and Anderson 2013, dynamic dialysis | Mol. Pharm. | 10.1021/mp400154a | Mechanistic dialysis model | Paper | Correcting membrane transport | no |
| Abouelmagd et al. 2015, release-test pitfalls | Mol. Pharm. | 10.1021/mp500817h | Method comparison | Paper | Sink conditions | snippet |
| Mousa et al. 2023, rROP branched polyesters (Malmström) | Polym. Chem. | 10.1039/d3py00630a | rROP, hydrolysis, OECD 301D | Figures | Link to KTH project | full (publisher HTML) |
| Tardy et al. 2017, rROP review | Chem. Rev. | 10.1021/acs.chemrev.6b00319 | Review | n/a | Polymer chemistry context | no |
| Galanopoulo et al. 2023, degradable PMMA latex | Polym. Chem. | 10.1039/d3py00040k | Emulsion rROP | Paper | Degradable particles by rROP | abstract |

The "Read" column records how far each paper was read for this stage; citations marked (not read in full) in the text
rest on an abstract, a search snippet or nothing beyond the bibliographic record.
