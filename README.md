# How fast does a plant enzyme release phosphorus from a lignin nanofertiliser?

**Sena Çakıcı**

## In brief

Plants need phosphorus, but fertiliser often releases it at the wrong time. One idea is to lock phosphorus inside
tiny particles that open only when they meet an enzyme that hungry roots produce. This project used published data on
such particles to ask three questions:

1. **Does more enzyme release more phosphorus, or only release it faster?**
   Faster. At the two higher enzyme levels, release stopped at about the same point: 64–65 % of the phosphorus.
   Without enzyme, there was practically no release.
2. **Does ten times more enzyme make release ten times faster?**
   No. With 100 times more enzyme, release was only about 12 times faster.
3. **What could explain this?**
   The data fit best with two steps in a row: one that depends on the enzyme and one that does not. This is a
   mathematical description; the physical process behind it has not been proven.

**The main message:** the enzyme acts as a switch and also affects the speed, but adding more of it helps less and
less. Something else, possibly in the particle itself, also seems to limit the speed. If so, the particle's design
could be used to control release.

No new laboratory experiments were done. All data come from one published study (Boarino et al. 2026).

## Background

**Lignin** is a natural material that makes wood stiff, and a by-product of paper production. In the original study,
it was formed into nanoparticles (particles far thinner than a hair) held together by **TPP** (tripolyphosphate), a
small molecule that contains phosphorus. TPP therefore does two jobs: it holds the particle together and it is the
fertiliser.

When a plant lacks phosphorus, its roots release an enzyme called **acid phosphatase**. This enzyme cuts TPP and sets
phosphate free, the form of phosphorus that plants can take up. In principle, the particle then feeds the plant when
the plant asks for it.

The original study measured this release at four enzyme levels but did not describe it with a mathematical model. This
project adds that step, because a model can show what controls the speed.

| Term | Meaning in this project |
|---|---|
| Enzyme activity (mU/mL) | How much working enzyme is present; the levels tested were 0, 0.1, 1 and 10 |
| Release | The share of all phosphorus in the particles that has come out |
| Plateau | The level at which release stops rising |
| Time to half of the plateau | The time needed to reach half of that final level; used here to compare speeds |
| Kinetic model | An equation that describes how release changes with time |

## What was done

1. **Collected the data.** The published measurements cover four enzyme levels at nine times, from 0 to 80 hours. Each
   value is the average of three experiments.
2. **Converted the values to a share of the total phosphorus,** so that all curves can be compared directly.
3. **Compared the speeds without any model,** using the time to half of the plateau.
4. **Tested equations.** Five standard release equations were fitted to each curve, and six models were fitted to all
   enzyme levels together. A statistical score that penalises unnecessary complexity was used to choose between them.
5. **Checked the reliability of the findings:** the fits were repeated with different settings, and each enzyme level
   was predicted from the other two.

## Results

![Phosphorus release at three enzyme levels, and how the speed depends on the enzyme](figures/fig_summary.png)

*Left: phosphorus released over time at three enzyme levels; symbols are measurements with their spread, lines are the
two-step model. Right: time to half of the plateau; lower means faster. The dotted line shows what would be expected if
ten times more enzyme made release ten times faster. The vertical bars show the time between the two measurements
around each point.*

### 1. The enzyme starts the release and sets its speed, but not the final amount

| Enzyme activity | Time to half of the plateau | Released after 80 hours |
|---|---|---|
| 0 mU/mL | no release | about 0 % |
| 0.1 mU/mL | 63 hours | 52 %, still rising |
| 1 mU/mL | 26 hours | 63 % |
| 10 mU/mL | about 5 hours | 67 % |

At 1 and 10 mU/mL, release levelled off at an average of 64–65 %. About one third of the phosphorus stayed behind
during the test. The value of 5 hours is the least certain, because no measurements were made between 4 and 24 hours.

### 2. More enzyme helps less and less

If the speed simply followed the amount of enzyme, 100 times more enzyme would make release 100 times faster. It was
only about 12 times faster. Models that assume a simple proportional link fit the data clearly worse, whichever
fitting settings were used.

### 3. A two-step model describes the data best

In the best model, the enzyme first does its work, and then a second, slower step follows that does not depend on the
enzyme. This second step has a half-time of about 14 hours. When there is little enzyme, the first step is slow; when
there is plenty, the second step sets the pace.

- The model received 71 % of the statistical support among the six models tested. It is the best of these, not a
  perfect one: it underestimates the early release at the highest enzyme level.
- The second step is probably not caused by the membrane used in the experiment, since phosphate crossed it faster
  than that.
- One possible explanation is that the enzyme needs time to reach the TPP inside the particle. This is an idea to
  test, not a result.

### 4. Common release equations should be used with care

Equations such as Higuchi and Korsmeyer–Peppas are often used to explain how a substance leaves a particle. They assume
that the particle stays intact, but these particles fall apart as the enzyme works. The Higuchi equation fitted
poorly at every enzyme level. The others can describe the shape of a curve, but not its cause.

### 5. The models cannot predict untested enzyme levels reliably

When the lowest enzyme level was left out, the models predicted 21–45 % release after 80 hours, while the measured
value was 52 %. Predicting the middle level from the other two worked better, with a typical error of 6–7 percentage
points. The models should therefore be used only within the tested range.

## What the results do not show

- **They do not prove how the particle releases phosphorus.** The two steps are a mathematical description.
- **They do not show what happens in soil or with living plants.** The data come from a laboratory test in liquid.
- **They rest on few data:** one type of particle, three active enzyme levels, and only averages and spreads instead
  of the individual experiments.
- **Some quantities were not measured,** including the exact speed of the membrane and how fast the enzyme cuts TPP
  itself.

## Why it matters and what comes next

A fertiliser that releases phosphorus when roots ask for it could reduce waste. If the slow step does belong to the
particle, its speed could be adjusted through the design of the material, which is the link to AGRIPOLYS. The next
experiments should:

- measure how fast free phosphate crosses the membrane on its own;
- test more enzyme levels, from 0.03 to 30 mU/mL, and add measurements at 2, 8 and 12 hours;
- compare particles of different sizes or with different amounts of cross-linking;
- find out in what form the remaining third of the phosphorus stays in the particles.

## Read more

- [One-page summary](reports/research_summary.pdf)
- [Technical report](reports/technical_report.pdf), with methods and statistics
- [Notebook](notebooks/fertilizer_release_analysis.ipynb), with code and results together
- [Detailed notes](docs/): literature, data and modelling

---

## For technical readers

<details>
<summary><b>Model comparison</b></summary>

All models were fitted to 27 points with one shared plateau. E is the enzyme activity. A lower RMSE (typical error) and
a lower ΔAICc are better.

| Model | Parameters | RMSE (% of total P) | ΔAICc | Akaike weight |
|---|---|---|---|---|
| G1 rate ∝ E | 2 | 11.3 | 49.9 | 0.00 |
| G2 Michaelis–Menten | 3 | 11.3 | 52.7 | 0.00 |
| G3 rate ∝ E^α (α = 0.34) | 3 | 7.1 | 3.4 | 0.13 |
| G4 saturating in E | 3 | 7.1 | 10.5 | 0.00 |
| **G5 two-step (enzymatic → enzyme-independent)** | 3 | 6.3 | **0** | **0.71** |
| G6 two-pool (reduces to G5) | 4 | 6.3 | 3.0 | 0.16 |

For G5, k = 0.18 mL mU⁻¹ h⁻¹ and k_d = 0.049 h⁻¹. In this model, 7 of the 27 points lie more than 2 SD from the curve,
and the plateau is overestimated (0.71 against 0.65). The full methods are in the
[technical report](reports/technical_report.pdf).

</details>

<details>
<summary><b>Run the analysis again</b></summary>

The analysis was checked with Python 3.13 and the package versions in `requirements.txt`.

**1. Get the data.** The original files are not included here, because their Zenodo record states no licence. Download
them from [doi:10.5281/zenodo.19659130](https://doi.org/10.5281/zenodo.19659130) and unzip them so that this file
exists:

```
data/raw/Zenodo/Figure 4_P release/Figure 4B_P release.xlsx
```

More details are in [`data/raw/README.md`](data/raw/README.md).

**2. Run the scripts.**

```bash
python -m venv .venv && source .venv/bin/activate      # Windows: .venv\Scripts\activate
pip install -r requirements.txt
python run_analysis.py        # all tables and figures (about 10 seconds); or add --zenodo PATH/TO/Zenodo
jupyter nbconvert --to notebook --execute --inplace notebooks/fertilizer_release_analysis.ipynb
```

If the data are in another folder, set `ZENODO_DIR` before running the notebook. The simulations use a fixed seed, so
a rerun gives the same numbers. The reports are built with `reports/build_reports.sh` (pandoc and XeLaTeX).

</details>

<details>
<summary><b>Folder structure</b></summary>

| Path | Content |
|---|---|
| `data/raw/` | Instructions for downloading the original data |
| `data/processed/` | Cleaned release data and particle measurements |
| `data/results/` | Result tables behind the numbers in this README |
| `src/release_kinetics/` | Analysis code |
| `run_analysis.py` | One script that runs the whole analysis |
| `figures/` | Figures |
| `notebooks/` | Executed notebook |
| `reports/` | Technical report and one-page summary |
| `docs/` | Detailed notes for each stage |

</details>

## Data, licence and citation

- **Original study:** Boarino et al. *Biomacromolecules* 27, 3176–3187 (2026).
  [doi:10.1021/acs.biomac.5c02594](https://doi.org/10.1021/acs.biomac.5c02594).
- **Data:** [doi:10.5281/zenodo.19659130](https://doi.org/10.5281/zenodo.19659130). The record states no licence, so
  the original files are not redistributed. The tables in `data/processed/` and `data/results/` are calculated from
  them; please cite the original study when using them.
- **Code:** MIT licence ([`LICENSE`](LICENSE)). To cite this project, use [`CITATION.cff`](CITATION.cff).
