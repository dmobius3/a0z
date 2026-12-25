# Correction, 24 December 2026

**Paper:** B. Shatto, "Epoch-Dependent Acceleration Scale from Bounded Topology: Predictions for High-Redshift Galactic Dynamics" (2026)
**Applies to:** the paper and code in this repository, release v1.2.0 ([10.5281/zenodo.20045115](https://doi.org/10.5281/zenodo.20045115)), and the SSRN text (abstract 6933958). Section, table and figure numbers follow the PDF in `paper/`.

**Unchanged:** the prediction $a_0(z) = a_0(0) E(z)$, its five scalings, and every threshold in Table 5.1.

**Corrected:**

1. The dark matter figures for lensing don't follow from the relation the paper cites. They also depend strongly on how much of a galaxy is gas, which the paper doesn't say.
2. The KMOS3D comparison applied the far-out formula $V^4 = G M_b a_0$ at radii where it doesn't hold.
3. The mock galaxies in the KMOS3D test had a wrong selection cut and wrong velocity dispersions.

**Figures:** 3.1 and 4.1 still show the posted curves. Both captions call the framework's curves dashed. They are solid, and the dashed curves in Figure 3.1 are dark matter's. Figure 3.1's caption also describes several galaxy masses at 100 kpc. The figure shows one galaxy, $L^\ast$, against aperture at $z = 0$, 1 and 2. Two labels inside the figures use old numbers: "App B.1" in Figure 3.1 is Table B.4, and "Table 5" in Figure 3.2 is Table 3.5.

**Thresholds file, noted 25 December 2026:** `tables/table7.csv`, and `scripts/make_tables.py` which writes it, give the falsification thresholds of the code's first release, on 28 April 2026. They put falsification at $2\sigma$. Table 5.1 of the paper governs: $2\sigma$ is a reportable tension, and falsification takes $3\sigma$ in one channel, or mutually consistent $2\sigma$ failures across independent redshift bins or observables. Both files stay as they were deposited.

The recalculations below were made after the data were published. They are not registered tests.

## 1. Lensing: what dark matter predicts

*Sections 3.3, 5 and 6, Appendix B, Figure 3.1, Tables B.2 to B.4.*

The framework's 1.74 is the rise in $M_\text{dyn}/M_b$ from $z = 0$ to $z = 2$ at fixed baryonic mass, stars and gas together. For dark matter, the paper used an $L^\ast$ halo that shrinks from 1.5 to 0.7 × 10¹² M☉ and cited [Moster et al. 2013](https://arxiv.org/abs/1205.5807). That relation gives the halo for a mass in stars, so the answer depends on how the galaxy's 6 × 10¹⁰ M☉ divides:

- **All stars, no gas:** the halo goes from 3.0 to 3.3 × 10¹² M☉.
- **With gas, as estimated for star-forming galaxies:** the stars go from 5.1 to 1.8 × 10¹⁰ M☉, and the halo from 2.1 to 1.2 × 10¹² M☉.

Rise in $M_\text{dyn}/M_b$ at 100 kpc, $z = 2$ over $z = 0$, at fixed baryonic mass. The framework gives 1.74 in every row.

| Galaxy | Posted | No gas, cited relation | No gas, three relations | With gas, cited relation | With gas, three relations |
|---|---|---|---|---|---|
| $\text{Sub-}L^\ast$, 1 × 10¹⁰ M☉ | 0.76 | 3.2 to 3.3 | 2.3 to 3.3 | 1.3 | 1.1 to 1.3 |
| $L^\ast$, 6 × 10¹⁰ M☉ | 0.98 | 1.8 to 1.9 | 1.4 to 2.1 | 1.1 to 1.2 | 0.9 to 1.3 |
| Giant, 1.5 × 10¹¹ M☉ | 1.13 | 2.5 | 1.1 to 2.9 | 0.6 to 0.7 | 0.4 to 0.7 |

The three relations are Moster et al., [Girelli et al. 2020](https://arxiv.org/abs/2001.02230) and [Behroozi et al. 2013](https://arxiv.org/abs/1207.6105). Each range also covers two concentration relations, [Duffy et al. 2008](https://arxiv.org/abs/0804.2486), which the paper cites, and [Dutton & Macciò 2014](https://arxiv.org/abs/1402.7073).

**The gas is an estimate.** Molecular gas follows [Tacconi et al. 2018](https://arxiv.org/abs/1702.01140) and atomic gas [Chowdhury et al. 2022](https://arxiv.org/abs/2212.06176), whose $z \approx 1$ level is kept at $z = 2$. The smallest galaxy, with under 10⁹ M☉ in stars at $z = 2$, stretches both: the estimate makes it 92 per cent gas. With half the gas, every figure falls between the two cases.

What follows:

- **Whether the framework's rise stands out depends on gas.** Without gas, dark matter's rise runs from 1.1 to 3.3, on both sides of 1.74. With the full gas estimate it runs from 0.4 to 1.3, all below 1.74. With half of it, the smallest galaxy is at 1.6 to 1.9, on both sides again.
- **Galaxies have to be matched in baryonic mass.** Section 5 states the prediction that way. If gas-rich galaxies are matched in stars instead, their gas grows and the framework's own rise falls to about 1.0, 1.2 and 1.3 for the three.
- **In all the halo models tried, dark matter's rise varies with galaxy mass.** The framework's far-out prediction doesn't, at fixed baryonic mass. Which galaxies rise most changes with the gas and the relation.
- **Appendix B.3's other figures are superseded.** At $L^\ast$, the posted 1.07, 0.98 and 0.92 at 30, 100 and 300 kpc become 1.3 to 2.1 without gas and 0.8 to 1.4 with it. At 100 kpc and $z = 2$, dark matter's $M_\text{dyn}/M_b$ was posted as 13.8 against the framework's 20.86. It becomes 27 to 40 without gas and 15 to 19 with it.

Two smaller points. The posted concentrations, 7.5, 5.0 and 3.5, also differ from Duffy et al., who give 6.0, 4.5 and 3.8 at those masses. And the far-out formula is close at these distances: with the radial acceleration relation in its place, the framework's rise at 100 kpc is 1.69 to 1.73.

These are masses inside a radius, from best-fit relations without their uncertainties. They are not lensing forecasts. At $z = 2$, $R_{200}$ is 53 to 93 kpc for the smallest galaxy and 93 to 151 kpc for $L^\ast$, so some halo profiles are carried past it.

## 2. KMOS3D: the formula at the measured radius

*Sections 3.1 and 4.1, Figure 4.1, Tables 4.1 and 4.2.*

The posted offsets come from $A(z)/A(0) = 1/E(z)$. That holds far out, where the acceleration is well below $a_0$. [Übler et al. 2017](https://arxiv.org/abs/1703.04321) measure near 2.2 disc scale lengths, and at their sample medians the acceleration there is about 2.5 $a_0$ at $z = 0.9$ and 3.5 $a_0$ at $z = 2.3$, with $a_0$ at today's value. Section 3.1's statement that the interpolating function cancels in the ratio holds only in the far-out limit.

The framework has no force law of its own, so this recalculation borrows the [radial acceleration relation](https://arxiv.org/abs/1609.05917) and applies it at the measured radius. Offsets are in dex of baryonic mass at fixed speed, against the local relation of Lelli et al. (2016) that the paper uses. Each range runs from the mass spread as a sphere to a thin disc.

| $z$ | Measured | Posted prediction | $a_0 \propto H(z)$, at the measured radius | Constant $a_0$, at the measured radius |
|---|---|---|---|---|
| 0.9 | −0.44 ± 0.04 | −0.23 | −0.20 to −0.32 | −0.12 to −0.24 |
| 2.3 | −0.27 ± 0.05 | −0.54 | −0.42 to −0.54 | −0.22 to −0.34 |

Joint mismatch, in σ. This is √χ²: the two misses weighted by their errors and, where the errors are independent, added in quadrature as in Table 4.1. It is not a calibrated significance.

| Error budget | Far-out formula, as posted | $a_0 \propto H(z)$ | Constant $a_0$ |
|---|---|---|---|
| Statistical only | 7.6 | 6.2 to 6.7 | 5.3 to 8.2 |
| + local baseline | 5.1 | 4.3 | 3.3 to 5.1 |
| + velocity correction | 2.9 | 2.4 | 1.8 to 2.8 |
| The same, baseline error shared by the two bins | 3.1 (not in the paper) | 2.6 | 1.9 to 2.7 |
| The same, both errors shared | 7.6 (not in the paper) | 6.1 to 6.2 | 4.4 to 4.7 |

What follows:

- **The mismatch in shape remains.** The framework predicts a larger offset at $z = 2.3$ than at $z = 0.9$, and the data show a smaller one. A constant $a_0$ has the same mismatch.
- **The size of the mismatch depends on the error budget.** Under the paper's widest budget it goes from 2.9σ to 2.4σ. That budget treats the added errors as independent between the two bins. The local baseline is one relation, so its error is shared by nature, which gives 2.6σ. If the velocity correction's error is shared too, neither can explain a change between the bins, and the mismatch is 6.1σ to 6.2σ. The posted 2.9σ, from the far-out formula in Table 5.1, stays on record.
- **KMOS3D separates the two laws less than the paper implies.** They differ by 0.08 and 0.20 dex at the measured radius, not 0.23 and 0.54.

The predictions use sample medians, and the measured offsets are the published fit. Averaging over independent log-normal spreads in size and speed, taken from Übler et al.'s Table 1, moves the predictions by up to 0.03 dex. A full test needs the individual galaxies and their shared errors.

## 3. KMOS3D: the mock galaxies

*Section 4.1 and `scripts/ubler_forward_model.py`.*

| Input | Posted | Source |
|---|---|---|
| Cut on $v_\text{rot,max}/\sigma_0$ | 4.4 | √4.4, about 2.1 (Übler et al. 2017) |
| Dispersion at $z = 0.9$ and 2.3, km/s | 49 and 70 | 30 and 49, medians of the sample tested (Übler et al. 2017, Table 1) |

The paper cites [Wisnioski et al. 2015](https://arxiv.org/abs/1409.6791) for the dispersions. That paper gives averages of 25 and 50 km/s for rotation-dominated discs, so both sets were run.

| Offsets at $z = 0.9$ and 2.3, dex | Joint best fit | Best fit to $z = 0.9$ alone |
|---|---|---|
| Measured | −0.44, −0.27 | −0.44, −0.27 |
| Posted inputs | −0.17, −0.43 | −0.29, −0.65 |
| Corrected, Übler dispersions | −0.17, −0.44 | −0.30, −0.76 |
| Corrected, Wisnioski dispersions | −0.17, −0.45 | −0.28, −0.77 |

As before, no combination of the four biases reproduces the measured pattern within the ranges tried. The test has two limits. Its galaxies are built from the far-out formula of item 2, and it recovers offsets with a slope of 4, where Übler et al. use 3.75. It doesn't rule out a velocity correction as the cause.

## Statements this replaces

| Where | Posted | Read instead |
|---|---|---|
| Abstract, Sections 5 and 6 | The 74 per cent lensing rise at $z = 2$ sets the framework apart from dark matter | At fixed baryonic mass, it stands above the dark matter estimates tried with the full gas estimate and among them without gas. In between, it depends on the galaxy |
| Abstract, Sections 1, 5 and 6 | Euclid lensing is the sharpest or cleanest test | A test still to come. It needs galaxies matched in baryonic mass and a dark matter lensing forecast for the same galaxies |
| Figure 3.1, Section 5, Appendix B.3 | Dark matter's 0.76, 0.98 and 1.13; the 37 percentage points; 1.52, 19 per cent and 1.78 | Superseded by item 1 |
| Appendix B.1 | The $L^\ast$ halos are consistent with Moster et al. and Duffy et al.; other relations preserve the mass and aperture dependence | They aren't, and other relations change which galaxies rise most |
| Section 3.1 | The interpolating function cancels in the ratio | Only far out |
| Sections 3.1 and 4.1 | KMOS3D is a quantitative test of $1/E(z)$ | It was measured where that formula doesn't hold |
| Section 4.1 | Predicted offsets of −0.227 and −0.540 dex | −0.20 to −0.32 and −0.42 to −0.54 at the measured radius |
| Abstract, Sections 4.1, 4.5 and 6 | 2.9σ tension with KMOS3D | 2.9σ with the far-out formula, 2.4σ at the measured radius, and 6.1σ to 6.2σ there if the added errors are shared |
| Section 4.1 | Cut of 4.4; mock offsets of (−0.29, −0.65) and (−0.17, −0.43) | √4.4; (−0.30, −0.76) and (−0.17, −0.44) |
| Section 4.1 | The pattern is not a velocity-correction artifact | The four biases tried don't produce it. Other corrections aren't ruled out |

## How to check

`check_correction.py` recomputes the corrected numbers from the published relations and this repository's own modules, in about half a minute:

```bash
PYTHONPATH=scripts python3 check_correction.py
```

`scripts/verify.py` passes on the posted numbers. It compares the code with the paper, and doesn't check inputs against their sources.
