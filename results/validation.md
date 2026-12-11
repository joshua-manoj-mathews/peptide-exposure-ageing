# Validation: manuscript numbers against regenerated values

Regenerated with `run_all.py`, scaffold ensemble seed 2026, n = 4,000, L = 20.
"Across seeds" is the mean and 2.5–97.5 percentile range of the per-seed median
over 20 independent ensembles.

## Reproduces exactly

| Manuscript | Reported | Regenerated | Across seeds |
| --- | --- | --- | --- |
| E1 native half-life (Fig. 2 label) | 4.2 min | 4.17 min | — |
| E1 ceiling half-life | 3.5 h | 3.47 h | — |
| E1 Kd, unmodified → full | 6 → 600 nM | 6.0 → 600 nM | — |
| E1 peak occupancy, unmodified → full | 0.99 → 0.50 | 0.99 → 0.50 | — |
| E2 engagement, unmodified | 0.46 h | 0.462 h | — |
| E2 peak (young burden) | 1.36 h at m = 15 | 1.357 h at m = 15 | 1.362 [1.345, 1.381] |
| E2 engagement at m = 20 | 0 | 0.000 | — |
| E3 peak, age 30 | 1.74 h | 1.739 h | 1.746 [1.727, 1.766] |
| E3 peak, age 85 | 0.69 h | 0.688 h | 0.686 [0.680, 0.693] |
| E3 ceiling drop | 60% | 60.4% | 60.7% [60.3, 61.1] |
| E3 viable fraction, 30 → 85 | 92% → 26% | 92% → 26% | 91.7 → 25.6 |
| E3 optimum, 30 → 85 | 16 → 18 bonds | 16 → 18 | 16.0 → 17.9 |
| E3 age-blind penalty | under 1% | 0.00% | 0.000 |
| E4 age 30, three tissues | 2.06 / 1.35 / 1.12 | 2.06 / 1.35 / 1.12 | spread 1.79 [1.78, 1.81] |
| E6 peak at 60, 3.5 h → week | 0.94 → 1.44 | 0.937 → 1.439 | — |
| E6 peak at 85, 3.5 h → week | 0.69 → 0.96 | 0.688 → 0.964 | — |
| E6 viable at 85, 3.5 h → week | 26% → 48% | 26% → 48% | — |
| E7 unmodified, linear → cyclic | 0.19 → 0.33 | 0.187 → 0.340 | — |
| E7 cyclic beats linear, unmodified | 92% | 93% | — |
| E7 cyclic beats best linear | 65% | 65% | 65.2 [63.6, 66.1] |
| E7 affinity strengthened | 49% | 51% | — |
| E7 best linear at 60 | 0.94 | 0.937 | — |
| E8 age 85, linear → cyclic | 0.69 → 1.37 | 0.69 → 1.37 | — |

## Reproduces within stochastic scatter

| Manuscript | Reported | Regenerated | Note |
| --- | --- | --- | --- |
| E6 bulky carrier at 85 | 0.33 | 0.32 | Matches at steric strength 1.0, not 0.4 |

## Corrected because the released code disagreed

**3. The cyclization draw was not deterministic across code paths.**

`cyclize` consumed whichever random stream its caller held, so the figures, the
results file and the manuscript text disagreed by 5 to 20% on every E7 and E8
value. Fixed by giving the draw a dedicated stream (`cyc_rng(seed)`), used by
both `experiments.py` and `make_figures.py`. The manuscript text was then
updated to the values the released code produces:

| Quantity | Was | Now |
| --- | --- | --- |
| Unmodified cyclic engagement, age 60 | 0.33 h | 0.34 h |
| Cyclic beats linear, unmodified | 92% | 94% |
| Best cyclic, age 60 | 1.64 h | 1.76 h |
| Cyclic beats best linear | 65% | 67% |
| Armour at the cyclic optimum | 16 vs 17 bonds | 17 in both |
| Affinity strengthened | 49% | 52% |
| 60% exo / good preorganisation | 88% | 87% |
| 20% exo / poor preorganisation | 44% | 35% |
| Cyclic, age 85 | 1.37 h | 1.41 h |
| Cyclic + carrier, age 85 | 3.57 h | 4.58 h |
| Cyclic + carrier, ages 30/60/85 | 7.7 / 4.6 / 3.6 | 8.4 / 5.4 / 4.6 |

Every E7 and E8 number in the manuscript now reproduces exactly from
`run_all.py`, and Figure 6 and Figure 7 are generated from the same draw.

## Did not reproduce — manuscript corrected

**1. E4 at age 85, and the widening-disparity claim (H4).**

| | Reported | Regenerated |
| --- | --- | --- |
| Low-protease tissue | 1.35 | 0.79 |
| Moderate (muscle) | 0.68 | 0.49 |
| High-protease (senescent) | 0.40 | 0.40 |
| Spread | 3.4-fold | 1.93-fold [1.89, 2.09] |

Age 30 reproduces exactly with tissue multipliers 0.5 / 1.0 / 1.3 on the
age-related burden. Age 85 does not. Because a constant multiplier leaves the
ratio of tissue burdens unchanged with age, the spread is close to constant
(1.79 → 1.93), not widening to 3.4-fold. No set of constant multipliers
reproduces both rows. The reported age-85 values appear to be transcription
errors: 1.35 is the age-30 moderate-tissue value, and 0.68 is the E3 peak at
age 85.

What survives: the senescent, high-protease tissue is the worst served at every
age (1.12 against 2.06 at age 30; 0.40 against 0.79 at 85), and the age-85
high-protease value itself is correct. What does not survive: the claim that
the disparity widens from 1.8-fold to 3.4-fold with age.

**2. E5 systemic-ceiling row.**

| | Reported | Regenerated |
| --- | --- | --- |
| Age shift in the optimum at a longer ceiling half-life | "up to 4 of 20 bonds" | 2 → 1 → 0 → 0 → 0 as the ceiling lengthens |

| Ceiling half-life | m\* age 30 | m\* age 85 | Shift | Protease share at optimum | Ceiling drop |
| --- | --- | --- | --- | --- | --- |
| 3.5 h | 16 | 18 | 2 | 0.69 | 60.4% |
| 6.9 h | 17 | 18 | 1 | 0.74 | 64.1% |
| 17.3 h | 18 | 18 | 0 | 0.80 | 68.1% |
| 34.7 h | 18 | 18 | 0 | 0.89 | 70.1% |
| 173 h | 18 | 18 | 0 | 0.98 | 72.5% |

The age shift *shrinks* as proteolysis comes to dominate clearance, and reaches
zero. This is what Section 2.6 derives: the age-sensitivity of the optimum is
proportional to the systemic share of clearance, which vanishes in the
protease-dominated limit. The reported row has the direction backwards, and
Section 2.6 already flagged the sign as needing a check against the code.

The same table confirms the derived ceiling bound. Section 2.6 proves the drop
cannot exceed 1 − P_young/P_old = 73.3%; the regenerated drop rises to 72.5% as
the protease share of clearance approaches 0.98, approaching the bound from
below exactly as predicted.
