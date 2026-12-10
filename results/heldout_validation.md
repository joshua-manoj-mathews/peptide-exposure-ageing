# Held-out validation: attempt, failure, and what survives

Run 10 December 2026, against the archived model at this commit. Scripts:
`validation/identifiability.py`, `validation/susceptibility_spread.py`.

The referee objection this addresses: nothing in the study is validated against
data that was not used to calibrate it. This document reports an attempt to fix
that, which the model partly failed, and establishes which claims survive.

## 1. The model cannot be validated internally

The four calibration anchors map one-to-one onto the four free parameters:

| Anchor | Parameter it fixes |
| --- | --- |
| Native half-life 3.9 min | `K_DEG0` |
| Ceiling half-life 3.5 h | `K_SYS` |
| Native Kd 6 nM | `KD0` |
| 100-fold affinity loss at full modification | `FOLD_MAX` |

Sweeping `K_DEG0` from 2 to 50 /h reproduces the other three anchors exactly
while the native half-life moves from 18.9 min to 0.83 min. No anchor is
over-identified, so no anchor can be predicted from the others, and
leave-one-out validation is not available. Any genuine test must come from
outside the calibration set.

## 2. The one unconstrained prediction, and the test it failed

Nothing in the anchors constrains how half-life rises with the number of
protected bonds `m`. That curve is set by `s_sigma`, the log-normal spread of
per-bond cleavage susceptibility, which is listed as "Assumed" in the README.
It is therefore a real prediction.

At the published `s_sigma = 0.9`:

| m | median half-life (min) | fold vs native |
| --- | --- | --- |
| 0 | 4.17 | 1.00 |
| 1 | 5.05 | 1.21 |
| 2 | 5.97 | 1.43 |
| 3 | 6.95 | 1.67 |
| 5 | 9.27 | 2.22 |
| 10 | 19.60 | 4.69 |

The model needs 5 protected bonds for a 2-fold half-life gain and 15 for
10-fold. The backbone-modification literature reports substantially more from
far fewer substitutions: around 2-fold as a routine figure for D-amino acid
substitution, 2–32 fold across three proteases for one reported antimicrobial
peptide, and roughly 30-fold for octreotide against native somatostatin from a
disulfide bridge plus D-substitutions. The model under-predicts the gain from a
small number of well-placed substitutions by about an order of magnitude.

### Diagnosis

With `s` log-normal and normalised to sum to `K_DEG0`, the most susceptible bond
carries only 18% of total degradative flux at `s_sigma = 0.9`. Real peptides
frequently have one dominant cleavage site — DPP-4 acting on GLP-1 at position 2
is the standard example — so the published spread is too even. The quantity the
external data actually constrains is not `s_sigma` but `phi_1`, the share of
flux on the top bond; the log-normal family is a convenience, not a claim.

## 3. What survives, reported against `phi_1`

| `s_sigma` | `phi_1` | gain at m=1 | opt m @30 | opt m @85 | ceiling drop | age-blind penalty |
| --- | --- | --- | --- | --- | --- | --- |
| 0.60 | 12.6% | 1.14 | 16 | 18 | 65.2% | 0.00% |
| **0.90** | **17.7%** | **1.21** | **16** | **18** | **60.4%** | **0.00%** |
| 1.50 | 29.5% | 1.41 | 15 | 17 | 50.2% | 4.75% |
| 2.00 | 39.2% | 1.62 | 13 | 15 | 41.5% | 7.78% |
| 2.50 | 48.1% | 1.89 | 11 | 14 | 34.5% | 9.00% |
| 3.00 | 55.5% | 2.19 | 10 | 12 | 28.9% | 8.00% |
| 3.50 | 62.1% | 2.55 | 9 | 11 | 22.9% | 6.71% |
| 4.00 | 67.4% | 2.95 | 8 | 9 | 18.4% | 5.13% |
| 5.00 | 76.6% | 4.00 | 6 | 8 | 13.2% | 3.25% |
| 5.73 | 81.7% | 5.01 | 5 | 6 | 9.9% | 1.95% |
| 7.00 | 88.2% | 7.35 | 4 | 5 | 6.6% | 0.03% |

Bold row is the published configuration. `s_sigma = 5.73` is the value that
reproduces a 5-fold single-site gain.

**Survives.** The optimum is interior (`0 < m < 20`) at every spread tested, and
the shift between ages 30 and 85 never exceeds 3 bonds of 20. The title claim —
an interior optimum that ageing barely moves — holds across the whole range, and
holds more tightly in relative terms at the calibrated spread, where the optimum
is 5 to 6 bonds and moves by 1.

**Does not survive.** The 60% ceiling drop, which appears in the abstract, runs
from 7% to 65% across the range and is about 10% at the calibrated spread. It is
conditional on an uncalibrated parameter and should not be read as a prediction.

**Does not survive.** The age-blind design penalty, reported as under 1%, peaks
at 9.0% in the mid-range. The claim that a design optimised for young tissue
costs almost nothing in aged tissue holds only at the published spread.

**Also conditional.** The absolute location of the optimum (16 bonds at the
published spread, 5 at the calibrated one) tracks `phi_1` directly and carries
no independent support.

## 4. What this changes

The optimum's existence and its age-invariance are structural: they follow from
stability and affinity moving in opposite directions, which is what the
Section 2.6 derivation establishes analytically. Those are the paper's result.
The exposure numbers attached to them are calibration-dependent, and two of them
are more sensitive than the manuscript previously admitted.

The fix is to calibrate `phi_1` against measured single-site substitution data
rather than assuming a spread, and to report the ceiling drop as a range over
`phi_1` instead of a point value. That is a change to the next version, not a
retraction of this one.
