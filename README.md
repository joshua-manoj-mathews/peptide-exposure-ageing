# Protease resistance, effective exposure, and the aged proteome

[![DOI](https://zenodo.org/badge/github/1487928464.svg)](https://doi.org/10.5281/zenodo.24964468)

Code and results for the preprint *An interior optimum that ageing cannot move:
cyclization and clearance, not backbone armour, govern anti-aging peptide
exposure in aged tissue* (Mathews, 2026).

The model represents a therapeutic peptide as a set of scissile bonds that can
be protected one at a time. Protecting a bond lowers the degradation rate and
raises the dissociation constant, so stability and affinity move in opposite
directions. The readout is sustained target engagement: the time per dose that
target occupancy stays above 0.5. Everything is analytic — there is no
numerical integration — so the whole study runs in seconds.

## Install and run

```bash
python -m venv .venv && source .venv/bin/activate
pip install -r requirements.txt
python run_all.py                 # writes results/results.json
python make_figures.py            # writes figures/*.png
```

Tested on Python 3.11 with the pinned versions in `requirements.txt`.

## Layout

| Path | What it holds |
| --- | --- |
| `peptide_exposure/model.py` | The model: scaffold generation, design curves, exposure, the carrier and cyclization levers |
| `peptide_exposure/experiments.py` | Experiments E1–E8, replicate seeds, across-seed intervals |
| `run_all.py` | Runs everything, writes `results/results.json` |
| `make_figures.py` | Regenerates the manuscript figures from that JSON |
| `results/results.json` | Published-seed values plus across-seed summaries |
| `results/validation.md` | Every manuscript number against its regenerated value |
| `results/heldout_validation.md` | External validation attempt: what the model failed and what survives |
| `validation/` | The two scripts behind that document |

## Reproducibility

The published figures come from a single scaffold ensemble, seed 2026, which
`results.json` reports under `published_seed`. Because a single seed is not a
result, `run_all.py` also repeats the headline quantities over 20 independent
ensembles and reports the mean and the 2.5–97.5 percentile range of the
per-seed median. `results/validation.md` lists every number that appears in the
manuscript next to its regenerated value, and flags the two that do not
reproduce.

## A preserved quirk

`model.K_DEG0` is derived against a provisional systemic rate of 0.9 /h that
was later lowered to 0.2 /h without recomputing the native degradation rate.
The published figures correspond to the uncorrected value, which gives a native
half-life of 4.2 min rather than the 3.9 min calibration anchor. The constant is
kept as published so this code reproduces the figures exactly;
`model.K_DEG0_STRICT` gives the self-consistent alternative, which shifts the
native half-life by 0.3 min and changes no conclusion.

## Model parameters

| Symbol | Value | Meaning | Source |
| --- | --- | --- | --- |
| `L` | 20 | Scissile bonds per scaffold | Assumed |
| `K_SYS` | 0.2 /h | Systemic loss rate; ceiling half-life 3.47 h | Calibrated to the armoured-analogue range |
| `KD0` | 6 nM | Native dissociation constant | Bradykinin-like anchor |
| `DOSE_RATIO` | 100 | Dose as a multiple of native Kd | Assumed |
| `FOLD_MAX` | 100 | Affinity loss at full modification | Backbone-modification literature |
| `s_sigma` | 0.9 | Log-normal spread of cleavage susceptibility | Assumed |
| `P(age)` | 1 + 0.05(age − 30) | Protease burden from the SASP | Assumed, linear |
| Tissue multipliers | 0.5 / 1.0 / 1.3 | Low-protease, moderate, senescent | Assumed |
| `f_exo` | 0.45 ± 0.08 | Exopeptidase share of native degradation | Assumed |
| Cyclization affinity | ln A ~ N((2q−1)·1.4, 1.3) | Conformational gamble | Assumed, uncalibrated |

Rows marked "Assumed" are not estimated from data. The manuscript's sensitivity
analysis (E5) varies the ones the conclusions depend on.

The tissue multipliers were recovered by matching the published age-30
exposures rather than chosen a priori: they are fitted quantities listed as
assumptions, and the age-invariance of the tissue ratio follows from their being
constant.

`s_sigma` is the most consequential assumed row. `results/heldout_validation.md`
shows that the published value under-predicts the half-life gain from a single
well-placed substitution by about an order of magnitude, that the interior
optimum and its age-invariance survive correcting it, and that the reported 60%
ceiling drop and sub-1% age-blind penalty do not.

## Licence

Code released under the MIT Licence (`LICENSE`). No human or animal data are
involved; the study is entirely computational and uses no external datasets.
