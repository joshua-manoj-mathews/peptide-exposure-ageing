"""
Experiments E1-E8, with replicate seeds and bootstrap intervals.

Every headline number in the manuscript is produced here. Each experiment is
run over N_SEEDS independent scaffold ensembles; we report the median across
scaffolds within a seed, then the mean and the 2.5/97.5 percentile range of
that median across seeds. The published figures came from a single seed
(2026), which is reported separately as `published_seed` so the manuscript can
be checked line by line.
"""

import json
import numpy as np

from . import model as M
from .model import (
    make_scaffolds, design_curves, exposure, peak_tau, half_life_min,
    P_age, carrier_aff_penalty, cyclize, TISSUES, KD0, DOSE_RATIO, K_SYS,
)

N_SCAFFOLDS = 4000
L = 20
PUBLISHED_SEED = 2026
N_SEEDS = 20
TAU_MIN = 1.0          # therapeutic threshold: occupancy > 0.5 for >= 1 h/dose
SEEDS = [PUBLISHED_SEED + i for i in range(N_SEEDS)]


def _ens(seed, corr=0.0, fold_max=None):
    rng = np.random.default_rng(seed)
    sc = make_scaffolds(rng, N_SCAFFOLDS, L=L, corr=corr)
    kd, Kd = design_curves(sc, fold_max=fold_max)
    return rng, sc, kd, Kd


def _across(values):
    """Summarise a per-seed statistic."""
    v = np.asarray(values, dtype=float)
    return dict(mean=float(v.mean()), sd=float(v.std(ddof=1)),
                lo=float(np.percentile(v, 2.5)), hi=float(np.percentile(v, 97.5)),
                n_seeds=int(v.size))


def e1_tradeoff(seed):
    _, _, kd, Kd = _ens(seed)
    C0 = DOSE_RATIO * KD0
    occ = C0 / (C0 + Kd)
    hl = half_life_min(kd, P=1.0)
    return dict(t_half_native_min=float(np.median(hl[:, 0])),
                t_half_full_h=float(np.median(hl[:, L]) / 60.0),
                Kd_native_nM=float(np.median(Kd[:, 0])),
                Kd_full_nM=float(np.median(Kd[:, L])),
                occ_native=float(np.median(occ[:, 0])),
                occ_full=float(np.median(occ[:, L])))


def e2_optimum(seed):
    _, _, kd, Kd = _ens(seed)
    out = {}
    for label, P in [("young", 1.0), ("midage", 2.5)]:
        _, tau = exposure(kd, Kd, P)
        med = np.median(tau, axis=0)
        out[label] = dict(curve=[float(x) for x in med],
                          unmodified=float(med[0]), peak=float(med.max()),
                          m_peak=int(med.argmax()), full=float(med[L]))
    return out


def e3_age(seed, ages=(30, 40, 50, 60, 70, 80, 85)):
    _, _, kd, Kd = _ens(seed)
    rows = []
    for age in ages:
        pk, ms = peak_tau(kd, Kd, P_age(age))
        rows.append(dict(age=int(age), P=float(P_age(age)),
                         peak=float(np.median(pk)), m_star=int(np.median(ms)),
                         viable_pct=float(100 * (pk >= TAU_MIN).mean())))
    pk30, m30 = peak_tau(kd, Kd, P_age(30))
    pk85, m85 = peak_tau(kd, Kd, P_age(85))
    _, T85 = exposure(kd, Kd, P_age(85))
    r = np.arange(len(m30))
    blind, opt = T85[r, m30], T85[r, m85]
    g = opt > 1e-9
    return dict(rows=rows,
                ceiling_drop_pct=float(100 * (1 - np.median(pk85) / np.median(pk30))),
                age_blind_penalty_pct=float(100 * np.median(1 - blind[g] / opt[g])))


def e4_tissues(seed, ages=(30, 85)):
    """One systemic design across three tissues.

    The systemic design is each age's ensemble-optimal armour level. Tissue
    burden is a constant multiplier on the age-related burden, so the ratio of
    burdens between tissues does not itself change with age.
    """
    _, _, kd, Kd = _ens(seed)
    out = {}
    for age in ages:
        _, ms = peak_tau(kd, Kd, P_age(age))
        m_sys = int(np.median(ms))
        vals = {}
        for name, mult in TISSUES.items():
            _, T = exposure(kd, Kd, P_age(age) * mult)
            vals[name] = float(np.median(T[:, m_sys]))
        v = list(vals.values())
        out[str(age)] = dict(m_systemic=m_sys, tissue=vals,
                             spread=float(max(v) / min(v)))
    return out


def e5_boundaries(seed):
    out = {}
    # affinity-cost slope
    rows = []
    for fold in [5, 10, 30, 50, 100, 300]:
        _, _, kd, Kd = _ens(seed, fold_max=fold)
        med = np.median(exposure(kd, Kd, 1.0)[1], axis=0)
        pk30 = np.median(peak_tau(kd, Kd, P_age(30))[0])
        pk85 = np.median(peak_tau(kd, Kd, P_age(85))[0])
        rows.append(dict(fold_max=fold, m_peak=int(med.argmax()),
                         interior=bool(0 < med.argmax() < L),
                         ceiling_drop_pct=float(100 * (1 - pk85 / pk30))))
    out["affinity_cost"] = rows
    # cleavage-binding overlap
    rows = []
    for corr in [0.0, 0.25, 0.5, 0.75, 1.0]:
        _, _, kd, Kd = _ens(seed, corr=corr)
        med = np.median(exposure(kd, Kd, 1.0)[1], axis=0)
        pk30 = np.median(peak_tau(kd, Kd, P_age(30))[0])
        pk85 = np.median(peak_tau(kd, Kd, P_age(85))[0])
        rows.append(dict(corr=corr, m_peak=int(med.argmax()),
                         ceiling_drop_pct=float(100 * (1 - pk85 / pk30))))
    out["overlap"] = rows
    # systemic ceiling: does the optimum's age shift grow or shrink?
    rows = []
    _, _, kd, Kd = _ens(seed)
    for H in [1, 2, 5, 10, 50]:
        ks = K_SYS / H
        m30 = int(np.median(peak_tau(kd, Kd, P_age(30), k_sys=ks)[1]))
        m85 = int(np.median(peak_tau(kd, Kd, P_age(85), k_sys=ks)[1]))
        pk30 = np.median(peak_tau(kd, Kd, P_age(30), k_sys=ks)[0])
        pk85 = np.median(peak_tau(kd, Kd, P_age(85), k_sys=ks)[0])
        # protease share of total clearance at the age-30 optimum
        share = float(np.median(kd[:, m30] / (kd[:, m30] + ks)))
        rows.append(dict(H=H, ceiling_t_half_h=float(np.log(2) / ks),
                         m_star_30=m30, m_star_85=m85, shift=m85 - m30,
                         protease_share_at_opt=share,
                         ceiling_drop_pct=float(100 * (1 - pk85 / pk30))))
    out["systemic_ceiling"] = rows
    # therapeutic threshold
    rows = []
    for th in [0.3, 0.5, 0.7]:
        _, tau30 = exposure(kd, Kd, P_age(30), th=th)
        _, tau85 = exposure(kd, Kd, P_age(85), th=th)
        rows.append(dict(theta=th, m_star_30=int(np.median(tau30.argmax(1))),
                         m_star_85=int(np.median(tau85.argmax(1)))))
    out["threshold"] = rows
    return out


def e6_carrier(seed, ages=(60, 85), Hs=(1, 2, 3, 5, 10, 20, 50)):
    _, _, kd, Kd = _ens(seed)
    out = {}
    for age in ages:
        P = P_age(age)
        rows = []
        for H in Hs:
            ks = K_SYS / H
            pk, _ = peak_tau(kd, Kd, P, k_sys=ks)
            pkb, _ = peak_tau(kd, Kd * carrier_aff_penalty(H, 1.0), P, k_sys=ks)
            rows.append(dict(H=H, ceiling_t_half_h=float(np.log(2) / ks),
                             peak=float(np.median(pk)),
                             viable_pct=float(100 * (pk >= TAU_MIN).mean()),
                             peak_bulky=float(np.median(pkb))))
        out[str(age)] = rows
    return out


def cyc_rng(seed):
    """Dedicated stream for the cyclization draw, so every code path that
    cyclizes an ensemble built from `seed` gets the identical draw."""
    return np.random.default_rng(seed * 7919 + 1)


def e7_cyclization(seed, age=60):
    _, _, kd, Kd = _ens(seed)
    P = P_age(age)
    kc, Kc, fe, g = cyclize(kd, Kd, cyc_rng(seed), f_exo=0.45, q=0.5)
    _, Tl = exposure(kd, Kd, P)
    _, Tc = exposure(kc, Kc, P)
    pl, pc = Tl.max(1), Tc.max(1)
    grid = []
    for fx in [0.2, 0.3, 0.45, 0.6]:
        for q, qlab in [(0.25, "poor"), (0.5, "mid"), (0.75, "good")]:
            r = np.random.default_rng(seed * 31 + int(fx * 100) + int(q * 10))
            k2, K2, _, _ = cyclize(kd, Kd, r, f_exo=fx, q=q)
            _, T2 = exposure(k2, K2, P)
            grid.append(dict(f_exo=fx, q=q, preorg=qlab,
                             beats_pct=float(100 * (T2.max(1) > pl).mean())))
    return dict(unmod_linear=float(np.median(Tl[:, 0])),
                unmod_cyclic=float(np.median(Tc[:, 0])),
                unmod_beats_pct=float(100 * (Tc[:, 0] > Tl[:, 0]).mean()),
                best_linear=float(np.median(pl)), best_cyclic=float(np.median(pc)),
                cyclic_beats_pct=float(100 * (pc > pl).mean()),
                m_star_linear=int(np.median(Tl.argmax(1))),
                m_star_cyclic=int(np.median(Tc.argmax(1))),
                affinity_gain_pct=float(100 * (g > 0).mean()),
                log2_affinity_change=[float(x) for x in np.log2(np.exp(g))],
                grid=grid)


def e8_strategy(seed, ages=(30, 60, 85), H=10):
    _, _, kd, Kd = _ens(seed)
    kc, Kc, _, _ = cyclize(kd, Kd, cyc_rng(seed), f_exo=0.45, q=0.5)
    rows = []
    for age in ages:
        P = P_age(age)
        lin = np.median(peak_tau(kd, Kd, P)[0])
        cyc = np.median(peak_tau(kc, Kc, P)[0])
        cc = np.median(peak_tau(kc, Kc, P, k_sys=K_SYS / H)[0])
        rows.append(dict(age=int(age), linear=float(lin), cyclic=float(cyc),
                         cyclic_carrier=float(cc)))
    return rows


EXPERIMENTS = dict(E1=e1_tradeoff, E2=e2_optimum, E3=e3_age, E4=e4_tissues,
                   E5=e5_boundaries, E6=e6_carrier, E7=e7_cyclization,
                   E8=e8_strategy)


def run_all(seeds=SEEDS, path="results/results.json"):
    out = {"config": dict(n_scaffolds=N_SCAFFOLDS, L=L, seeds=list(seeds),
                          published_seed=PUBLISHED_SEED, tau_min=TAU_MIN,
                          k_sys=K_SYS, kd0=KD0, dose_ratio=DOSE_RATIO,
                          fold_max=M.FOLD_MAX)}
    out["published_seed"] = {k: f(PUBLISHED_SEED) for k, f in EXPERIMENTS.items()}

    # across-seed intervals for the headline scalars
    acc = {k: [] for k in ["peak30", "peak85", "drop", "mstar30", "mstar85",
                           "viable30", "viable85", "blind", "e2peak", "e2m",
                           "cyc_beats", "best_cyclic", "spread30", "spread85"]}
    for s in seeds:
        e3 = e3_age(s)
        r30 = e3["rows"][0]
        r85 = e3["rows"][-1]
        acc["peak30"].append(r30["peak"]); acc["peak85"].append(r85["peak"])
        acc["mstar30"].append(r30["m_star"]); acc["mstar85"].append(r85["m_star"])
        acc["viable30"].append(r30["viable_pct"]); acc["viable85"].append(r85["viable_pct"])
        acc["drop"].append(e3["ceiling_drop_pct"])
        acc["blind"].append(e3["age_blind_penalty_pct"])
        e2 = e2_optimum(s)["young"]
        acc["e2peak"].append(e2["peak"]); acc["e2m"].append(e2["m_peak"])
        e7 = e7_cyclization(s)
        acc["cyc_beats"].append(e7["cyclic_beats_pct"])
        acc["best_cyclic"].append(e7["best_cyclic"])
        e4 = e4_tissues(s)
        acc["spread30"].append(e4["30"]["spread"]); acc["spread85"].append(e4["85"]["spread"])
    out["across_seeds"] = {k: _across(v) for k, v in acc.items()}

    import os
    os.makedirs(os.path.dirname(path), exist_ok=True)
    with open(path, "w") as fh:
        json.dump(out, fh, indent=1)
    return out
