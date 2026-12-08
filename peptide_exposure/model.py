"""
Core model: protease-resistance engineering and effective target exposure.

A peptide is represented as L scissile bonds. Bond i has an intrinsic cleavage
susceptibility s_i and a binding importance b_i. A design is indexed by m, the
number of bonds protected; rational design protects the m most-cleavable bonds
first.

    k_deg(m) = P * sum_{i not in top-m} s_i
    K_d(m)   = KD0 * exp( pen * sum_{i in top-m} b_i ),   pen = ln(FOLD_MAX)

After a bolus the tissue concentration falls first-order with
k = k_deg(m) + K_SYS, and target occupancy follows a binding isotherm. Two
readouts have closed forms:

    effective exposure      EE(m)  = int_0^inf theta dt = (1/k) ln(1 + C0/Kd)
    sustained engagement    tau(m) = max(0, (1/k) ln( (C0/Kd)(1-th)/th ))

With th = 0.5 the second reduces to tau = (1/k) ln(C0/Kd) when C0 > Kd.

Calibration anchors (bradykinin-like native peptide; octreotide/semaglutide for
the armoured and carrier ranges): native half-life a few minutes, a systemic
ceiling half-life of 3.5 h once degradation is suppressed, native Kd 6 nM, and
a 100-fold affinity loss at full backbone modification.

Units: rates per hour, concentrations in nM, times in hours.
"""

import numpy as np

# --- calibration constants (hours, nM) -------------------------------------
K_SYS = 0.2                 # systemic loss rate (/h); ceiling t1/2 = ln2/0.2 = 3.47 h
T_HALF_NATIVE_MIN = 3.9     # native peptide half-life anchor (min)

# NOTE ON A HISTORICAL QUIRK, PRESERVED DELIBERATELY.
# In the original run the native degradation rate was derived against a
# provisional systemic rate of 0.9 /h, and K_SYS was then lowered to 0.2 /h
# without recomputing K_DEG0. The published figures therefore correspond to
# K_DEG0 = ln2/(3.9/60) - 0.9, giving an unmodified total rate of 9.96 /h and
# a native half-life of 4.2 min rather than the 3.9 min anchor. We keep the
# published value so this code reproduces the published figures exactly, and
# expose K_DEG0_STRICT for the self-consistent alternative.
_K_TOT_NATIVE = np.log(2) / (T_HALF_NATIVE_MIN / 60.0)   # 10.66 /h
K_DEG0 = _K_TOT_NATIVE - 0.9                             # 9.76 /h  (as published)
K_DEG0_STRICT = _K_TOT_NATIVE - K_SYS                    # 10.46 /h (self-consistent)

KD0 = 6.0                   # native dissociation constant (nM)
DOSE_RATIO = 100.0          # C0 / KD0 at dose
FOLD_MAX = 100.0            # affinity loss factor when every bond is protected
THETA_TH = 0.5              # occupancy threshold defining sustained engagement

L_DEFAULT = 20


def make_scaffolds(rng, n, L=L_DEFAULT, s_sigma=0.9, corr=0.0, k_deg0=None):
    """Draw n peptide scaffolds.

    s : cleavage susceptibility per bond, log-normal, normalised so that the
        unmodified peptide has total degradation rate k_deg0 at burden P = 1.
    b : binding importance per bond, exponential tail (a few pharmacophore
        residues dominate binding), normalised to sum to 1 per scaffold so that
        protecting every bond costs exactly FOLD_MAX in affinity.
    corr : optional correlation between cleavage susceptibility and binding
        importance (the cleavage-binding overlap varied in E5). 0 = independent.
    """
    if k_deg0 is None:
        k_deg0 = K_DEG0
    z = rng.standard_normal((n, L))
    s = np.exp(s_sigma * z)
    s = s / s.sum(1, keepdims=True) * k_deg0

    u = rng.random((n, L))
    b_indep = -np.log(u)                                  # ~ Exp(1)
    if corr > 0:
        zz = (z - z.mean(1, keepdims=True)) / (z.std(1, keepdims=True) + 1e-9)
        b = corr * zz + (1 - corr) * (b_indep - 1.0)
    else:
        b = b_indep
    b = np.clip(b, 1e-3, None)
    b = b / b.sum(1, keepdims=True)

    return dict(s=s, b=b, L=L, pen=np.log(FOLD_MAX))


def design_curves(scaf, fold_max=None):
    """Residual degradation rate (at P = 1) and Kd for every design m = 0..L.

    Returns two (n, L+1) arrays. Bonds are protected in order of decreasing
    susceptibility, which is the greedy-for-stability rational design.
    """
    s, b, L = scaf["s"], scaf["b"], scaf["L"]
    pen = scaf["pen"] if fold_max is None else np.log(fold_max)

    order = np.argsort(-s, axis=1)
    s_ord = np.take_along_axis(s, order, axis=1)
    b_ord = np.take_along_axis(b, order, axis=1)

    # cumulative sums over the first m protected bonds
    cs = np.cumsum(s_ord, axis=1)
    cb = np.cumsum(b_ord, axis=1)
    zero = np.zeros((s.shape[0], 1))
    s_prot = np.concatenate([zero, cs], axis=1)           # (n, L+1)
    b_prot = np.concatenate([zero, cb], axis=1)

    k_deg = s.sum(1, keepdims=True) - s_prot              # residual, at P = 1
    k_deg = np.clip(k_deg, 0.0, None)
    Kd = KD0 * np.exp(pen * b_prot)
    return k_deg, Kd


def exposure(k_deg, Kd, P=1.0, k_sys=None, th=THETA_TH, dose_ratio=None):
    """Effective exposure EE (occupancy-hours) and sustained engagement tau (h).

    k_deg, Kd : (n, L+1) design curves from design_curves
    P         : tissue protease burden multiplier
    k_sys     : systemic loss rate; defaults to the module-level K_SYS
    """
    if k_sys is None:
        k_sys = K_SYS
    if dose_ratio is None:
        dose_ratio = DOSE_RATIO
    C0 = dose_ratio * KD0
    k = k_deg * P + k_sys
    ratio = C0 / Kd
    EE = np.log1p(ratio) / k
    arg = ratio * (1.0 - th) / th
    tau = np.where(arg > 1.0, np.log(np.maximum(arg, 1.0)) / k, 0.0)
    return EE, tau


def peak_tau(k_deg, Kd, P=1.0, k_sys=None, **kw):
    """Per-scaffold best sustained engagement over m, and the optimal m."""
    _, tau = exposure(k_deg, Kd, P, k_sys, **kw)
    return tau.max(1), tau.argmax(1)


def half_life_min(k_deg, P=1.0, k_sys=None):
    """Terminal half-life in minutes for each design."""
    if k_sys is None:
        k_sys = K_SYS
    return np.log(2) / (k_deg * P + k_sys) * 60.0


def P_age(age):
    """Protease burden rising with age from the SASP (1 at 30, 3.75 at 85)."""
    return 1.0 + 0.05 * (np.asarray(age, dtype=float) - 30.0)


# --- further levers ---------------------------------------------------------

def carrier_aff_penalty(H, strength=0.4):
    """Steric affinity cost of a clearance-reducing carrier.

    strength = 0 is the potency-sparing carrier used in the main analysis;
    strength = 0.4 is the bulky-carrier sensitivity arm.
    """
    return 1.0 + strength * (1.0 - 1.0 / np.asarray(H, dtype=float))


def cyclize(k_deg, Kd, rng, f_exo=0.45, f_exo_sd=0.08, q=0.5,
            mu_max=1.4, sigma=1.3):
    """Head-to-tail cyclization.

    Removes exopeptidase flux (a fraction f_exo of native degradation) at no
    affinity cost, and multiplies affinity by a per-scaffold conformational
    factor A = exp(g), g ~ Normal((2q-1) * mu_max, sigma), where q in [0,1] is
    the preorganisation quality. Internal bonds can still be armoured.
    """
    n = k_deg.shape[0]
    fe = np.clip(rng.normal(f_exo, f_exo_sd, size=(n, 1)), 0.0, 0.95)
    k_cyc = k_deg * (1.0 - fe)
    g = rng.normal((2.0 * q - 1.0) * mu_max, sigma, size=(n, 1))
    Kd_cyc = Kd / np.exp(g)          # A > 1 strengthens binding, i.e. lowers Kd
    return k_cyc, Kd_cyc, fe.ravel(), g.ravel()


# --- tissues ----------------------------------------------------------------

# Constant multipliers on the age-related burden. These are the values that
# reproduce the published age-30 row exactly (2.06 / 1.35 / 1.12 h per dose).
TISSUES = {
    "low-protease (immune-privileged)": 0.5,
    "moderate (muscle)": 1.0,
    "high-protease (senescent/inflamed)": 1.3,
}
