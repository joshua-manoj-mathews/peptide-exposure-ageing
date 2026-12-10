"""
Express the held-out failure in a parameterisation-free way.

s_sigma is a property of the log-normal family, which may simply be the wrong
family: what the external data actually constrains is the share of total
degradation flux carried by the single most-cleavable bond (call it phi_1).
Real peptides frequently have one dominant site -- DPP-4 on GLP-1 being the
textbook case -- so phi_1 can be large.

Report the paper's headline quantities as a function of phi_1.

Usage: python3 -I share_test.py <path-to-repo>  (from the repo root: python3 -I validation/susceptibility_spread.py .)
"""
import sys
import numpy as np

repo = sys.argv[1]
sys.path.insert(0, repo)
from peptide_exposure import model as M   # noqa: E402

N, SEED, L = 4000, 2026, 20


def build(sigma):
    rng = np.random.default_rng(SEED)
    scaf = M.make_scaffolds(rng, N, s_sigma=sigma)
    k_deg, Kd = M.design_curves(scaf)
    return scaf, k_deg, Kd


def summarise(sigma):
    scaf, k_deg, Kd = build(sigma)
    phi1 = float(np.median(1.0 - k_deg[:, 1] / k_deg[:, 0]))
    t = M.half_life_min(k_deg)
    fold1 = float(np.median(t[:, 1] / t[:, 0]))
    out = {}
    for age in (30, 85):
        pk, am = M.peak_tau(k_deg, Kd, M.P_age(age))
        out[age] = (float(np.median(pk)), float(np.median(am)))
    drop = 100.0 * (1.0 - out[85][0] / out[30][0])
    _, tau30 = M.exposure(k_deg, Kd, M.P_age(30))
    _, tau85 = M.exposure(k_deg, Kd, M.P_age(85))
    opt30 = tau30.argmax(1)
    best85 = tau85.max(1)
    at30 = np.take_along_axis(tau85, opt30[:, None], axis=1).ravel()
    pen = 100.0 * float(np.median(np.where(best85 > 0,
                                           1.0 - at30 / np.maximum(best85, 1e-12), 0.0)))
    return phi1, fold1, out[30][1], out[85][1], drop, pen


print("phi_1 = median share of degradation flux on the single most-cleavable bond")
print()
print("  s_sigma   phi_1    t1/2 gain   opt m    opt m    optimum    ceiling   age-blind")
print("                     at m=1      @30      @85      shift      drop      penalty")
print("  " + "-" * 82)
rows = []
for sigma in [0.6, 0.9, 1.5, 2.0, 2.5, 3.0, 3.5, 4.0, 5.0, 5.73, 7.0]:
    phi1, fold1, m30, m85, drop, pen = summarise(sigma)
    tag = "  <- published" if abs(sigma - 0.9) < 1e-9 else ""
    print(f"  {sigma:6.2f}   {phi1*100:5.1f}%   {fold1:8.2f}   {m30:6.1f}   {m85:6.1f}"
          f"   {m85-m30:+8.1f}   {drop:6.1f}%   {pen:7.2f}%{tag}")
    rows.append((sigma, phi1, fold1, m30, m85, drop, pen))

print()
print("Interpretation:")
pub = [r for r in rows if abs(r[0] - 0.9) < 1e-9][0]
cal = [r for r in rows if abs(r[0] - 5.73) < 1e-9][0]
print(f"  Published spread puts only {pub[1]*100:.0f}% of flux on the top bond, so a")
print(f"  single substitution buys {pub[2]:.2f}x half-life. The literature reports")
print(f"  roughly 2x at the low end and 5-30x for a well-chosen site, which needs")
print(f"  phi_1 of about {cal[1]*100:.0f}%.")
print()
print("  SURVIVES across the whole range: the optimum stays interior (0 < m < 20)")
print("  and barely moves with age (shift <= 2 bonds of 20 everywhere).")
print(f"  FAILS: the ceiling drop, reported as 60%, runs from {min(r[5] for r in rows):.0f}%")
print(f"  to {max(r[5] for r in rows):.0f}% across the range and is {cal[5]:.0f}% at the")
print(f"  calibrated value. The age-blind penalty, reported as 'under 1%', reaches")
print(f"  {max(r[6] for r in rows):.1f}%.")

# is the optimum interior everywhere?
print()
interior = all(0 < r[3] < L and 0 < r[4] < L for r in rows)
print(f"  Optimum interior at every spread tested: {interior}")
maxshift = max(abs(r[4] - r[3]) for r in rows)
print(f"  Largest optimum shift 30 -> 85 over the range: {maxshift:.1f} bonds of {L}")
