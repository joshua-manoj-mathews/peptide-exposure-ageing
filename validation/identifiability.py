"""
Held-out validation attempt for the peptide-exposure model.

Two questions:
 A. Is the model over-identified? i.e. can any one calibration anchor be
    predicted from the others (leave-one-anchor-out)? If the anchors map
    one-to-one onto free parameters, the answer is no and no internal
    validation is possible.
 B. Does the model make a quantitative prediction about something it was
    NEVER calibrated against, which can be checked against literature?
    Candidate: the terminal half-life gain from protecting the first few
    bonds (m = 1, 2, 3) -- the backbone-modification literature reports
    measured half-life extensions for small numbers of substitutions.
    Nothing in the calibration used these.

Usage: python3 -I heldout.py <path-to-repo>  (from the repo root: python3 -I validation/identifiability.py .)
"""
import sys, os, json
import numpy as np

repo = sys.argv[1]
sys.path.insert(0, repo)
from peptide_exposure import model as M   # noqa: E402

print("=" * 72)
print("A. IDENTIFIABILITY OF THE CALIBRATION")
print("=" * 72)

# The four anchors and the parameters each one fixes.
anchors = {
    "A1 native half-life 3.9 min": "K_DEG0 (via k_tot = ln2/t_half)",
    "A2 ceiling half-life 3.5 h": "K_SYS",
    "A3 native Kd 6 nM": "KD0",
    "A4 100-fold loss at full modification": "FOLD_MAX (pen = ln FOLD_MAX)",
}
for a, p in anchors.items():
    print(f"  {a:42s} -> {p}")

# Test: can A1 be recovered without using it? K_DEG0 enters only through the
# scaffold normalisation. Try predicting the native half-life from A2+A3+A4.
# If K_DEG0 is a free parameter fixed solely by A1, any value is consistent
# with the remaining anchors -- demonstrate by sweeping it.
rng = np.random.default_rng(2026)
print("\n  Sweep K_DEG0 with A2, A3, A4 held at their calibrated values:")
print("  k_deg0 (/h)   native t1/2 (min)   ceiling t1/2 (h)   Kd0 (nM)   fold at full m")
for kd0_rate in [2.0, 5.0, 9.76, 20.0, 50.0]:
    scaf = M.make_scaffolds(rng, 400, k_deg0=kd0_rate)
    k_deg, Kd = M.design_curves(scaf)
    t_nat = float(np.median(M.half_life_min(k_deg[:, 0])))
    t_ceil = float(np.log(2) / M.K_SYS)
    fold = float(np.median(Kd[:, -1] / Kd[:, 0]))
    print(f"  {kd0_rate:9.2f}   {t_nat:17.2f}   {t_ceil:16.2f}   {M.KD0:8.1f}   {fold:13.1f}")
print("\n  -> If every row reproduces A2, A3 and A4 while the native half-life")
print("     moves freely, A1 is NOT over-identified: it cannot be predicted")
print("     from the others, so leave-one-anchor-out validation is impossible.")

print()
print("=" * 72)
print("B. AN EXTERNAL PREDICTION THE CALIBRATION NEVER SAW")
print("=" * 72)
print("The half-life gain from protecting the m most-cleavable bonds.")
print("Nothing in A1-A4 constrains how the half-life rises with m: that comes")
print("from the log-normal susceptibility spread (s_sigma = 0.9, assumed) and")
print("the greedy design rule. It is therefore a genuine prediction.\n")

for sigma, label in [(0.9, "published s_sigma = 0.9"),
                     (0.6, "sensitivity: 0.6"),
                     (1.2, "sensitivity: 1.2")]:
    rng = np.random.default_rng(2026)
    scaf = M.make_scaffolds(rng, 4000, s_sigma=sigma)
    k_deg, Kd = M.design_curves(scaf)
    t = M.half_life_min(k_deg)           # (n, L+1), P = 1 (young)
    base = t[:, 0]
    print(f"  {label}")
    print("    m     median t1/2 (min)   fold vs native   [2.5-97.5 pct of fold]")
    for m in [0, 1, 2, 3, 5, 10, 20]:
        fold = t[:, m] / base
        lo, hi = np.percentile(fold, [2.5, 97.5])
        print(f"    {m:2d}    {np.median(t[:, m]):16.2f}   {np.median(fold):14.2f}   "
              f"[{lo:.2f}, {hi:.2f}]")
    # how many bonds to reach a 2-fold and 10-fold half-life gain
    med_fold = np.median(t / base[:, None], axis=0)
    for target in [2.0, 10.0]:
        idx = int(np.argmax(med_fold >= target)) if (med_fold >= target).any() else -1
        print(f"    bonds needed for {target:>4.0f}-fold half-life: {idx}")
    print()

# The cyclization prediction: removing exopeptidase flux alone
rng = np.random.default_rng(2026)
scaf = M.make_scaffolds(rng, 4000)
k_deg, Kd = M.design_curves(scaf)
k_cyc, Kd_cyc, fe, g = M.cyclize(k_deg, Kd, rng, q=0.5)
t_lin = M.half_life_min(k_deg[:, 0])
t_cyc = M.half_life_min(k_cyc[:, 0])
print("  Cyclization, unmodified backbone (f_exo = 0.45 assumed):")
print(f"    median half-life {np.median(t_lin):.2f} -> {np.median(t_cyc):.2f} min "
      f"({np.median(t_cyc / t_lin):.2f}-fold)")
print("    This fold-gain is set by f_exo, which is assumed, not calibrated.")

out = {"note": "see stdout"}
with open(os.path.join("/home/claude/work", "heldout_summary.json"), "w") as f:
    json.dump(out, f)
