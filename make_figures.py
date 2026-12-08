#!/usr/bin/env python3
"""Regenerate every manuscript figure from the model.

Static print figures: identity is carried by colour *and* by marker and dash
pattern, so the panels survive greyscale printing and colour-vision deficiency.
Palette slots are the validated categorical steps 1-3.
"""

import os
import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt

from peptide_exposure.model import (
    make_scaffolds, design_curves, exposure, peak_tau, half_life_min,
    P_age, carrier_aff_penalty, cyclize, TISSUES, KD0, DOSE_RATIO, K_SYS,
)
from peptide_exposure.experiments import N_SCAFFOLDS, L, PUBLISHED_SEED, TAU_MIN

C1, C2, C3 = "#1a1a1a", "#7a7a7a", "#b8b8b8"   # greyscale: print-safe, identity also by dash/marker/hatch
INK, INK2 = "#000000", "#595959"
GRID, BASE = "#e7e7e7", "#c2c2c2"
OUT = "figures"

plt.rcParams.update({
    "figure.dpi": 220, "savefig.dpi": 220,
    "font.family": "serif", "font.size": 8.5,
    "axes.edgecolor": BASE, "axes.labelcolor": INK, "axes.titlesize": 9.5,
    "axes.titleweight": "bold", "axes.titlecolor": INK,
    "xtick.color": INK2, "ytick.color": INK2,
    "axes.grid": True, "grid.color": GRID, "grid.linewidth": 0.6,
    "legend.frameon": False, "savefig.bbox": "tight",
})


def _ax(a, title=None, xlabel=None, ylabel=None):
    a.set_axisbelow(True)
    for s in ("top", "right"):
        a.spines[s].set_visible(False)
    if title:
        a.set_title(title, loc="left", pad=18)
    if xlabel:
        a.set_xlabel(xlabel)
    if ylabel:
        a.set_ylabel(ylabel)


def ensemble(seed=PUBLISHED_SEED):
    rng = np.random.default_rng(seed)
    sc = make_scaffolds(rng, N_SCAFFOLDS, L=L)
    kd, Kd = design_curves(sc)
    return rng, kd, Kd


def fig1(kd, Kd):
    m = np.arange(L + 1)
    fig, a = plt.subplots(figsize=(6.4, 2.9))
    for P, lab, c, ls, mk in [(1.0, "young proteome (burden 1×)", C1, "-", "o"),
                              (2.5, "mid-age (burden 2.5×)", C2, "--", "s")]:
        med = np.median(exposure(kd, Kd, P)[1], axis=0)
        a.plot(m, med, ls, color=c, lw=1.8, marker=mk, ms=3.4, label=lab)
    med1 = np.median(exposure(kd, Kd, 1.0)[1], axis=0)
    mo = int(med1.argmax())
    a.scatter([mo], [med1[mo]], s=90, facecolors="none", edgecolors=C1, lw=1.6, zorder=5)
    a.annotate(f"optimum: {mo} bonds", (mo, med1[mo]), textcoords="offset points",
               xytext=(-10, -16), ha="right", color=INK, fontsize=8)
    a.text(1.2, 0.10, "degraded\nbefore acting", color=INK2, fontsize=7.6)
    a.text(18.8, 0.10, "survives but\ncannot bind", color=INK2, fontsize=7.6, ha="right")
    _ax(a, "Target engagement peaks at an intermediate amount of armour",
        "Bonds protected (of 20)", "Hours per dose above 0.5 occupancy")
    a.legend(loc="upper left", ncol=2, fontsize=8)
    a.set_xticks(range(0, 21, 5))
    a.set_xlim(-0.6, 20.6); a.set_ylim(0, med1.max() * 1.42)
    fig.savefig(f"{OUT}/fig1_optimum.png"); plt.close(fig)


def fig2(kd, Kd):
    m = np.arange(L + 1)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.7))
    hl = np.median(half_life_min(kd, 1.0), axis=0)
    a1.plot(m, hl, "-", color=C2, lw=1.8, marker="s", ms=3.2)
    a1.set_yscale("log")
    a1.annotate(f"{hl[0]:.1f} min native", (0, hl[0]), textcoords="offset points",
                xytext=(6, -2), fontsize=7.6, color=INK2)
    a1.annotate("3.5 h ceiling", (L, hl[L]), textcoords="offset points",
                xytext=(-4, 6), ha="right", fontsize=7.6, color=INK2)
    _ax(a1, "Half-life rises, with diminishing returns", "Bonds protected (of 20)",
        "Terminal half-life (min, log)")
    kdm = np.median(Kd, axis=0)
    a2.plot(m, kdm, "-", color=C1, lw=1.8, marker="o", ms=3.2)
    a2.set_yscale("log")
    a2.annotate(f"{kdm[0]:.0f} nM native", (0, kdm[0]), textcoords="offset points",
                xytext=(6, -2), fontsize=7.6, color=INK2)
    a2.annotate("600 nM (100× weaker)", (L, kdm[L]), textcoords="offset points",
                xytext=(-4, 6), ha="right", fontsize=7.6, color=INK2)
    _ax(a2, "Affinity falls throughout", "Bonds protected (of 20)",
        "$K_d$ (nM, log) — higher is weaker")
    fig.suptitle("Armouring trades half-life for affinity", x=0.02, ha="left",
                 fontsize=9.5, fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(f"{OUT}/fig2_tradeoff.png"); plt.close(fig)


def fig3(kd, Kd):
    ages = np.array([30, 40, 50, 60, 70, 80, 85])
    peaks, ms, viable = [], [], []
    for age in ages:
        pk, mm = peak_tau(kd, Kd, P_age(age))
        peaks.append(np.median(pk)); ms.append(np.median(mm))
        viable.append(100 * (pk >= TAU_MIN).mean())
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(6.6, 2.7))
    a1.plot(ages, peaks, "-", color=C1, lw=1.8, marker="o", ms=4)
    a1.annotate(f"{viable[0]:.0f}% viable", (ages[0], peaks[0]), textcoords="offset points",
                xytext=(6, 4), fontsize=7.6, color=INK2)
    a1.annotate(f"{viable[-1]:.0f}% viable", (ages[-1], peaks[-1]), textcoords="offset points",
                xytext=(-4, 8), ha="right", fontsize=7.6, color=INK2)
    drop = 100 * (1 - peaks[-1] / peaks[0])
    a1.text(0.52, 0.86, f"−{drop:.0f}% from 30 to 85", transform=a1.transAxes,
            color=INK2, fontsize=7.8)
    _ax(a1, "The ceiling falls", "Age (years)", "Peak achievable exposure (h per dose)")
    a1.set_ylim(bottom=0)
    a2.plot(ages, ms, "--", color=C2, lw=1.8, marker="s", ms=4)
    a2.set_ylim(0, 20)
    a2.text(0.06, 0.18, f"{int(ms[0])} → {int(ms[-1])} bonds (barely moves)",
            transform=a2.transAxes, color=INK2, fontsize=7.8)
    _ax(a2, "The optimum does not", "Age (years)", "Optimal bonds protected (of 20)")
    fig.suptitle("Ageing lowers the ceiling, not the optimum", x=0.02, ha="left",
                 fontsize=9.5, fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.94))
    fig.savefig(f"{OUT}/fig3_age.png"); plt.close(fig)


def fig4(kd, Kd):
    """One systemic design across three tissues, at two ages."""
    names = list(TISSUES.keys())
    vals = {}
    for age in (30, 85):
        _, mm = peak_tau(kd, Kd, P_age(age))
        m_sys = int(np.median(mm))
        vals[age] = [float(np.median(exposure(kd, Kd, P_age(age) * TISSUES[n])[1][:, m_sys]))
                     for n in names]
    y = np.arange(len(names))
    h = 0.34
    fig, a = plt.subplots(figsize=(6.4, 2.9))
    for k, (age, c, hatch) in enumerate([(30, C2, ""), (85, "#ffffff", "///")]):
        off = (0.5 - k) * h - h / 2 + h / 2
        bars = a.barh(y + (h / 2 if k == 0 else -h / 2), vals[age], height=h - 0.03,
                      color=c, label=f"age {age}", hatch=hatch,
                      edgecolor=("white" if k == 0 else INK), lw=0.8)
        for b, v in zip(bars, vals[age]):
            a.text(v + 0.03, b.get_y() + b.get_height() / 2, f"{v:.2f}",
                   va="center", fontsize=7.8, color=INK)
    a.set_yticks(y, [n.replace(" (", "\n(") for n in names], fontsize=8)
    a.invert_yaxis()
    s30, s85 = max(vals[30]) / min(vals[30]), max(vals[85]) / min(vals[85])
    _ax(a, "The senescent tissue is worst served at every age", None, None)
    a.text(0, 1.045, f"Spread across tissues is {s30:.1f}× at age 30 and {s85:.1f}× at age 85: "
                     "the gap does not widen", transform=a.transAxes,
           color=INK2, fontsize=7.8)
    a.set_xlabel("Exposure (h per dose above 0.5 occupancy)", labelpad=4)
    a.set_xlim(0, max(vals[30]) * 1.18)
    a.legend(loc="lower right", fontsize=8)
    a.grid(axis="y", visible=False)
    fig.savefig(f"{OUT}/fig4_tissues.png"); plt.close(fig)
    return vals, s30, s85


def fig5(kd, Kd):
    Hs = np.array([1, 2, 3, 5, 10, 20, 50])
    ceil = np.log(2) / (K_SYS / Hs)
    fig, a = plt.subplots(figsize=(6.4, 2.9))
    for age, c, ls, mk in [(60, C1, "-", "o"), (85, C2, "--", "s")]:
        pk = [np.median(peak_tau(kd, Kd, P_age(age), k_sys=K_SYS / H)[0]) for H in Hs]
        a.plot(ceil, pk, ls, color=c, lw=1.8, marker=mk, ms=4,
               label=f"age {age} (burden {P_age(age):.2f}×)")
    young = np.median(peak_tau(kd, Kd, P_age(30))[0])
    a.axhline(young, color=INK2, ls=":", lw=1.2)
    a.annotate(f"young linear optimum ({young:.2f})", (ceil[0], young),
               textcoords="offset points", xytext=(4, 5), fontsize=7.6, color=INK2)
    a.set_xscale("log")
    a.set_xticks([3.5, 7, 17, 35, 173], ["3.5 h", "7 h", "17 h", "35 h", "7 d"])
    a.text(0.38, 0.18, "protease-limited wall\n(clearance cut saturates)",
           transform=a.transAxes, color=INK2, fontsize=7.6)
    _ax(a, "Lowering clearance lifts the ceiling, but not past the protease wall",
        "Systemic (ceiling) half-life set by the carrier",
        "Peak achievable exposure (h per dose)")
    a.legend(loc="lower right", fontsize=8); a.set_ylim(bottom=0)
    fig.savefig(f"{OUT}/fig5_carrier.png"); plt.close(fig)


def fig6(rng, kd, Kd):
    P60 = P_age(60)
    kc, Kc, fe, g = cyclize(kd, Kd, rng, f_exo=0.45, q=0.5)
    pl = exposure(kd, Kd, P60)[1].max(1)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.0, 2.8))
    lg = np.log2(np.exp(g))
    bins = np.arange(-6.5, 7, 1.0)
    n, _, patches = a1.hist(lg, bins=bins, color=C2, edgecolor="white", lw=0.7,
                            weights=np.full(lg.size, 100 / lg.size))
    for p, left in zip(patches, bins[:-1]):
        if left >= 0:
            p.set_facecolor("#ffffff"); p.set_edgecolor(C1); p.set_hatch("///")
        else:
            p.set_facecolor(C2); p.set_edgecolor("white")
    a1.axvline(0, color=BASE, lw=1)
    a1.text(-6.2, max(n) * 0.86, "weaker binding", color=INK2, fontsize=7.6)
    a1.text(6.2, max(n) * 0.86, "stronger", color=INK, fontsize=7.6, ha="right")
    _ax(a1, "(a) A conformational gamble",
        "Affinity change on cyclization (log$_2$ fold)", "% of scaffolds")
    for q, c, ls, mk, lab in [(0.25, C2, ":", "^", "poor (q = 0.25)"),
                              (0.5, C1, "--", "o", "mid (q = 0.5)"),
                              (0.75, C3, "-", "s", "good (q = 0.75)")]:
        xs, ys = [], []
        for fx in [0.2, 0.3, 0.45, 0.6]:
            r = np.random.default_rng(PUBLISHED_SEED * 31 + int(fx * 100) + int(q * 10))
            k2, K2, _, _ = cyclize(kd, Kd, r, f_exo=fx, q=q)
            xs.append(fx)
            ys.append(100 * (exposure(k2, K2, P60)[1].max(1) > pl).mean())
        a2.plot(xs, ys, ls, color=c, lw=1.8, marker=mk, ms=4, label=lab)
    a2.axhline(50, color=BASE, ls=":", lw=1)
    _ax(a2, "(b) Wins when the ends matter",
        "Exopeptidase share of native degradation",
        "% beating the best linear design")
    a2.legend(loc="upper left", fontsize=7.4, title="ring preorganisation",
              title_fontsize=7.4, ncol=3, columnspacing=0.9, handlelength=1.6)
    a2.set_ylim(25, 125)
    a2.set_yticks([40, 60, 80, 100])
    fig.suptitle("Head-to-tail cyclization: cheap terminal protection plus a bet on affinity",
                 x=0.02, ha="left", fontsize=9.5, fontweight="bold", color=INK)
    fig.tight_layout(rect=(0, 0, 1, 0.93), w_pad=3.0)
    fig.savefig(f"{OUT}/fig6_cyclization.png"); plt.close(fig)


def fig7(rng, kd, Kd):
    ages = [30, 60, 85]
    kc, Kc, _, _ = cyclize(kd, Kd, rng, f_exo=0.45, q=0.5)
    series = {"Linear, optimal armour": [], "Cyclic, optimal armour": [],
              "Cyclic + carrier (H = 10)": []}
    for age in ages:
        P = P_age(age)
        series["Linear, optimal armour"].append(np.median(peak_tau(kd, Kd, P)[0]))
        series["Cyclic, optimal armour"].append(np.median(peak_tau(kc, Kc, P)[0]))
        series["Cyclic + carrier (H = 10)"].append(
            np.median(peak_tau(kc, Kc, P, k_sys=K_SYS / 10)[0]))
    x = np.arange(len(ages)); w = 0.26
    fig, a = plt.subplots(figsize=(6.4, 2.9))
    for i, ((lab, vals), c, hatch) in enumerate(zip(series.items(),
                                                    [C3, C2, "#ffffff"], ["", "///", "xxx"])):
        bars = a.bar(x + (i - 1) * w, vals, w - 0.03, label=lab, color=c,
                     hatch=hatch, edgecolor=INK, lw=0.8)
        for b, v in zip(bars, vals):
            a.text(b.get_x() + b.get_width() / 2, v + 0.08, f"{v:.1f}",
                   ha="center", fontsize=7.8, color=INK)
    young = series["Linear, optimal armour"][0]
    a.axhline(young, color=INK2, ls=":", lw=1.2)
    a.annotate("young linear optimum", (len(ages) - 0.62, young),
               textcoords="offset points", xytext=(-2, 10), ha="right",
               fontsize=7.6, color=INK2)
    a.set_xticks(x, [f"age {g}" for g in ages])
    _ax(a, "Cyclization plus a clearance-reducing carrier restores youthful exposure",
        None, "Peak achievable exposure (h per dose)")
    a.legend(loc="upper right", fontsize=8); a.grid(axis="x", visible=False)
    fig.savefig(f"{OUT}/fig7_strategy.png"); plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    rng, kd, Kd = ensemble()
    fig1(kd, Kd); fig2(kd, Kd); fig3(kd, Kd)
    vals, s30, s85 = fig4(kd, Kd)
    fig5(kd, Kd)
    r6 = np.random.default_rng(PUBLISHED_SEED)
    fig6(r6, kd, Kd)
    r7 = np.random.default_rng(PUBLISHED_SEED)
    fig7(r7, kd, Kd)
    print("figures written to", OUT)
    print("E4 regenerated:", {a: [round(v, 2) for v in vs] for a, vs in vals.items()},
          "spread %.2f -> %.2f" % (s30, s85))
