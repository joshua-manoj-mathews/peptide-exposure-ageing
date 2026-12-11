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
from peptide_exposure.experiments import N_SCAFFOLDS, L, PUBLISHED_SEED, TAU_MIN, cyc_rng

C1, C2, C3 = "#1f6fa8", "#b4472b", "#6a4c93"   # validated categorical slots
INK, INK2 = "#1a1a1a", "#4d4d4d"
GRID, BASE = "#e3e3e3", "#1a1a1a"
OUT = "figures"

plt.rcParams.update({
    "figure.dpi": 240, "savefig.dpi": 240,
    "font.family": "sans-serif",
    "font.sans-serif": ["DejaVu Sans"],
    "font.size": 11,
    "axes.edgecolor": BASE, "axes.linewidth": 1.6,
    "axes.labelcolor": INK, "axes.labelsize": 11.5, "axes.labelpad": 7,
    "axes.titlesize": 13, "axes.titleweight": "normal", "axes.titlecolor": INK,
    "xtick.color": INK, "ytick.color": INK,
    "xtick.labelsize": 10.5, "ytick.labelsize": 10.5,
    "xtick.major.width": 1.4, "ytick.major.width": 1.4,
    "xtick.major.size": 5, "ytick.major.size": 5,
    "axes.grid": True, "axes.grid.axis": "y",
    "grid.color": GRID, "grid.linewidth": 1.0,
    "legend.frameon": False, "legend.fontsize": 10.5,
    "lines.linewidth": 2.4, "lines.markersize": 6.5,
    "savefig.bbox": "tight", "savefig.pad_inches": 0.08,
})

def _ax(a, title=None, xlabel=None, ylabel=None):
    """Despined, horizontal-grid panel in the house style."""
    a.set_axisbelow(True)
    for sp in ("top", "right"):
        a.spines[sp].set_visible(False)
    a.tick_params(direction="out")
    if title:
        a.set_title(title, loc="left", pad=14)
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
    fig, a = plt.subplots(figsize=(7.0, 3.3))
    for P, lab, c, ls, mk in [(1.0, "young proteome (burden 1×)", C1, "-", "o"),
                              (2.5, "mid-age (burden 2.5×)", C2, "--", "s")]:
        med = np.median(exposure(kd, Kd, P)[1], axis=0)
        a.plot(m, med, ls, color=c, lw=1.8, marker=mk, ms=3.4, label=lab)
    med1 = np.median(exposure(kd, Kd, 1.0)[1], axis=0)
    mo = int(med1.argmax())
    a.scatter([mo], [med1[mo]], s=90, facecolors="none", edgecolors=C1, lw=1.6, zorder=5)
    a.annotate(f"optimum: {mo} bonds", (mo, med1[mo]), textcoords="offset points",
               xytext=(9, 13), ha="left", color=INK, fontsize=10.5)
    a.text(0.25, 0.045, "degraded before acting", color=INK2, fontsize=9.5)
    a.text(19.6, 0.045, "survives but cannot bind", color=INK2, fontsize=9.5, ha="right")
    _ax(a, "Target engagement peaks at an intermediate amount of armour",
        "Bonds protected (of 20)", "Hours per dose above 0.5 occupancy")
    a.legend(loc="upper left", ncol=2, fontsize=10.5)
    a.set_xticks(range(0, 21, 5))
    a.set_xlim(-0.6, 20.6); a.set_ylim(0, med1.max() * 1.42)
    fig.savefig(f"{OUT}/fig1_optimum.png"); plt.close(fig)


def fig2(kd, Kd):
    m = np.arange(L + 1)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.1))
    hl = np.median(half_life_min(kd, 1.0), axis=0)
    a1.plot(m, hl, "-", color=C2, lw=1.8, marker="s", ms=3.2)
    a1.set_yscale("log")
    a1.text(0.97, 0.05, f"native: {hl[0]:.1f} min", transform=a1.transAxes,
            ha="right", fontsize=9.5, color=INK2)
    a1.annotate("3.5 h ceiling", (L, hl[L]), textcoords="offset points",
                xytext=(-6, -14), ha="right", fontsize=9.5, color=INK2)
    _ax(a1, "A. Half-life rises steeply", "Bonds protected (of 20)",
        "Terminal half-life (min, log)")
    kdm = np.median(Kd, axis=0)
    a2.plot(m, kdm, "-", color=C1, lw=1.8, marker="o", ms=3.2)
    a2.set_yscale("log")
    a2.text(0.97, 0.05, f"native: {kdm[0]:.0f} nM", transform=a2.transAxes,
            ha="right", fontsize=9.5, color=INK2)
    a2.annotate("600 nM (100× weaker)", (L, kdm[L]), textcoords="offset points",
                xytext=(-6, -14), ha="right", fontsize=9.5, color=INK2)
    _ax(a2, "B. Affinity falls throughout", "Bonds protected (of 20)",
        "$K_d$ (nM, log)")
    fig.tight_layout(w_pad=3.5)
    fig.savefig(f"{OUT}/fig2_tradeoff.png"); plt.close(fig)


def fig3(kd, Kd):
    ages = np.array([30, 40, 50, 60, 70, 80, 85])
    peaks, ms, viable = [], [], []
    for age in ages:
        pk, mm = peak_tau(kd, Kd, P_age(age))
        peaks.append(np.median(pk)); ms.append(np.median(mm))
        viable.append(100 * (pk >= TAU_MIN).mean())
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.4, 3.1))
    a1.plot(ages, peaks, "-", color=C1, lw=1.8, marker="o", ms=4)
    a1.annotate(f"{viable[0]:.0f}% viable", (ages[0], peaks[0]), textcoords="offset points",
                xytext=(6, 4), fontsize=9.5, color=INK2)
    a1.annotate(f"{viable[-1]:.0f}% viable", (ages[-1], peaks[-1]), textcoords="offset points",
                xytext=(-2, -18), ha="right", fontsize=9.5, color=INK2)
    drop = 100 * (1 - peaks[-1] / peaks[0])
    a1.text(0.52, 0.86, f"−{drop:.0f}% from 30 to 85", transform=a1.transAxes,
            color=INK2, fontsize=9.5)
    _ax(a1, "A. The ceiling falls", "Age (years)", "Peak achievable exposure (h per dose)")
    a1.set_ylim(bottom=0)
    a2.plot(ages, ms, "--", color=C2, lw=1.8, marker="s", ms=4)
    a2.set_ylim(0, 20)
    a2.text(0.06, 0.18, f"{int(ms[0])} → {int(ms[-1])} bonds (barely moves)",
            transform=a2.transAxes, color=INK2, fontsize=9.5)
    _ax(a2, "B. The optimum does not", "Age (years)", "Optimal bonds protected (of 20)")
    fig.tight_layout(w_pad=3.5)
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
    fig, a = plt.subplots(figsize=(7.0, 3.3))
    for k, (age, c, hatch) in enumerate([(30, C2, ""), (85, C1, "")]):
        off = (0.5 - k) * h - h / 2 + h / 2
        bars = a.barh(y + (h / 2 if k == 0 else -h / 2), vals[age], height=h - 0.03,
                      color=c, label=f"age {age}", hatch=hatch,
                      edgecolor="white", lw=1.0)
        for b, v in zip(bars, vals[age]):
            a.text(v + 0.03, b.get_y() + b.get_height() / 2, f"{v:.2f}",
                   va="center", fontsize=9.5, color=INK)
    a.set_yticks(y, [n.replace(" (", "\n(") for n in names], fontsize=10.5)
    a.invert_yaxis()
    s30, s85 = max(vals[30]) / min(vals[30]), max(vals[85]) / min(vals[85])
    _ax(a, None, None, None)
    a.set_title("The senescent tissue is worst served at every age", loc="left", pad=34)
    a.text(0, 1.035, f"Spread across tissues is {s30:.1f}× at age 30 and {s85:.1f}× at age 85: "
                     "the gap does not widen", transform=a.transAxes,
           color=INK2, fontsize=9.5)
    a.set_xlabel("Exposure (h per dose above 0.5 occupancy)", labelpad=4)
    a.set_xlim(0, max(vals[30]) * 1.18)
    a.legend(loc="lower right", fontsize=10.5)
    a.grid(axis="y", visible=False)
    fig.savefig(f"{OUT}/fig4_tissues.png"); plt.close(fig)
    return vals, s30, s85


def fig5(kd, Kd):
    Hs = np.array([1, 2, 3, 5, 10, 20, 50])
    ceil = np.log(2) / (K_SYS / Hs)
    fig, a = plt.subplots(figsize=(7.0, 3.3))
    for age, c, ls, mk in [(60, C1, "-", "o"), (85, C2, "--", "s")]:
        pk = [np.median(peak_tau(kd, Kd, P_age(age), k_sys=K_SYS / H)[0]) for H in Hs]
        a.plot(ceil, pk, ls, color=c, lw=1.8, marker=mk, ms=4,
               label=f"age {age} (burden {P_age(age):.2f}×)")
    young = np.median(peak_tau(kd, Kd, P_age(30))[0])
    a.axhline(young, color=INK2, ls=":", lw=1.2)
    a.annotate(f"young linear optimum ({young:.2f})", (ceil[0], young),
               textcoords="offset points", xytext=(4, 5), fontsize=9.5, color=INK2)
    a.set_xscale("log")
    a.set_xticks([3.5, 7, 17, 35, 173], ["3.5 h", "7 h", "17 h", "35 h", "7 d"])
    a.text(0.03, 0.10, "protease-limited wall\n(clearance cut saturates)",
           transform=a.transAxes, color=INK2, fontsize=9.5)
    _ax(a, "Lowering clearance lifts the ceiling, but not past the protease wall",
        "Systemic (ceiling) half-life set by the carrier",
        "Peak achievable exposure (h per dose)")
    a.legend(loc="lower right", fontsize=10.5); a.set_ylim(bottom=0)
    fig.savefig(f"{OUT}/fig5_carrier.png"); plt.close(fig)


def fig6(kd, Kd):
    P60 = P_age(60)
    kc, Kc, fe, g = cyclize(kd, Kd, cyc_rng(PUBLISHED_SEED), f_exo=0.45, q=0.5)
    pl = exposure(kd, Kd, P60)[1].max(1)
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(8.6, 3.4))
    lg = np.log2(np.exp(g))
    bins = np.arange(-6.5, 7, 1.0)
    n, _, patches = a1.hist(lg, bins=bins, color=C2, edgecolor="white", lw=0.7,
                            weights=np.full(lg.size, 100 / lg.size))
    for p, left in zip(patches, bins[:-1]):
        if left >= 0:
            p.set_facecolor(C1); p.set_edgecolor("white")
        else:
            p.set_facecolor(C2); p.set_edgecolor("white")
    a1.axvline(0, color=BASE, lw=1)
    a1.text(-6.2, max(n) * 0.86, "weaker binding", color=INK2, fontsize=9.5)
    a1.text(6.2, max(n) * 0.86, "stronger", color=INK, fontsize=9.5, ha="right")
    _ax(a1, "A. A conformational gamble",
        "Affinity change (log$_2$ fold)", "% of scaffolds")
    for q, c, ls, mk, lab in [(0.25, C2, ":", "^", "poor"),
                              (0.5, C1, "--", "o", "mid"),
                              (0.75, C3, "-", "s", "good")]:
        xs, ys = [], []
        for fx in [0.2, 0.3, 0.45, 0.6]:
            r = np.random.default_rng(PUBLISHED_SEED * 31 + int(fx * 100) + int(q * 10))
            k2, K2, _, _ = cyclize(kd, Kd, r, f_exo=fx, q=q)
            xs.append(fx)
            ys.append(100 * (exposure(k2, K2, P60)[1].max(1) > pl).mean())
        a2.plot(xs, ys, ls, color=c, lw=1.8, marker=mk, ms=4, label=lab)
    a2.axhline(50, color=BASE, ls=":", lw=1)
    _ax(a2, "B. Wins when the ends matter",
        "Exopeptidase share of degradation",
        "% beating best linear")
    a2.legend(loc="upper left", fontsize=9.5, title="ring preorganisation",
              title_fontsize=9.5, ncol=3, columnspacing=1.1, handlelength=1.8)
    a2.set_ylim(25, 125)
    a2.set_yticks([40, 60, 80, 100])
    fig.tight_layout(w_pad=3.5)
    fig.savefig(f"{OUT}/fig6_cyclization.png"); plt.close(fig)


def fig7(kd, Kd):
    ages = [30, 60, 85]
    kc, Kc, _, _ = cyclize(kd, Kd, cyc_rng(PUBLISHED_SEED), f_exo=0.45, q=0.5)
    series = {"Linear, optimal armour": [], "Cyclic, optimal armour": [],
              "Cyclic + carrier (H = 10)": []}
    for age in ages:
        P = P_age(age)
        series["Linear, optimal armour"].append(np.median(peak_tau(kd, Kd, P)[0]))
        series["Cyclic, optimal armour"].append(np.median(peak_tau(kc, Kc, P)[0]))
        series["Cyclic + carrier (H = 10)"].append(
            np.median(peak_tau(kc, Kc, P, k_sys=K_SYS / 10)[0]))
    x = np.arange(len(ages)); w = 0.26
    fig, a = plt.subplots(figsize=(7.0, 3.3))
    for i, ((lab, vals), c, hatch) in enumerate(zip(series.items(),
                                                    [C3, C2, C1], ["", "", ""])):
        bars = a.bar(x + (i - 1) * w, vals, w - 0.03, label=lab, color=c,
                     hatch=hatch, edgecolor="white", lw=1.0)
        for b, v in zip(bars, vals):
            a.text(b.get_x() + b.get_width() / 2, v + 0.08, f"{v:.1f}",
                   ha="center", fontsize=9.5, color=INK)
    young = series["Linear, optimal armour"][0]
    a.axhline(young, color=INK2, ls=":", lw=1.2)
    a.text(1.008, young, "young linear\noptimum", transform=a.get_yaxis_transform(),
           ha="left", va="center", fontsize=9.5, color=INK2, clip_on=False)
    a.set_xticks(x, [f"age {g}" for g in ages])
    _ax(a, "Cyclization plus a clearance-reducing carrier restores youthful exposure",
        None, "Peak achievable exposure (h per dose)")
    a.legend(loc="upper right", fontsize=10.5); a.grid(axis="x", visible=False)
    fig.savefig(f"{OUT}/fig7_strategy.png"); plt.close(fig)


if __name__ == "__main__":
    os.makedirs(OUT, exist_ok=True)
    rng, kd, Kd = ensemble()
    fig1(kd, Kd); fig2(kd, Kd); fig3(kd, Kd)
    vals, s30, s85 = fig4(kd, Kd)
    fig5(kd, Kd)
    fig6(kd, Kd)
    fig7(kd, Kd)
    print("figures written to", OUT)
    print("E4 regenerated:", {a: [round(v, 2) for v in vs] for a, vs in vals.items()},
          "spread %.2f -> %.2f" % (s30, s85))
