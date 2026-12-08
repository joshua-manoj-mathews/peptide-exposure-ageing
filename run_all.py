#!/usr/bin/env python3
"""Run every experiment and write results/results.json."""
from peptide_exposure.experiments import run_all

if __name__ == "__main__":
    out = run_all()
    print("wrote results/results.json")
    a = out["across_seeds"]
    print("peak engagement age 30: %.3f [%.3f, %.3f]" % (a["peak30"]["mean"], a["peak30"]["lo"], a["peak30"]["hi"]))
    print("peak engagement age 85: %.3f [%.3f, %.3f]" % (a["peak85"]["mean"], a["peak85"]["lo"], a["peak85"]["hi"]))
    print("ceiling drop: %.1f%% [%.1f, %.1f]" % (a["drop"]["mean"], a["drop"]["lo"], a["drop"]["hi"]))
