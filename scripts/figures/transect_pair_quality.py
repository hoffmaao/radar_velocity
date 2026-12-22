"""Coherence and layer delay down the column, every pair of every transect section.

Reads figs/transect_pair_quality.mat (scripts/diagnostics/
transect_pair_quality.m) and draws, per section of the camp-to-McMurdo
transect, the along-track median coherence and the along-track median
layer-envelope delay against time below the surface. The ~320-day Feb x Dec
pairs are drawn together; the two same-season pairs (Feb out/back, a day
apart; Dec out/back, ~2 h apart) are the null tests the interannual delay
profile has to stand clear of.

Run with the figure env:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/transect_pair_quality.py
"""
import os
import sys

import numpy as np
import matplotlib.pyplot as plt
from scipy.io import loadmat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grl_style  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))

C_INTER = "#3a5f8f"   # Feb x Dec
C_FEB = "#c0392b"     # Feb out x back
C_DEC = "#7f7f7f"     # Dec out x back


def style_of(p):
    if abs(p["dt"]) > 5:
        return C_INTER, 1.0, "Feb x Dec"
    if p["trip_i"].startswith("2024-02"):
        return C_FEB, 1.3, "Feb null"
    return C_DEC, 1.3, "Dec null"


def main():
    M = loadmat(os.path.join(FIGS, "transect_pair_quality.mat"), squeeze_me=True, struct_as_record=False)
    OUT = np.atleast_1d(M["OUT"])
    grl_style.apply()
    n = len(OUT)
    fig, axs = plt.subplots(2, n, figsize=grl_style.figsize(grl_style.TWO_COL_MM, 0.62),
                            sharey=True, squeeze=False)
    letters = iter("abcdefghijklmnop")
    for c, sec in enumerate(OUT):
        sd = {k: getattr(sec, k) for k in sec._fieldnames}
        P = [dict(trip_i=p.trip_i, trip_j=p.trip_j, dt=float(p.dt_days),
                  coh=np.atleast_1d(p.coh_prof).astype(float),
                  dz=np.atleast_1d(p.delay_twtt).astype(float) * 1e6,
                  dl=np.atleast_1d(p.delay_med_ns).astype(float))
             for p in np.atleast_1d(sd["pairs"])]
        tw = np.atleast_1d(sd["twtt"]).astype(float) * 1e6
        ax0, ax1 = axs[0, c], axs[1, c]
        seen = set()
        for p in sorted(P, key=lambda q: abs(q["dt"]) < 5):   # nulls drawn last, on top
            col, lw, lab = style_of(p)
            kw = dict(color=col, lw=lw, label=None if lab in seen else lab)
            seen.add(lab)
            ax0.plot(p["coh"], tw, **kw)
            ax1.plot(p["dl"], p["dz"], marker="o", ms=2.2, **kw)
        ax0.set_xlim(0, 1)
        ax1.axvline(0, color="k", lw=0.5)
        for ax in (ax0, ax1):
            ax.set_title(f"({next(letters)})", loc="left")
        ax0.set_xlabel("Coherence")
        ax1.set_xlabel("Delay (ns)")
        ax0.text(0.97, 0.03, str(sd["section"]).replace("EW_MCM_", ""), transform=ax0.transAxes,
                 ha="right", va="bottom")
    for r in range(2):
        axs[r, 0].set_ylabel("Two-way time (µs)")
    axs[0, 0].set_ylim(3.0, 0)
    axs[0, 0].legend(loc="lower left", frameon=False, handlelength=1.2)
    fig.tight_layout()
    out = os.path.join(FIGS, "transect_pair_quality.png")
    fig.savefig(out, dpi=400)
    print("wrote", out)


if __name__ == "__main__":
    main()
