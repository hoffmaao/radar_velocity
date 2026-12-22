"""Viscous strain rate and firn compaction along the camp-to-McMurdo transect.

Reads figs/transect_strain.mat (scripts/diagnostics/transect_strain.m) and
draws, against distance from the EastWind camp:
  (a) the vertical strain rate below the firn per 200 m block from the
      range-bin (coarse) displacements, with the trip-jackknife sigma and
      a 2 km running median; the same from the phase-refined (fine)
      displacements where the pairs are coherent; and the two same-season
      null pairs through the identical chain (the apparent strain the
      method makes from nothing);
  (b) the firn compaction rate, the same way;
  (c) the Feb -> Dec 2024 displacement rate of every layer relative to the
      surface (coarse stage), referenced to each block's value at the base
      of the firn, with the tracked ice base. The white and black dots
      mark the camp and McMurdo ends of the line.

Morrow et al. (2026) style (paperstyle.py). Run with the figure env:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/transect_strain.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paperstyle as ps  # noqa: E402
import transect_data as td  # noqa: E402


def main():
    D = td.load()
    x = D["x"]
    ps.apply()
    fig, axs = plt.subplots(3, 1, figsize=(ps.WIDTH, 10.5), sharex=True,
                            gridspec_kw=dict(height_ratios=[1, 1, 1.25], hspace=0.16))
    for ax, f, scale, lab in [(axs[0], "eps_v", 1e3, r"Strain rate [$10^{-3}$ yr$^{-1}$]"),
                              (axs[1], "C", 1.0, r"Firn compaction [m yr$^{-1}$]")]:
        c, fi = D["coarse"], D["fine"]
        ax.axhline(0, **ps.REFERENCE)
        ax.plot(x, c["null_" + f][0] * scale, "o", color=ps.NULL, ms=4.5, alpha=0.75, **ps.OUTLINE)
        ax.plot(x, c["null_" + f][1] * scale, "s", color=ps.NULL, ms=4.5, alpha=0.75, mfc="white", mec=ps.NULL, mew=1.0)
        ax.errorbar(x, c[f] * scale, yerr=c[f + "_sd"] * scale, fmt="o", color=ps.COARSE, ms=5, lw=0.9,
                    capsize=0, ecolor=ps.COARSE, **ps.OUTLINE)
        ax.plot(x, td.running_median(x, c[f] * scale), color=ps.COARSE, lw=ps.LW)
        ok = np.isfinite(fi[f])
        ax.errorbar(x[ok], fi[f][ok] * scale, yerr=fi[f + "_sd"][ok] * scale, fmt="D", color=ps.RADAR, ms=5.5,
                    lw=0.9, capsize=0, ecolor=ps.RADAR, **ps.OUTLINE)
        ax.set_ylabel(lab)
        v = np.r_[c[f] * scale, c["null_" + f].ravel() * scale]
        lo, hi = np.nanpercentile(v, [2, 98])
        pad = 0.5 * (hi - lo)                       # limits not tight around the values
        ax.set_ylim(lo - pad, hi + pad)
        ps.grid(ax)

    # (c) displacement-rate section, coarse stage, referenced at the base of the firn
    ax = axs[2]
    z = D["z"]
    A = D["coarse"]["dh"] / D["dt_yr"]
    kf = np.argmin(np.abs(z - D["z_firn"]))
    A = A - np.nanmedian(A[max(kf - 1, 0):kf + 2], axis=0)[None, :]
    A = np.where(z[:, None] <= np.where(np.isfinite(D["z_base"]), D["z_base"], np.inf)[None, :], A, np.nan)
    vmax = 2.0 * np.nanpercentile(np.abs(A), 90)
    vmax = float(np.ceil(vmax * 10) / 10)
    # blocks are not contiguous across the section breaks: draw each column at its own width
    dx = np.median(np.diff(x))
    cmap = ps.discrete("vik")
    for k in range(len(x)):
        pc = ax.pcolormesh([x[k] - dx / 2, x[k] + dx / 2], td.edges(z), A[:, k:k + 1], cmap=cmap,
                           vmin=-vmax, vmax=vmax, shading="flat", rasterized=True)
    ax.plot(x, D["z_base"], ".", color=ps.BLACK, ms=4)
    ax.axhline(D["z_firn"], **ps.REFERENCE)
    ax.set_ylim(np.nanmax(D["z_base"]) + 25, 0)
    ax.set_ylabel("Depth [m]")
    ax.set_xlabel("Distance from camp [km]")
    # the line's two ends, just above the frame so they cover neither data nor tick labels
    tr = ax.get_xaxis_transform()
    ax.plot(x.min(), 1.035, transform=tr, clip_on=False, zorder=8, **ps.LINE_START)
    ax.plot(x.max(), 1.035, transform=tr, clip_on=False, zorder=8, **ps.LINE_END)
    fig.subplots_adjust(left=0.085, right=0.9, top=0.945, bottom=0.07)
    ps.row_colorbar(fig, pc, ax, r"Displacement rate [m yr$^{-1}$]")
    for a, l in zip(axs, "abc"):
        # clear of the line-start dot over panel c's corner
        ps.letter_above(a, l, dx=-0.34 if l == "c" else -0.10)
    h = [Line2D([], [], marker="o", color=ps.COARSE, lw=ps.LW, ms=6, **ps.OUTLINE, label="Range bins")]
    if np.isfinite(D["fine"]["eps_v"]).any():
        h.append(Line2D([], [], marker="D", color=ps.RADAR, ls="none", ms=6, **ps.OUTLINE, label="With phase"))
    h += [Line2D([], [], marker="o", color=ps.NULL, ls="none", ms=6, **ps.OUTLINE, label="February null"),
          Line2D([], [], marker="s", mfc="white", mec=ps.NULL, mew=1.0, ls="none", ms=6, label="December null")]
    ps.key(fig, h, over=axs)
    print(ps.save_checked(fig, os.path.join(td.FIGS, "transect_strain")))


if __name__ == "__main__":
    main()
