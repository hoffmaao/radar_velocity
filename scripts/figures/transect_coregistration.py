"""What the coarse coregistration buys the phase, and what changed in the ice.

Reads figs/transect_strain.mat (scripts/diagnostics/transect_strain.m):
  (a) coherence of every pair and block in the firn AFTER the depth-varying
      range-bin offset is removed, against the cross-track separation of
      the two tracks over that block: the pairs a season apart and the two
      same-season null pairs;
  (b) the same coherence against what it was BEFORE the offset was removed
      (pairs a season apart only; the dashed line is no change);
  (c) the change in the layering between the seasons, by depth and
      distance from the camp: the peak correlation of the layer envelopes
      of the pairs a season apart (median over the four pairs) minus that
      of the worse null pair. Near zero the layering is as alike across
      the year as within a season; strongly negative, the scattering
      structure itself changed. The white and black dots mark the camp and
      McMurdo ends of the line.

Morrow et al. (2026) style (paperstyle.py). Run with the figure env:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/transect_coregistration.py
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
    z, x = D["z"], D["x"]
    firn = z < D["z_firn"]
    med = lambda a: np.nanmedian(a[firn], axis=0)  # noqa: E731
    ps.apply()
    fig = plt.figure(figsize=(ps.WIDTH, 9.6))
    gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.05], hspace=0.36, wspace=0.24,
                          left=0.085, right=0.9, top=0.9, bottom=0.075)
    axa, axb, axc = fig.add_subplot(gs[0, 0]), fig.add_subplot(gs[0, 1]), fig.add_subplot(gs[1, :])

    c1, c0 = med(D["coh"]), med(D["coh0"])          # (np, nb)
    axa.plot(np.maximum(D["B"], 0.05).ravel(), c1.ravel(), "o", color=ps.RADAR, ms=4.5, alpha=0.6, **ps.OUTLINE)
    n1 = med(D["null_coh"])
    axa.plot(np.maximum(D["null_B"][0], 0.05), n1[0], "o", color=ps.NULL, ms=4.5, alpha=0.6, **ps.OUTLINE)
    axa.plot(np.maximum(D["null_B"][1], 0.05), n1[1], "s", mfc="white", mec=ps.NULL, mew=1.0, ms=4.5, ls="none")
    axa.set_xscale("log")
    axa.set_ylim(0, 1.05)
    axa.set_xlabel("Track separation [m]")
    axa.set_ylabel("Coherence after")
    axb.plot([0, 1], [0, 1], **ps.REFERENCE)
    axb.plot(c0.ravel(), c1.ravel(), "o", color=ps.RADAR, ms=4.5, alpha=0.6, **ps.OUTLINE)
    lim = 1.25 * np.nanmax(np.r_[c0.ravel(), c1.ravel()])
    axb.set_xlim(0, lim)
    axb.set_ylim(0, lim)
    axb.set_xlabel("Coherence before")
    axb.set_ylabel("Coherence after")
    for ax in (axa, axb):
        ps.grid(ax)

    dr = np.nanmedian(D["r"], axis=1) - np.nanmin(D["null_r"], axis=1)
    dr = np.where(z[:, None] <= np.where(np.isfinite(D["z_base"]), D["z_base"], np.inf)[None, :], dr, np.nan)
    dx = np.median(np.diff(x))
    cmap = ps.discrete("vik")
    for k in range(len(x)):
        pc = axc.pcolormesh([x[k] - dx / 2, x[k] + dx / 2], td.edges(z), dr[:, k:k + 1], cmap=cmap,
                            vmin=-1, vmax=1, shading="flat", rasterized=True)
    axc.plot(x, D["z_base"], ".", color=ps.BLACK, ms=4)
    axc.axhline(D["z_firn"], **ps.REFERENCE)
    axc.set_ylim(np.nanmax(D["z_base"]) + 25, 0)
    axc.set_xlabel("Distance from camp [km]")
    axc.set_ylabel("Depth [m]")
    # the line's two ends, just above the frame so they cover neither data nor tick labels
    tr = axc.get_xaxis_transform()
    axc.plot(x.min(), 1.035, transform=tr, clip_on=False, zorder=8, **ps.LINE_START)
    axc.plot(x.max(), 1.035, transform=tr, clip_on=False, zorder=8, **ps.LINE_END)
    ps.row_colorbar(fig, pc, axc, "Correlation change")
    for ax, l in zip((axa, axb, axc), "abc"):
        # clear of the line-start dot over panel c's corner
        ps.letter_above(ax, l, dx=-0.34 if l == "c" else -0.10)
    h = [Line2D([], [], marker="o", color=ps.RADAR, ls="none", ms=6, **ps.OUTLINE, label="Pairs a season apart"),
         Line2D([], [], marker="o", color=ps.NULL, ls="none", ms=6, **ps.OUTLINE, label="February null pair"),
         Line2D([], [], marker="s", mfc="white", mec=ps.NULL, mew=1.0, ls="none", ms=6, label="December null pair")]
    ps.key(fig, h, over=(axa, axb))
    print(ps.save_checked(fig, os.path.join(td.FIGS, "transect_coregistration")))


if __name__ == "__main__":
    main()
