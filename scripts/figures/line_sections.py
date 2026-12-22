"""Tidal response over the radargram it was measured in, one figure per 2022 line.

  (a) the column change over the top 100 m per metre of tide: every 125 m
      block with its 1-sigma, and the profile through them, a local mean
      with inverse-variance weights times a tricube kernel WIN_KM wide
      (that width is the resolution; the curve is only sampled finer);
  (b) the radargram (multi-pass incoherent power); the dashed line is the
      100 m the response above is measured over.

Both against the distance along the line from the grounding line. Blocks
beyond panel a's range are open triangles on its edge. The dots above (b)
mark the line's first (white) and last (black) column, as on the maps.

Inputs: data/EAGER_2022_section_blocks.csv (server:
scripts/diagnostics/export_section_blocks.m) and figs/radargrams_nozc.mat.
Writes figs/EAGER_2022_<line>_section.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/line_sections.py
"""
import csv
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402
from line_profiles import END_KEYS, LINES, draw_radargram, radargram  # noqa: E402

BLOCKS = os.path.join(gl.ROOT, "data", "EAGER_2022_section_blocks.csv")
REF_DEPTH = 100.0       # m: the column the response is measured over
WIN_KM = 0.5            # full width of the kernel
MIN_BLOCKS = 3          # a window needs this many


def smooth(x, v, sd):
    """The kernel mean and its standard error (blocks taken as independent)."""
    xg = np.arange(x.min(), x.max(), 0.025)
    m, s = np.full(xg.size, np.nan), np.full(xg.size, np.nan)
    for k, c in enumerate(xg):
        u = np.abs(x - c) / (WIN_KM / 2)
        n = u < 1
        if n.sum() >= MIN_BLOCKS:
            w = (1 - u[n] ** 3) ** 3 / sd[n] ** 2
            m[k], s[k] = (w * v[n]).sum() / w.sum(), np.sqrt((w ** 2 * sd[n] ** 2).sum()) / w.sum()
    return xg, m, s


def draw(ln, rows):
    x = gl.distance(ln, [float(r["lat"]) for r in rows], [float(r["lon"]) for r in rows])
    v, sd = (np.array([float(r[k]) for r in rows]) for k in ("response_mm_per_m", "response_sd"))
    G = radargram(ln)
    fig = plt.figure(figsize=(ps.WIDTH, 9.0))
    gs = fig.add_gridspec(2, 1, height_ratios=[1.1, 1.35], hspace=0.2, left=0.09, right=0.9, top=0.9, bottom=0.08)
    ax = [fig.add_subplot(gs[k, 0]) for k in range(2)]
    xg, m, s = smooth(x, v, sd)
    top = 11.0                                               # one range for the four lines
    a = ax[0]
    a.axhline(0, **ps.REFERENCE)
    a.fill_between(xg, m - s, m + s, color=ps.RADAR, alpha=0.2, lw=0, zorder=1)
    a.plot(xg, m, color=ps.RADAR, lw=ps.LW + 0.6, zorder=4)
    n = np.abs(v) <= top
    a.errorbar(x[n], v[n], yerr=sd[n], ls="none", marker="o", ms=6, lw=1.0, color=ps.OUT, zorder=3, **ps.OUTLINE)
    for q, mk, y in ((v > top, "^", 0.94 * top), (v < -top, "v", -0.94 * top)):
        a.plot(x[q], np.full(q.sum(), y), ls="none", marker=mk, ms=8, color="white", zorder=3, **ps.OUTLINE)
    a.set_ylim(-top, top)
    a.set_yticks(np.arange(-10, 11, 5))
    a.set_ylabel(r"Tidal displacement [mm m$^{-1}$]")
    a.tick_params(labelbottom=False)
    ps.grid(a)
    draw_radargram(fig, ax[1], G)
    ax[1].axhline(REF_DEPTH, color=ps.RADAR, lw=1.6, ls="--")
    for b, l in zip(ax, "ab"):
        b.axvline(0, **ps.REFERENCE)
        b.set_xlim(min(G["x"][0], x.min()) - 0.08, max(G["x"][-1], x.max()) + 0.08)
        ps.letter_above(b, l, dx=-0.55, dy=0.12)
    fig.align_ylabels(ax)
    h = [Line2D([], [], ls="none", marker="o", ms=6, color=ps.OUT, label="Radar, 125 m blocks", **ps.OUTLINE),
         Line2D([], [], color=ps.RADAR, lw=ps.LW + 0.6, label="500 m mean"),
         Line2D([], [], color=ps.RADAR, lw=1.6, ls="--", label="100 m depth")]
    if not n.all():
        h.append(Line2D([], [], ls="none", marker="^", ms=8, color="white", label="Beyond the axis", **ps.OUTLINE))
    ps.key(fig, h + END_KEYS, columnspacing=0.9, handlelength=1.7, handletextpad=0.35)
    fn = ps.save_checked(fig, os.path.join(gl.FIGS, "EAGER_2022_%s_section" % ln))
    plt.close(fig)
    return fn[1], (~n).sum()


def main():
    ps.apply()
    R = list(csv.DictReader(open(BLOCKS)))
    for ln in LINES:
        fn, out = draw(ln, [r for r in R if r["line"] == ln])
        print("wrote %s, %d blocks beyond the axis" % (fn, out))


if __name__ == "__main__":
    main()
