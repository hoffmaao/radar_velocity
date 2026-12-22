"""The tide, the secular strain rate and the strain rate the tide drives, against distance from the grounding line.

  (a) the driving signal: the CATS2008 tide at the site, the time of every
      radar pass of the four 2022 lines, and the span of the ApRES record;
  (b) the secular vertical strain rate below the firn, the slope with depth
      of the stack's secular rate over the same depths. The stack saves no
      jackknife of it, so line and band are the median of the blocks in each
      0.5 km bin and its standard error from their scatter;
  (c) the peak tidal vertical strain rate in the middle of the ice below
      the firn: the strain per metre of tide (slope with depth of the
      stack referenced at 60 m, quadratic over 70 m to 30 m above the
      base) times the fastest tide of the survey;
  (d) the change of that tidal strain rate with depth, which bending produces
      and uniform stretching does not.

Black line and band in (c), (d): inverse-variance mean of the four lines in 0.5 km
bins, one sigma. Star: the ApRES at GA04 over 70-200 m, the same middle
depth as the radar blocks beside it. Distance is along each line from its
crossing of the MEaSUREs grounding line (data/EAGER_2022_grounding_line.csv).
Positive is vertical extension: over time in (b), while the tide rises
in (c).

Writes figs/tidal_strain_rates.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/tidal_strain_rates.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.io import loadmat

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), "diagnostics")]
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402
import apres_tidal_phase as ap  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402
from tidal_reality_check import load, below_firn_fits, binned  # noqa: E402
from tidal_velocity_movie import tide_series, LINES  # noqa: E402

FIGS = vf.FIGS
YEAR_H = 8766.0
DAY0 = 1670371200.0        # 7 December 2022 00:00 UTC
Z_APRES = (70.0, 200.0)
SITE = "GA04"


def apres():
    """Tidal strain and its gradient (per metre of tide), and secular strain rate [1/yr], each (value, sigma)."""
    S = getattr(loadmat(os.path.join(FIGS, "apres_pairs.mat"), squeeze_me=True, struct_as_record=False)["A"], SITE)
    t1, t2, dt = (np.atleast_1d(getattr(S, k)).astype(float) for k in ("t1", "t2", "dt"))
    use = dt <= ap.MAX_DT
    ap.Z_FIT = Z_APRES
    fi, fq, _ = ap.regressors(SITE, False)["all"]
    X = np.c_[dt, fi(t2) - fi(t1), fq(t2) - fq(t1)]
    bl = np.floor((t1 - t1.min()) / (ap.BLOCK_H * 3600)).astype(int)
    out = []
    for y in ap.pair_strain(np.asarray(S.z, float), np.atleast_2d(S.DH), np.atleast_2d(S.DHE)):
        p, J, n, _, _ = ap.fit(y[use], X[use], bl[use])
        out.append((p, np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0))))
    (s, ss), (g, gs) = out
    return (s[1], ss[1]), (g[1], gs[1]), (s[0] * 365.25, ss[0] * 365.25), (t1[use].min(), t2[use].max())


def main():
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    t, h = tide_series()
    rate = np.abs(np.gradient(h, t)).max() * 3600                     # m per h
    k = rate * YEAR_H                                                 # strain per m of tide -> 1/yr at the fastest tide
    R60 = load("tidal_stack_nozc_ref60.mat")
    rows = below_firn_fits(R60)
    (s, ss), (g, gs), (v, vs), span = apres()
    print("fastest tide %.3f m/h; tide range over the window %.2f m" % (rate, np.ptp(h)))
    xa = []
    for line in np.atleast_1d(D.lines):
        n = str(line.name).split("_")[-1]
        xg, d = vf.site_x(line, SITE)
        if d <= 100:
            xa.append((xg - gl.crossing(n)) / 1e3)
    print("GA04 is %s km from the grounding line on the near lines" % ", ".join("%.2f" % q for q in xa))
    xa = np.mean(xa)
    print("ApRES: peak tidal strain rate %+.1f +/- %.1f e-3 /yr, gradient %+.2f +/- %.2f e-4 /yr/m; secular %+.1f +/- %.1f e-3 /yr" % (
        s * k * 1e3, ss * k * 1e3, g * k * 1e4, gs * k * 1e4, v * 1e3, vs * 1e3))

    ps.apply()
    fig = plt.figure(figsize=(ps.WIDTH, 8.0))
    gs_ = fig.add_gridspec(2, 3, height_ratios=[0.62, 1], hspace=0.56, wspace=0.36, left=0.075, right=0.985, top=0.845, bottom=0.09)
    axa = fig.add_subplot(gs_[0, :])
    axs, axb, axc = (fig.add_subplot(gs_[1, j]) for j in range(3))
    axa.axhline(0, **ps.REFERENCE)
    axa.plot((t - DAY0) / 86400 + 7, h, color=ps.FIT, lw=ps.LW, zorder=2)
    for line in np.atleast_1d(D.lines):
        n = str(line.name).split("_")[-1]
        ok = np.asarray(line.pass_ok).astype(bool) & np.isfinite(np.asarray(line.tmid, float))
        tm = np.asarray(line.tmid, float)[ok]
        axa.plot((tm - DAY0) / 86400 + 7, np.interp(tm, t, h), ls="none", color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], ms=7, zorder=3, **ps.OUTLINE)
    axa.plot((np.array(span) - DAY0) / 86400 + 7, [-0.68] * 2, color=ps.OUT, lw=6, solid_capstyle="butt", zorder=2)
    axa.set_xlim(7, 13.5); axa.set_ylim(-0.8, 0.8)
    axa.set_xlabel("Day of December 2022 [UTC]"); axa.set_ylabel("Tide [m]")
    for ax, iv, scale, a, sa, lab in ((axb, 2, 1e3 * k, s, ss, r"Peak tidal strain rate [$10^{-3}$ yr$^{-1}$]"),
                                      (axc, 4, 1e4 * k, g, gs, r"Tidal gradient [$10^{-4}$ yr$^{-1}$ m$^{-1}$]")):
        ax.axhline(0, **ps.REFERENCE); ax.axvline(0, **ps.REFERENCE)
        for n in LINES:
            q = np.array([(r[1], r[iv], r[iv + 1]) for r in rows if r[0] == str(n).split("_")[-1]], float)
            m = str(n).split("_")[-1]
            ax.errorbar(q[:, 0], q[:, 1] * scale, yerr=q[:, 2] * scale, ls="none", lw=0.9, ms=6, alpha=0.75, color=ps.LINE_COLOR[m], marker=ps.LINE_MARKER[m], zorder=3, **ps.OUTLINE)
        b = binned(rows, iv, iv + 1)
        ax.fill_between(b[:, 0], (b[:, 1] - b[:, 2]) * scale, (b[:, 1] + b[:, 2]) * scale, color=ps.BAND, lw=0, zorder=1)
        ax.plot(b[:, 0], b[:, 1] * scale, color=ps.FIT, lw=ps.LW, zorder=2)
        ax.errorbar([xa], [a * scale], yerr=[sa * scale], color=ps.FIT, marker="*", ms=17, zorder=6, **ps.OUTLINE)
        print(lab)
        for r in b:
            print("  %+.1f km  %+.2f +/- %.2f (%.1f sigma, chi2/dof %.1f, n %d)" % (r[0], r[1] * scale, r[2] * scale, r[1] / r[2], r[3], r[4]))
        ax.set_xlim(-0.75, 4.75)
        ax.set_ylabel(lab)
    sec = []
    for o in R60:
        z, n = np.asarray(o.zsel, float), str(o.name).split("_")[-1]
        for b in range(len(o.x_sea)):
            m = (z >= 70) & (z <= o.base[b] - 30) & np.isfinite(o.v_t[:, b])
            if m.sum() >= 6:
                sec.append((n, (float(o.x_sea[b]) - gl.crossing(n)) / 1e3, np.polyfit(z[m], o.v_t[m, b], 1)[0] * 365.25 * 1e3))
    axs.axhline(0, **ps.REFERENCE); axs.axvline(0, **ps.REFERENCE)
    for n in ("GL1", "GL2", "GL3", "GL4"):
        q = np.array([r[1:] for r in sec if r[0] == n])
        axs.plot(q[:, 0], q[:, 1], ls="none", ms=6, alpha=0.75, color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], zorder=3, **ps.OUTLINE)
    q, med = np.array([r[1:] for r in sec]), []
    print("Secular strain rate [1e-3 /yr]")
    for c in np.arange(-0.25, 4.3, 0.5):
        w = q[(q[:, 0] >= c - 0.25) & (q[:, 0] < c + 0.25), 1]
        if len(w) >= 3:
            med.append((c, np.median(w), 1.253 * 1.4826 * np.median(np.abs(w - np.median(w))) / np.sqrt(len(w))))
            print("  %+.2f km  %+.1f +/- %.1f (n %d)" % (*med[-1], len(w)))
    med = np.array(med)
    axs.fill_between(med[:, 0], med[:, 1] - med[:, 2], med[:, 1] + med[:, 2], color=ps.BAND, lw=0, zorder=1)
    axs.plot(med[:, 0], med[:, 1], color=ps.FIT, lw=ps.LW, zorder=2)
    axs.errorbar([xa], [v * 1e3], yerr=[vs * 1e3], color=ps.FIT, marker="*", ms=17, zorder=6, **ps.OUTLINE)
    axs.set_xlim(-0.75, 4.75); axs.set_ylim(-60, 60)
    axs.set_ylabel(r"Secular strain rate [$10^{-3}$ yr$^{-1}$]")
    out = [r for r in sec if abs(r[2]) > 60]
    print("outside panel b's range:", out)
    axb.set_ylim(-60, 60); axc.set_ylim(-40, 40)
    axb.set_xlabel(gl.AXIS_LABEL)
    for ax, l in zip((axa, axs, axb, axc), "abcd"):
        ps.grid(ax); ps.letter_above(ax, l, dy=0.28)
    hd = [Line2D([], [], color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], ls="none", ms=8, label="Line " + n, **ps.OUTLINE) for n in ("GL1", "GL2", "GL3", "GL4")]
    hd += [Line2D([], [], color=ps.FIT, marker="*", ms=15, ls="none", label="ApRES at GA04", **ps.OUTLINE),
           Line2D([], [], color=ps.FIT, lw=ps.LW, label="Tide (a), average of lines (b-d)"),
           Line2D([], [], color=ps.OUT, lw=6, label="ApRES record")]
    ps.key(fig, hd, ncol=4, columnspacing=1.2, handlelength=1.8, handletextpad=0.5)
    print(ps.save_checked(fig, os.path.join(FIGS, "tidal_strain_rates")))


if __name__ == "__main__":
    main()
