"""Tidal strain against depth at GA04: the ApRES, the bending theory and what the profiling radar can say.

  (a) strain per metre of tide against depth. ApRES: line and 1-sigma band. Bending: the strain gradient of the
      beams fitted to the receivers' heights on GL1 and GL2 (no radar), passing through zero at the neutral depth
      of a column whose stiffness follows its firn density to the power 2 to 4. Profiling radar: the four lines
      pooled in a 625 m window at the site, 68% and 95%, from the pass jackknife (site_comparison.py).
  (b) strain at 130 m along the grounding zone: the profiling radar in windows, four lines pooled, the ApRES, and the
      same bending theory, from the beams of all four lines.

Writes figs/site_strain_profile.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/site_strain_profile.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), "diagnostics")]
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402
import site_comparison as sc  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402

THICK = 241.0                                   # ice thickness at the site on GL1 [m]
WINDOWS = (sc.SITE_KM, 0.10, 0.35, 0.60, 1.10, 1.60)


def neutral_depth(power):
    """Depth of zero bending strain when stiffness goes as (relative density)^power; the firn of the methods section."""
    d = np.linspace(0, THICK, 2000)
    b = np.log(1 / 0.35 - 1)
    E = (1 / (1 + np.exp(b + (np.log(1 / 0.81 - 1) - b) * d / 60))) ** power
    return (E * d).sum() / E.sum()


def bending_gradient(x_km=None):
    """Strain gradient [1e-5 per m of tide, per m of depth] of the receivers' elastic beams: at the site on the two
    lines beside it, or at distances x_km from the grounding line on all four (line x distance)."""
    D = vf.loadmat(os.path.join(gl.FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c, g = list(D.cases).index(vf.CASE), []
    for i, line in enumerate(np.atleast_1d(D.lines)):
        x, d = vf.site_x(line, "GA04")
        if x_km is None and d > 100:
            continue
        f = D.fits[c, i]
        xx, _, w2 = vf.beam(f.x0, f.E, f.h_spec)
        at = x if x_km is None else np.asarray(x_km) * 1e3 + gl.crossing(str(line.name)[-3:])
        g.append(-vf.LEVER * np.interp(at, xx, w2.real, left=0))
    return np.array(g) * 1e5


def profile(L, centre, half, z):
    """Tidal strain at depths z of one line's window, and its pass jackknife at each depth."""
    d = gl.distance(str(L.name)[-3:], L.lat, L.lon)
    S = sc.setup(L, np.where(np.abs(d - centre) <= half)[0], "5")
    every = np.ones(len(S["pr"]), bool)
    p = sc.solve(S, every)
    f = lambda q: q[0] + q[1] * 1e-2 * (z - sc.ZC)                # noqa: E731
    return f(p), sc.jackknife(np.array([f(sc.solve(S, (S["pr"] != k).all(1), p)) for k in np.unique(S["pr"])]))


def main():
    z = np.arange(70.0, 201.0, 5.0)
    i0 = int(np.argmin(np.abs(z - sc.ZC)))
    ice = sc.load("fine_igrams_ice.mat", "X")
    mean, err = [], []
    for c in WINDOWS:
        P = [profile(L, c, 0.31 if c == sc.SITE_KM else 0.25, z) for L in ice]
        w = np.array([1 / e ** 2 for _, e in P])
        mean.append((w * np.array([v for v, _ in P])).sum(0) / w.sum(0)); err.append(w.sum(0) ** -0.5)
    mean, err = np.array(mean), np.array(err)
    m, e = mean[:, i0], err[:, i0]
    print("radar at 130 m by window: " + ", ".join("%+.2f km %+.2f +/- %.2f" % q for q in zip(WINDOWS, m, e)))
    apr, sda = 0.80 - 0.0391 * (z - sc.ZC), np.hypot(0.11, 0.0016 * (z - sc.ZC))
    g = bending_gradient()
    zn = [neutral_depth(p) for p in (2, 4)]
    B = np.array([a * (z - n) for a in g for n in zn])
    print("bending: gradient %s e-7, zero at %.0f to %.0f m, strain at 130 m %+.2f to %+.2f; ApRES zero at %.0f m" % (
        np.round(g * 100, 2), zn[0], zn[1], B[:, i0].min(), B[:, i0].max(), sc.ZC + 0.80 / 0.0391))
    zb = np.mean(zn)
    win = []                                                     # the prediction averaged over each window, mean of the lines
    for c_ in WINDOWS:
        h_ = 0.31 if c_ == sc.SITE_KM else 0.25
        win.append((bending_gradient(np.linspace(c_ - h_, c_ + h_, 21)) * (sc.ZC - zb)).mean())
    win = np.array(win)
    chi = lambda q: ((m - q) ** 2 / e ** 2).sum()                 # noqa: E731
    print("bending at the windows: " + ", ".join("%+.2f" % q for q in win))
    print("radar against bending: chi2 %.1f for %d windows; against zero strain %.1f; site alone %+.1f sigma" % (chi(win), len(m), chi(0), (m[0] - win[0]) / e[0]))
    d = (mean[0] - apr) / np.hypot(err[0], sda)
    print("radar minus ApRES in sigma: " + ", ".join("%.0f m %+.1f" % (a, b) for a, b in zip(z[::4], d[::4])) + "; at 130 m %+.1f" % d[i0])

    ps.apply()
    fig, (a, b) = plt.subplots(1, 2, figsize=(ps.WIDTH * 0.86, 5.8), gridspec_kw=dict(wspace=0.28, left=0.09, right=0.985, top=0.82, bottom=0.13))
    a.fill_betweenx(z, mean[0] - 1.96 * err[0], mean[0] + 1.96 * err[0], color="#c6dbef", lw=0, zorder=1)
    a.fill_betweenx(z, mean[0] - err[0], mean[0] + err[0], color="#6baed6", lw=0, zorder=1)
    a.plot(mean[0], z, color=ps.RADAR, lw=ps.LW, zorder=2)
    a.fill_betweenx(z, B.min(0), B.max(0), color=ps.GREY, alpha=0.55, lw=0, zorder=3)
    a.fill_betweenx(z, apr - sda, apr + sda, color=ps.INDEPENDENT, alpha=0.4, lw=0, zorder=4)
    a.plot(apr, z, color=ps.INDEPENDENT, lw=ps.LW + 0.6, zorder=5)
    a.axvline(0, **ps.REFERENCE)
    a.set_ylim(200, 70); a.set_xlim(-9, 6)
    a.set_xlabel(r"Tidal strain [$10^{-5}$ m$^{-1}$]"); a.set_ylabel("Depth [m]")
    b.axhline(0, **ps.REFERENCE); b.axvline(0, **ps.REFERENCE)
    xb = np.linspace(-0.5, 1.9, 121)
    Gb = bending_gradient(xb)
    Q = np.array([row * (sc.ZC - n) for row in Gb for n in zn])
    b.fill_between(xb, Q.min(0), Q.max(0), color=ps.GREY, alpha=0.55, lw=0, zorder=2)
    b.errorbar(WINDOWS, m, yerr=e, ls="none", marker="o", ms=9, lw=1.6, color=ps.RADAR, zorder=3, **ps.OUTLINE)
    b.errorbar([sc.SITE_KM], [0.80], yerr=[0.11], marker="*", ms=18, color=ps.INDEPENDENT, zorder=4, **ps.OUTLINE)
    b.set_xlim(-0.5, 1.9); b.set_ylim(-2.6, 2.6)
    b.set_xlabel(gl.AXIS_LABEL); b.set_ylabel(r"Strain at 130 m [$10^{-5}$ m$^{-1}$]")
    for ax, l in ((a, "a"), (b, "b")):
        ps.grid(ax); ps.letter_above(ax, l, dy=0.27)
    ps.key(fig, [Line2D([], [], color=ps.INDEPENDENT, marker="*", ms=13, lw=ps.LW + 0.6, label="ApRES", **ps.OUTLINE),
                 Patch(facecolor=ps.GREY, alpha=0.55, label="Bending with firn"),
                 Line2D([], [], color=ps.RADAR, marker="o", ms=8, lw=ps.LW, label="Profiling radar", **ps.OUTLINE),
                 Patch(facecolor="#6baed6", label="68%"), Patch(facecolor="#c6dbef", label="95%")], columnspacing=1.2, handlelength=1.8)
    print(ps.save_checked(fig, os.path.join(gl.FIGS, "site_strain_profile")))


if __name__ == "__main__":
    main()
