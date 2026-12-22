"""The effective elastic modulus along the 2022 lines from two independent data sets: the receivers, and the radar.

Two estimates that share no observation:

  receivers  the surface admittance of the GNSS heights alone
             (scripts/diagnostics/elastic_modulus.m, case 'a(x) only';
             patches from scripts/figures/elasticity_map.m,
             figs/elasticity_patches_shape.mat),
  radar      the gradient of tidal strain with depth below the firn alone,
             no receiver heights (scripts/diagnostics/elastic_modulus_strain.m,
             figs/elasticity_strain_gradient.mat): amplitude fixed at the
             floating far field, modulus and clamp free.

A joint fit of the two is NOT drawn: the surface rows outweigh the strain
rows, so it returns the receivers' modulus whatever the radar says.

  (a) receivers, (b) radar: the modulus refitted inside a 1 km patch
      sliding along each line (rest of the beam at that line's own fit),
      with the profile-likelihood interval. Only patches bounded on both
      sides are drawn: an unbounded patch is the data saying it cannot
      know, and the radar alone bounds few of them, so (b) is points, not
      a profile. Grey in (a): the constant-modulus control of the same
      inversion, the lines' median. Neighbouring patches are not
      independent (about three independent values per line).
  (c) whole-line moduli, each line and the four together, receivers
      (filled) and radar (open) with their intervals. The band is the
      5-95% range of what the radar's estimator returns when its data are
      drawn from the RECEIVERS' beams with the lines' own noise (its
      median the line through it): the radar agrees with the receivers
      where its open marker lies inside the band.

Distance is along the survey from its landward end (EPSG:3031 rotated so
the survey runs along x): a coordinate that owes nothing to either fit.

Writes figs/elasticity_profile.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/elasticity_profile.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from matplotlib.ticker import FixedLocator, FuncFormatter, NullFormatter
from scipy.io import loadmat
import pyproj

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paperstyle as ps  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))
LINES = ("GL1", "GL2", "GL3", "GL4")
E_LIM = (0.1, 40.0)     # GPa


def load(fn, key):
    return loadmat(os.path.join(FIGS, fn), squeeze_me=True, struct_as_record=False)[key]


def survey_frame(lines):
    """Distance along the survey [km] from its landward end, for lat, lon; lines carry lat, lon and x (seaward)."""
    tr = pyproj.Transformer.from_crs(4326, 3031, always_xy=True)
    xy = [np.c_[tr.transform(np.asarray(l.lon, float), np.asarray(l.lat, float))] for l in lines]
    allxy = np.concatenate(xy)
    w, v = np.linalg.eigh(np.cov(allxy.T))
    u = v[:, np.argmax(w)]
    x0 = np.asarray(lines[0].x, float)
    if u @ (xy[0][np.argmax(x0)] - xy[0][np.argmin(x0)]) < 0:
        u = -u
    s0 = np.min(allxy @ u)
    return lambda lat, lon: (np.c_[tr.transform(np.asarray(lon, float), np.asarray(lat, float))] @ u - s0) / 1e3


def patches(ax, n, s, E, lo, hi, connect=True):
    ok = np.isfinite(lo) & np.isfinite(hi)
    o = np.argsort(s)
    o = o[ok[o]]
    if connect:
        ax.plot(s[o], E[o], color=ps.LINE_COLOR[n], lw=ps.LW, zorder=3)
    ax.errorbar(s[ok], E[ok], yerr=[E[ok] - lo[ok], hi[ok] - E[ok]], color=ps.LINE_COLOR[n], lw=0.7, ls="none", alpha=0.6, zorder=2)
    ax.plot(s[ok], E[ok], color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], ms=5.5, ls="none", zorder=5, **ps.OUTLINE)
    return ok


def main():
    G = load("elasticity_strain_gradient.mat", "OUT")
    P = np.atleast_1d(load("elasticity_patches_shape.mat", "P"))
    L = np.atleast_1d(G.lines)
    along = survey_frame(L)
    sg = np.linspace(0, 5, 101)

    ps.apply()
    fig = plt.figure(figsize=(ps.WIDTH, 5.2))
    gs = fig.add_gridspec(1, 3, width_ratios=[1.3, 1.3, 1], wspace=0.1, left=0.075, right=0.985, top=0.8, bottom=0.14)
    axa = fig.add_subplot(gs[0, 0])
    axb = fig.add_subplot(gs[0, 1], sharey=axa)
    axc = fig.add_subplot(gs[0, 2], sharey=axa)

    ctrl = []
    for q in P:
        n = str(q.name).split("_")[-1]
        s = along(q.lat, q.lon)
        E, lo, hi, Ec = (np.asarray(getattr(q, k), float) / 1e9 for k in ("E", "lo", "hi", "Ec"))
        ok = patches(axa, n, s, E, lo, hi)
        ctrl.append(np.interp(sg, s[ok], Ec[ok], left=np.nan, right=np.nan))
        print("receivers %s: %d of %d patches bounded, %.1f..%.1f GPa" % (n, ok.sum(), len(ok), E[ok].min(), E[ok].max()))
    axa.plot(sg, np.nanmedian(ctrl, axis=0), color=ps.OUT, lw=ps.LW, zorder=1)

    ctrl = []
    for l in L:
        n = str(l.name).split("_")[-1]
        s = along(l.xc.lat, l.xc.lon)
        E, lo, hi, Ec = (np.asarray(getattr(l, k), float) / 1e9 for k in ("E", "lo", "hi", "Ec"))
        ok = patches(axb, n, s, E, lo, hi, connect=False)
        ctrl.append(np.interp(sg, s, Ec, left=np.nan, right=np.nan))
        print("radar     %s: %d of %d patches bounded%s" % (n, ok.sum(), len(ok), ", %.2f..%.2f GPa" % (E[ok].min(), E[ok].max()) if ok.any() else ""))
    print("radar control (constant modulus through the same patches): median %.2f GPa, 5-95%% %.2f..%.2f" % tuple(
        np.nanpercentile(np.concatenate(ctrl), [50, 5, 95])))

    # (c) whole-line moduli
    mc = G.mc
    Em = np.asarray(mc.E_line, float) / 1e9
    Ea = np.asarray(mc.E, float) / 1e9
    cats = list(LINES) + ["All"]
    for k, n in enumerate(cats):
        if n == "All":
            g = (G.combined.gps.E, G.combined.gps.E_lo, G.combined.gps.E_hi)
            r = (G.combined.radar.E, G.combined.radar.E_lo, G.combined.radar.E_hi)
            draws, col = Ea, ps.FIT
        else:
            l = next(q for q in L if str(q.name).endswith(n))
            g = (l.E_gps, l.E_gps_lo, l.E_gps_hi)
            r = (l.fit.E, l.fit.E_lo, l.fit.E_hi)
            draws, col = Em[:, [str(q.name).split("_")[-1] for q in L].index(n)], ps.LINE_COLOR[n]
        g, r = np.array(g, float) / 1e9, np.array(r, float) / 1e9
        p5, p50, p95 = np.percentile(draws, [5, 50, 95])
        axc.fill_between([k - 0.02, k + 0.42], [p5, p5], [p95, p95], color=ps.BAND, lw=0, zorder=1)
        axc.plot([k - 0.02, k + 0.42], [p50, p50], color=ps.OUT, lw=1.3, zorder=2)
        mk = "o" if n == "All" else ps.LINE_MARKER[n]
        for x, v, filled in ((k - 0.2, g, True), (k + 0.2, r, False)):
            lo = v[1] if np.isfinite(v[1]) else E_LIM[0]
            hi = v[2] if np.isfinite(v[2]) else E_LIM[1]
            axc.plot([x, x], [lo, hi], color=col, lw=1.3, zorder=3)
            axc.plot([x], [v[0]], marker=mk, ms=8, ls="none", color=col, mfc=col if filled else "white", mec=ps.BLACK if filled else col,
                     mew=0.8 if filled else 1.6, zorder=4)
        print("%-3s receivers %.2f [%.2f, %.2f]  radar %.2f [%.2f, %.2f]  receivers through the radar's estimator: median %.2f, 5-95%% %.2f..%.2f, %.0f%% of draws at or below the radar" % (
            n, g[0], g[1], g[2], r[0], r[1], r[2], p50, p5, p95, 100 * np.mean(draws <= r[0] * 1.0001)))
    axc.set_xticks(range(len(cats)))
    axc.set_xticklabels(cats)
    axc.set_xlim(-0.55, len(cats) - 0.4)

    axa.set_yscale("log")
    axa.set_ylim(*E_LIM)
    axa.yaxis.set_major_locator(FixedLocator([0.1, 0.3, 1, 3, 10, 30]))
    axa.yaxis.set_major_formatter(FuncFormatter(lambda v, _: "%g" % v))
    axa.yaxis.set_minor_formatter(NullFormatter())
    axa.set_ylabel("Elastic modulus [GPa]")
    for ax in (axa, axb):
        ax.set_xlim(-0.1, 4.9)
        ax.set_xlabel("Distance along the survey [km]")
    for ax in (axb, axc):
        ax.tick_params(labelleft=False)
    for ax, l in zip((axa, axb, axc), "abc"):
        ps.grid(ax)
        ps.letter_above(ax, l)
    h = [Line2D([], [], color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], lw=ps.LW, ms=6.5, label="Line " + n, **ps.OUTLINE) for n in LINES]
    h += [Line2D([], [], color=ps.FIT, marker="o", ms=8, ls="none", mec=ps.BLACK, label="Receivers"),
          Line2D([], [], color=ps.FIT, marker="o", ms=8, ls="none", mfc="white", mew=1.6, label="Radar"),
          Line2D([], [], color=ps.OUT, lw=ps.LW, label="Uniform control"),
          Patch(facecolor=ps.BAND, edgecolor="none", label="Receivers' beam seen by radar")]
    ps.key(fig, h, ncol=4, columnspacing=1.2, handlelength=1.9)
    print(ps.save_checked(fig, os.path.join(FIGS, "elasticity_profile")))


if __name__ == "__main__":
    main()
