"""Summary: what separates the two radars at GA04, and which rheologies the tide allows.

  (a) tidal strain at 130 m depth under each test of scripts/diagnostics/site_comparison.py: the ApRES in full
      and read only at the profiling radar's pass times (its four schedules); the profiling radar at the site with
      passes registered by GPS and to the moving ice (four lines pooled); the same radar 3-4 km seaward; and its
      250 m windows along the grounding zone (thick bar: scatter between places beyond the errors). Bars 1 sigma.
  (b) modulus and loss angle of the ice at the diurnal tide: 68% and 95% regions of the four lines and the ApRES
      together (scripts/diagnostics/rheology_laws.py), with the values each law can take. An elastic beam lies on
      the horizontal axis. Laboratory ice of Yamauchi et al. (2024, Fig. 11, read by eye) at 2.8 h and faster.

Writes figs/summary_observations.{png,pdf}. With --corrected, panel a shows the radar with one channel, with all
three (scripts/diagnostics/channel_strain.py; the lines' disagreement in the errors), with each pair's far field
removed as well, and 3-4 km seaward, and the figure is figs/summary_corrected.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/summary_observations.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.ndimage import zoom

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), "diagnostics")]
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402
import site_comparison as sc  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402

NU2 = 1 - vf.NU ** 2
SOFT = 0.35                 # median stiffness of the softened beam (rheology_laws.py)


def tests():
    """Rows of panel a: label, [(value, error)], scatter, independent (ApRES) or not."""
    A, T, H, z = sc.apres_chain()
    tt, h = sc.ap.tide_series("GA04")
    y = sc.strain(z, H)
    gps, ice = sc.load("fine_igrams.mat", "X"), sc.load("fine_igrams_ice.mat", "X")
    sub = []
    for L in gps:
        t = np.asarray(L.tmid, float)[np.unique(np.asarray(L.pairs)) - 1]
        t = t[(t >= T[0]) & (t <= T[-1])]
        p, sd, _ = sc.regress(t, np.interp(t, tt, h), np.interp(t, T, y))
        sub.append((p[1], sd[1]))
    first = lambda r: (r[0][0], r[1][0])                                     # noqa: E731
    at = lambda X: sc.pool([first(sc.radar(L, sc.SITE_KM, 0.31, "5")) for L in X])      # noqa: E731
    far = sc.pool([first(sc.radar(L, c, 0.25, "60")) for L in ice for c in (3.0, 3.5, 4.0)])
    zone = sc.pool([first(sc.radar(L, c, 0.126, "5")) for L in ice for c in (-0.40, -0.15, 0.10, 0.35, 0.60)])
    g, i = at(gps), at(ice)
    return [("ApRES,\nfull record", [(0.80, 0.11)], 0, True), ("ApRES at the\nradar's times", sub, 0, True),
            ("Radar at site,\nfixed position", [g[:2]], 0, False), ("Radar at site,\nmoving ice", [i[:2]], 0, False),
            ("Radar along the\ngrounding zone", [zone[:2]], zone[2], False), ("Radar, 3-4 km\nseaward", [far[:2]], 0, False)]


def corrected():
    """Rows of panel a with the three channels."""
    import channel_strain as cs
    X = cs.channels()
    one, every = [next(iter(X))], list(X)
    q = lambda names, c, far=False: tuple(float(v[0]) for v in cs.pooled(X, names, c, far)[:2])     # noqa: E731
    v = np.array([q(every, c) for c in (3.0, 3.5, 4.0)])
    seaward = sc.pool(v)[:2]
    return tests()[:2] + [("Radar at site,\none channel", [q(one, sc.SITE_KM)], 0, False), ("Radar at site,\nthree channels", [q(every, sc.SITE_KM)], 0, False),
                          ("Radar at site, far\nfield removed", [q(every, sc.SITE_KM, True)], 0, False), ("Radar, 3-4 km\nseaward", [seaward], 0, False)]


def main(fix=False):
    rows = corrected() if fix else tests()
    R = np.load(os.path.join(gl.FIGS, "rheology_laws.npz"))
    ps.apply()
    fig, (a, b) = plt.subplots(1, 2, figsize=(ps.WIDTH, 6.0), gridspec_kw=dict(width_ratios=[1, 1.15], wspace=0.24, left=0.135, right=0.985, top=0.80, bottom=0.12))
    a.axvline(0, **ps.REFERENCE)
    a.axvspan(0.69, 0.91, color=ps.BAND, lw=0, zorder=0)
    for k, (lab, v, s, ap) in enumerate(rows):
        c, mk = (ps.INDEPENDENT, "*") if ap else (ps.RADAR, "o")
        for q, (x, e) in enumerate(v):
            yy = k + (q - (len(v) - 1) / 2) * 0.17
            if s:
                a.plot([x - s, x + s], [yy, yy], color=c, lw=9, alpha=0.3, solid_capstyle="butt", zorder=1)
            a.errorbar([x], [yy], xerr=[e], color=c, marker=mk, ms=(16 if mk == "*" else 10) if len(v) == 1 else 11, lw=1.6, zorder=4, **ps.OUTLINE)
        print("%-32s %s scatter %.2f" % (lab.replace("\n", " "), ", ".join("%+.2f +/- %.2f" % q for q in v), s))
    a.set_yticks(range(len(rows))); a.set_yticklabels([r[0] for r in rows])
    a.set_ylim(len(rows) - 0.5, -0.5); a.set_xlim(-2.6, 1.6)
    a.set_xlabel(r"Tidal strain [$10^{-5}$ m$^{-1}$]")

    S, f = zoom(R["receivers_ApRES" if "receivers_ApRES" in R else "receivers_+_ApRES"], 8, order=1), 8
    LE = np.linspace(R["LE"][0], R["LE"][-1], S.shape[0]); DL = np.linspace(R["DL"][0], R["DL"][-1], S.shape[1])
    o = np.sort(S.ravel())[::-1]; c = np.cumsum(o) / o.sum()
    lev = [o[np.searchsorted(c, q)] for q in (0.95, 0.68)]
    b.contourf(10 ** LE * NU2, DL, S.T, levels=lev + [S.max() * 1.001], colors=["#c6dbef", "#6baed6"], zorder=1)
    x = np.logspace(-3, 3, 600)
    JU = 1 / vf.E_U
    curves = [(JU * (1 + x / 1j), ps.NULL, "-"), (JU * (1 + x * 1j ** (-1 / 3)), ps.FIT, "-"), (JU * (1 + x / 1j) / SOFT, ps.FIT, "--")]
    for J, col, ls in curves:
        b.plot(1e-9 / np.abs(J), -np.angle(J), color=col, ls=ls, lw=ps.LW + 0.4, zorder=3)
    b.plot(vf.LAB_E / 1e9, np.arctan(vf.LAB_Q), color=ps.OUT, marker="o", ms=5, lw=1.2, zorder=2, **ps.OUTLINE)
    b.set_xlim(0, 10); b.set_ylim(0, 1.4)
    b.set_xlabel("Modulus magnitude [GPa]"); b.set_ylabel("Loss angle [rad]")
    for ax, l in ((a, "a"), (b, "b")):
        ps.grid(ax); ps.letter_above(ax, l, dy=0.24)
    ps.panel_key(a, [Line2D([], [], color=ps.INDEPENDENT, marker="*", ms=14, ls="none", label="ApRES", **ps.OUTLINE),
                     Line2D([], [], color=ps.RADAR, marker="o", ms=9, ls="none", label="Profiling radar", **ps.OUTLINE),
                     ] + ([] if fix else [Line2D([], [], color=ps.RADAR, lw=9, alpha=0.3, label="Scatter between places")]), ncol=2, columnspacing=1.0, handletextpad=0.4, handlelength=1.4,
                 bbox_to_anchor=(0.5, 1.06))
    ps.panel_key(b, [Patch(facecolor="#6baed6", label="Data, 68%"), Patch(facecolor="#c6dbef", label="Data, 95%"),
                     Line2D([], [], color=ps.OUT, marker="o", ms=5, lw=1.2, label="Laboratory ice", **ps.OUTLINE),
                     Line2D([], [], color=ps.NULL, lw=ps.LW + 0.4, label="Maxwell"),
                     Line2D([], [], color=ps.FIT, lw=ps.LW + 0.4, label="Andrade"),
                     Line2D([], [], color=ps.FIT, ls="--", lw=ps.LW + 0.4, label="Softened Maxwell")], ncol=3, columnspacing=1.0, handletextpad=0.4, handlelength=1.6,
                 bbox_to_anchor=(0.52, 1.06))
    print(ps.save_checked(fig, os.path.join(gl.FIGS, "summary_corrected" if fix else "summary_observations")))


if __name__ == "__main__":
    main("--corrected" in sys.argv[1:])
