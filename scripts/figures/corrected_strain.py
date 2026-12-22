"""The profiling radar's tidal strain with every correction: three channels, passes registered to the moving ice.

  (a) tidal strain against depth at GA04: the three channels and four lines together (68% and 95%), the ApRES, and
      the bending of the beams fitted to the receivers' heights, zero at the neutral depth of a column whose
      stiffness follows firn density to the power 2 to 4 (site_strain_profile.py);
  (b) strain at 130 m along the grounding zone: each channel, the channels together, bending and the ApRES;
  (c) the gradient of that strain with depth, the channels together, as measured and with each pair's own far field
      (2.3-4.3 km) removed;
  (d) tidal displacement 2.3-4.3 km seaward against depth, where no strain is expected: each channel, median of the
      lines. Dashed: the depth one 500 ns pulse reaches below the surface; the step in the
      displacement is shallower, so the pulse overlapping the surface echo does not explain it.

Errors: pass jackknife with the lines' disagreement included (scripts/diagnostics/channel_strain.py).
Writes figs/corrected_strain.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/corrected_strain.py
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
import channel_strain as cs  # noqa: E402
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402
import site_comparison as sc  # noqa: E402
import site_strain_profile as sp  # noqa: E402

COLOR = dict(zip(cs.FILES, (ps.CYAN, ps.RED, ps.BLACK)))
MARK = dict(zip(cs.FILES, ("^", "s", "D")))
APRES, APRES_SD, APRES_G, APRES_G_SD = 0.80, 0.11, -3.91, 0.16
PULSE = 500e-9


def gradient(X, names, c, far):
    v, e = [], []
    for i in range(4):
        p, J = cs.fit([X[n][i] for n in names], c, far)
        v.append([p[1]]); e.append([sc.jackknife(J)[1]])
    m, s, _ = cs.random_effects(np.array(v), np.array(e))
    return m[0], s[0]


def far_response(L):
    """Tidal displacement [mm per m] of the far field at each depth: coherent search with the secular rate."""
    pr = np.asarray(L.pairs) - 1
    dT, dt = L.tide[pr[:, 1]] - L.tide[pr[:, 0]], (L.tmid[pr[:, 1]] - L.tmid[pr[:, 0]]) / 86400
    f, a, v = cs.far_profile(L), np.arange(-15, 15.1, 0.25) * 1e-3, np.arange(-20, 20.1, 0.5) * 1e-3
    out = np.full(len(f), np.nan)
    for i, k in enumerate(np.asarray(L.kz, float)):
        if np.any(np.abs(f[i]) > 0):
            P = np.abs((np.exp(-1j * k * np.outer(dT, a)) * f[i][:, None]).T @ np.exp(-1j * k * np.outer(dt, v)))
            out[i] = a[np.unravel_index(P.argmax(), P.shape)[0]] * 1e3
    return out


def main():
    X = cs.channels()
    names = list(X)
    assert len(names) == 3, "export the three channels first"
    z = np.arange(70.0, 201.0, 5.0)
    i0 = int(np.argmin(np.abs(z - sc.ZC)))
    zn = [sp.neutral_depth(p) for p in (2, 4)]
    m, e, _ = cs.pooled(X, names, sc.SITE_KM, z=z)
    d = (m[i0] - APRES) / np.hypot(e[i0], APRES_SD)
    print("GA04 at 130 m: radar %+.2f +/- %.2f, ApRES %+.2f: %.1f sigma" % (m[i0], e[i0], APRES, d))

    ps.apply()
    fig, ax = plt.subplots(2, 2, figsize=(ps.WIDTH, 10.6), gridspec_kw=dict(wspace=0.24, hspace=0.36, left=0.075, right=0.985, top=0.885, bottom=0.065))
    a, b, c, f = ax.ravel()
    a.fill_betweenx(z, m - 1.96 * e, m + 1.96 * e, color="#c6dbef", lw=0, zorder=1)
    a.fill_betweenx(z, m - e, m + e, color="#6baed6", lw=0, zorder=1)
    a.plot(m, z, color=ps.RADAR, lw=ps.LW + 0.6, zorder=2)
    B = np.array([g * (z - n) for g in sp.bending_gradient() for n in zn])
    a.fill_betweenx(z, B.min(0), B.max(0), color=ps.GREY, alpha=0.55, lw=0, zorder=3)
    a.plot(APRES + APRES_G * 1e-2 * (z - sc.ZC), z, color=ps.INDEPENDENT, lw=ps.LW + 0.6, zorder=5)
    a.axvline(0, **ps.REFERENCE)
    a.set_ylim(200, 70); a.set_xlim(-8, 8)
    a.set_xlabel(r"Tidal strain [$10^{-5}$ m$^{-1}$]"); a.set_ylabel("Depth [m]")

    W = np.array(cs.WINDOWS)
    for k, n in enumerate(names):
        q = np.array([[float(v[0]) for v in cs.pooled(X, [n], w)[:2]] for w in W])
        b.errorbar(W + (k - 1) * 0.035 - 0.02, q[:, 0], yerr=q[:, 1], ls="none", marker=MARK[n], ms=6, lw=0.9, color=COLOR[n], alpha=0.75, zorder=2, **ps.OUTLINE)
    q = np.array([[float(v[0]) for v in cs.pooled(X, names, w)[:2]] for w in W])
    b.errorbar(W + 0.06, q[:, 0], yerr=q[:, 1], ls="none", marker="o", ms=10, lw=2, color=ps.RADAR, zorder=4, **ps.OUTLINE)
    xb = np.linspace(-0.45, 1.9, 120)
    G = sp.bending_gradient(xb)
    Q = np.array([r * (sc.ZC - n) for r in G for n in zn])
    b.fill_between(xb, Q.min(0), Q.max(0), color=ps.GREY, alpha=0.55, lw=0, zorder=1)
    b.errorbar([sc.SITE_KM - 0.1], [APRES], yerr=[APRES_SD], marker="*", ms=18, color=ps.INDEPENDENT, zorder=5, **ps.OUTLINE)
    b.set_ylim(-3.2, 3.2); b.set_ylabel(r"Strain at 130 m [$10^{-5}$ m$^{-1}$]")
    P = np.array([(sp.bending_gradient(np.linspace(w - cs.half(w), w + cs.half(w), 21)) * (sc.ZC - np.mean(zn))).mean() for w in W])
    print("windows: " + ", ".join("%+.2f km %+.2f +/- %.2f (bending %+.2f)" % (w, v, s, p) for w, (v, s), p in zip(W, q, P)))
    print("chi2 against bending %.1f for %d windows" % ((((q[:, 0] - P) / q[:, 1]) ** 2).sum(), len(W)))

    for far, face, dx in ((False, ps.RADAR, -0.025), (True, "white", 0.025)):
        g = np.array([gradient(X, names, w, far) for w in W])
        c.errorbar(W + dx, g[:, 0], yerr=g[:, 1], ls="none", marker="o", ms=9, lw=1.6, color=ps.RADAR, mfc=face, zorder=3, mec=ps.BLACK, mew=0.8)
        pg = np.array([sp.bending_gradient(np.linspace(w - cs.half(w), w + cs.half(w), 21)).mean() * 1e2 for w in W])
        print("gradient%s: " % (", far field removed" if far else "") + ", ".join("%+.1f +/- %.1f" % tuple(v) for v in g) + "; bending " + " ".join("%+.1f" % v for v in pg) + "; chi2 %.1f" % (((g[:, 0] - pg) / g[:, 1]) ** 2).sum())
    c.fill_between(xb, G.min(0) * 1e2, G.max(0) * 1e2, color=ps.GREY, alpha=0.55, lw=0, zorder=1)
    c.errorbar([sc.SITE_KM - 0.08], [APRES_G], yerr=[APRES_G_SD], marker="*", ms=18, color=ps.INDEPENDENT, zorder=5, **ps.OUTLINE)
    c.set_ylim(-20, 20); c.set_ylabel(r"Strain gradient [$10^{-7}$ m$^{-2}$]")
    for x in (b, c):
        x.axhline(0, **ps.REFERENCE); x.axvline(0, **ps.REFERENCE)
        x.set_xlim(-0.5, 1.9); x.set_xlabel(gl.AXIS_LABEL)

    zf = np.asarray(X[names[0]][0].z, float)
    keep = zf <= 230
    for n in names:
        r = np.nanmedian([far_response(L)[: len(zf)] for L in X[n]], 0)
        f.plot(r[keep], zf[keep], color=COLOR[n], lw=ps.LW, marker=MARK[n], ms=5, markevery=2, **ps.OUTLINE)
        print("far field %s: 10-25 m %+.2f, 60-230 m %+.2f mm/m" % (n, np.nanmean(r[(zf <= 26)]), np.nanmean(r[(zf >= 60) & keep])))
    L = X[names[0]][0]
    nloc = np.asarray(L.kz, float) * 299792458.0 / (4 * np.pi * 750e6)           # local index, from the phase per metre
    twt = np.cumsum(np.r_[zf[0] * abs(nloc[0]), np.diff(zf) * np.abs(nloc[1:])]) * 2 / 299792458.0
    zp = float(np.interp(PULSE, twt, zf))
    print("one pulse reaches %.0f m below the surface" % zp)
    f.axhline(zp, color=ps.BLACK, ls="--", lw=1.6); f.axvline(0, **ps.REFERENCE)
    f.set_ylim(230, 0); f.set_xlim(-5, 5)
    f.set_xlabel(r"Far-field displacement [mm m$^{-1}$]"); f.set_ylabel("Depth [m]")
    for x, l in zip((a, b, c, f), "abcd"):
        ps.grid(x); ps.letter_above(x, l, dy=0.24)
    h = [Line2D([], [], color=COLOR[n], marker=MARK[n], ms=6, lw=ps.LW, label="Channel %d" % (k + 1), **ps.OUTLINE) for k, n in enumerate(names)]
    h += [Line2D([], [], color=ps.RADAR, marker="o", ms=9, lw=ps.LW, label="Channels together", **ps.OUTLINE),
          Line2D([], [], color=ps.RADAR, marker="o", ms=9, ls="none", mfc="white", mec=ps.BLACK, mew=0.8, label="Far field removed"),
          Line2D([], [], color=ps.INDEPENDENT, marker="*", ms=14, lw=ps.LW, label="ApRES", **ps.OUTLINE),
          Patch(facecolor=ps.GREY, alpha=0.55, label="Bending with firn"),
          Patch(facecolor="#6baed6", label="68%"), Patch(facecolor="#c6dbef", label="95%"),
          Line2D([], [], color=ps.BLACK, ls="--", lw=1.6, label="One pulse length")]
    ps.key(fig, h, ncol=5, columnspacing=1.2, handlelength=1.8)
    print(ps.save_checked(fig, os.path.join(gl.FIGS, "corrected_strain")))


if __name__ == "__main__":
    main()
