"""Is the tidal (elastic) column response real? Four checks on the 2022 lines.

Inputs: figs/tidal_stack_nozc.mat and figs/tidal_stack_nozc_ref60.mat (the
phase stack referenced 5 m and 60 m below the surface,
scripts/diagnostics/tidal_stack.m) and figs/tidal_envelope_check.mat
(scripts/diagnostics/tidal_envelope_check.m).

  (a) WHERE THE RESPONSE SITS. The far-field response (blocks more than
      1.5 km seaward of the grounding line, median over the four lines) against
      depth, with the phase referenced at 5 m and at 60 m. Referenced at
      5 m the layers below 40 m all move by about -2 mm per metre of tide;
      referenced at 60 m the column below is still. The far-field response
      is a step across the lower firn, not strain through the ice.
  (b) BENDING BELOW THE FIRN. Per block, a quadratic in depth is fitted to
      the 60 m-referenced response from 70 m to 30 m above the ice base;
      its curvature is the gradient of tidal strain with depth, which is
      what bending makes. Each line's blocks against distance seaward of
      the hinge, with the delete-one-pass jackknife sigma, and the
      inverse-variance mean of the lines in 0.5 km bins.
  (c) the mean tidal strain of the same fit, the same way.
  (d) PHASE-BLIND. The response measured from the range-bin offsets of the
      layer envelopes (no phase), each line's median over its blocks with
      the interquartile band, and the phase response of (a) on the same
      axis: the envelope's floor is tens of millimetres per metre of tide,
      so it can neither confirm nor refute a response of two.
  (e) TRACK SEPARATION. The stack's response with each pair's cross-track
      separation as a second regressor against the response without it,
      every depth and block of every line; the dashed line is no change.

Morrow et al. (2026) style (paperstyle.py). Run with the figure env:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/tidal_reality_check.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.io import loadmat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))
Z_TOP, BASE_GAP = 70.0, 30.0     # the below-firn fit: Z_TOP down to BASE_GAP above the ice base [m]
FAR_KM = 1.5                     # far field: further seaward of the grounding line than this
BIN_KM = 0.5


def load(name):
    return np.atleast_1d(loadmat(os.path.join(FIGS, name), squeeze_me=True, struct_as_record=False)["OUT"])


def below_firn_fits(R60):
    """Per block of every line: (line, km from the grounding line, strain, sd, strain gradient, sd), strain per m of tide
    at the fit's mid-depth and its gradient per m of depth, sigma from the delete-one-pass jackknife."""
    rows = []
    for o in R60:
        z, xs = np.asarray(o.zsel, float), (np.asarray(o.x_sea, float) - gl.crossing(str(o.name)[-3:])) / 1e3
        for b in range(len(xs)):
            m = (z >= Z_TOP) & (z <= o.base[b] - BASE_GAP) & np.isfinite(o.a_t[:, b])
            if m.sum() < 6:
                continue
            zz = z[m] - z[m].mean()

            def fit(a):
                p = np.polyfit(zz, a, 2)
                return p[1], 2 * p[0]
            s, g = fit(o.a_t[m, b])
            jk = np.array([fit(o.a_t_jk[m, b, k]) for k in range(o.a_t_jk.shape[2])
                           if np.isfinite(o.a_t_jk[m, b, k]).all()])
            n = len(jk)
            if n < 4:
                continue
            sd = np.sqrt((n - 1) / n * ((jk - jk.mean(0)) ** 2).sum(0))
            rows.append((str(o.name).split("_")[-1], xs[b], s, sd[0], g, sd[1]))
    return rows


def binned(rows, iv, ie):
    """Inverse-variance mean and its sigma of column iv (sigma ie) in BIN_KM bins of x."""
    x = np.array([r[1] for r in rows])
    v = np.array([r[iv] for r in rows])
    e = np.array([r[ie] for r in rows])
    out = []
    for c in np.arange(-0.5, 4.01, BIN_KM):
        m = (x >= c - BIN_KM / 2) & (x < c + BIN_KM / 2) & np.isfinite(e) & (e > 0)
        if m.sum() < 2:
            continue
        w = 1 / e[m] ** 2
        mu = (w * v[m]).sum() / w.sum()
        out.append((c, mu, 1 / np.sqrt(w.sum()), ((v[m] - mu) ** 2 * w).sum() / (m.sum() - 1), m.sum()))
    return np.array(out)


def main():
    R5, R60, E = load("tidal_stack_nozc.mat"), load("tidal_stack_nozc_ref60.mat"), load("tidal_envelope_check.mat")
    ps.apply()
    fig = plt.figure(figsize=(ps.WIDTH, 9.4))
    outer = fig.add_gridspec(2, 1, hspace=0.42, left=0.08, right=0.985, top=0.9, bottom=0.075)
    top = outer[0].subgridspec(1, 3, width_ratios=[1, 1.45, 1.45], wspace=0.34)
    bot = outer[1].subgridspec(1, 2, width_ratios=[1.3, 1], wspace=0.24)
    axa, axb, axc = (fig.add_subplot(top[0, k]) for k in range(3))
    axd, axe = fig.add_subplot(bot[0, 0]), fig.add_subplot(bot[0, 1])

    # (a) far-field profile at the two references
    for R, ls in ((R5, "--"), (R60, "-")):
        prof = []
        for o in R:
            far = (np.asarray(o.x_sea, float) - gl.crossing(str(o.name)[-3:])) / 1e3 > FAR_KM
            a = np.array(o.a_t, float)[:, far] * 1e3
            a[np.asarray(o.zsel, float)[:, None] > (np.asarray(o.base, float)[far] - BASE_GAP)[None, :]] = np.nan
            prof.append(np.nanmedian(a, axis=1))
        z = np.asarray(R[0].zsel, float)
        med = np.nanmedian(np.array(prof), axis=0)
        ok = np.isfinite(med) & (z <= 250)
        axa.plot(med[ok], z[ok], color=ps.RADAR, lw=ps.LW, ls=ls)
    axa.axvline(0, **ps.REFERENCE)
    axa.axhline(60, **ps.REFERENCE)
    axa.invert_yaxis()
    axa.set_xlim(-6, 6)
    axa.set_xlabel(r"Tidal displacement [mm m$^{-1}$]")
    axa.set_ylabel("Depth [m]")

    # (b), (c) below-firn strain gradient and strain along the lines
    rows = below_firn_fits(R60)
    for ax, iv, ie, scale, lab in ((axb, 4, 5, 1e7, r"Strain gradient [$10^{-7}$ m$^{-2}$]"),
                                   (axc, 2, 3, 1e5, r"Tidal strain [$10^{-5}$ m$^{-1}$]")):
        for name in ("GL1", "GL2", "GL3", "GL4"):
            r = [q for q in rows if q[0] == name]
            ax.errorbar([q[1] for q in r], [q[iv] * scale for q in r], yerr=[q[ie] * scale for q in r], ls="none",
                        marker=ps.LINE_MARKER[name], color=ps.LINE_COLOR[name], ms=5.5, lw=0.8, alpha=0.75, **ps.OUTLINE)
        B = binned(rows, iv, ie)
        ax.fill_between(B[:, 0], (B[:, 1] - B[:, 2]) * scale, (B[:, 1] + B[:, 2]) * scale, color=ps.BAND, lw=0, zorder=1)
        ax.plot(B[:, 0], B[:, 1] * scale, color=ps.FIT, lw=ps.LW, zorder=4)
        ax.axhline(0, **ps.REFERENCE)
        ax.axvline(0, **ps.REFERENCE)
        v = np.r_[(B[:, 1] + B[:, 2]) * scale, (B[:, 1] - B[:, 2]) * scale]
        m = 2.2 * np.max(np.abs(v))
        ax.set_ylim(-m, m)
        ax.set_xlabel(gl.AXIS_LABEL)
        ax.set_ylabel(lab)
        print(lab)
        for c, mu, se, chi, n in B:
            print("  x %+4.1f km  %+7.2f +/- %.2f  (%+.1f sigma, chi2/dof %.1f, %d lines)" % (c, mu * scale, se * scale, mu / se, chi, n))

    # (d) phase-blind envelope response against depth
    for o in E:
        name = str(o.name).split("_")[-1]
        a = np.array(o.a_env, float) * 1e3
        z = np.asarray(o.z_env, float)
        med = np.nanmedian(a, axis=1)
        q1, q3 = np.nanpercentile(a, [25, 75], axis=1)
        axd.fill_between(z, q1, q3, color=ps.LINE_COLOR[name], alpha=0.14, lw=0)
        axd.plot(z, med, color=ps.LINE_COLOR[name], lw=ps.LW, marker=ps.LINE_MARKER[name], ms=5.5, **ps.OUTLINE)
        print("envelope %s: median over depth and blocks %+.1f mm/m, block scatter (IQR/1.35) %.1f" % (
            name, np.nanmedian(a[1:]), np.nanmedian(q3[1:] - q1[1:]) / 1.35))
    ph = np.nanmedian(np.array([np.nanmedian(np.array(o.a_stack, float) * 1e3, axis=1) for o in E]), axis=0)
    axd.plot(np.asarray(E[0].zsel, float), ph, color=ps.FIT, lw=ps.LW)
    axd.axhline(0, **ps.REFERENCE)
    axd.set_xlabel("Depth [m]")
    axd.set_ylabel(r"Tidal displacement [mm m$^{-1}$]")
    lo, hi = axd.get_ylim()
    m = 1.3 * max(abs(lo), abs(hi))
    axd.set_ylim(-m, m)

    # (e) separation-controlled against plain response
    for o in E:
        name = str(o.name).split("_")[-1]
        axe.plot(np.array(o.a_stack, float).ravel() * 1e3, np.array(o.a_B, float).ravel() * 1e3, ls="none",
                 marker=ps.LINE_MARKER[name], color=ps.LINE_COLOR[name], ms=4.5, alpha=0.6, **ps.OUTLINE)
        d = (np.array(o.a_B, float) - np.array(o.a_stack, float)).ravel() * 1e3
        print("separation control %s: a_B - a_stack median %+.2f mm/m, MAD %.2f; corr(dB, dtide) %+.2f..%+.2f; separation rms %.2f m" % (
            name, np.nanmedian(d), np.nanmedian(np.abs(d - np.nanmedian(d))), np.nanmin(o.r_B), np.nanmax(o.r_B),
            np.sqrt(np.nanmean(np.asarray(o.B_rms, float) ** 2))))
    axe.plot([-12, 12], [-12, 12], **ps.REFERENCE)
    axe.set_xlim(-12, 12)
    axe.set_ylim(-12, 12)
    axe.set_aspect("equal", adjustable="box")
    axe.set_xlabel(r"Response [mm m$^{-1}$]")
    axe.set_ylabel(r"Separation-controlled [mm m$^{-1}$]")

    for ax, l in zip((axa, axb, axc, axd, axe), "abcde"):
        ps.grid(ax)
        ps.letter_above(ax, l)
    h = [Line2D([], [], color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], lw=ps.LW, ms=6.5, **ps.OUTLINE, label="Line " + n)
         for n in ("GL1", "GL2", "GL3", "GL4")]
    h += [Line2D([], [], color=ps.FIT, lw=ps.LW, label="All lines"),
          Line2D([], [], color=ps.RADAR, lw=ps.LW, ls="--", label="Reference 5 m"),
          Line2D([], [], color=ps.RADAR, lw=ps.LW, label="Reference 60 m")]
    ps.key(fig, h, ncol=7, columnspacing=1.1, handlelength=1.9)
    print(ps.save_checked(fig, os.path.join(FIGS, "tidal_reality_check")))


if __name__ == "__main__":
    main()
