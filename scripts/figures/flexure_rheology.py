"""Modulus and attenuation of the ice shelf at the tidal frequency, beside laboratory ice.

The layout of Yamauchi et al. (2024, Rev. Sci. Instrum. 95, 075108,
Fig. 11): (a) the magnitude of Young's modulus and (b) the attenuation
Q^-1 = tan(loss angle), both against frequency. Their polycrystalline ice
sample covers 1e-4 to 10 Hz (read off their figure; band: the range
between their final-area and initial-area moduli; dashed: the unrelaxed
modulus). The field values sit at the diurnal tidal frequency, 1.1e-5 Hz,
a decade below the lab's lowest frequency. No constitutive law and no
frequency scaling enter: each field value is the complex modulus a beam
needs to reproduce one data set.

  Lines GL1 to GL4: the receivers' heights, posterior median and 68%
      interval of the hierarchical fit (flexure_bayes.py).
  ApRES at GA04: the complex gradient of strain with depth, solved
      exactly for modulus and loss angle on the geometry of each of the
      two lines the site sits on (bars: 12 h block jackknife).

  Sled radar strain, all lines: the complex gradient of strain with depth
      from the repeat-pass radar alone (tidal stack referenced at 60 m,
      in-phase and quadrature response, no receivers' heights), the four
      lines combined. Its modulus reads low (noise in the gradients
      reads as curvature) and its attenuation is not resolved: an
      elastic beam fits within 1.4 sigma.

The field markers are spread slightly in frequency so they can be told
apart; all are at the same frequency. The top axis gives the same
frequencies as oscillation periods: the lab's slowest oscillation takes
2.8 hours, the tide 24.8 hours, so the tide is the slower forcing. Line GL1's interval in panel b
reaches zero and runs off the lower edge.

Writes figs/flexure_rheology.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/flexure_rheology.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch
from scipy.io import loadmat

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "diagnostics"))
import paperstyle as ps  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402

FIGS = vf.FIGS
LINES = ("GL1", "GL2", "GL3", "GL4")
F_TIDE = 1 / (vf.PERIOD_H * 3600)
DODGE = dict(GL1=0.62, GL2=0.80, GL3=1.25, GL4=1.60)      # frequency factors, for legibility only
DODGE_AP = dict(GL1=0.94, GL2=1.06)
DODGE_RADAR = 0.45
Q_FLOOR = 0.02


def main():
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c = list(D.cases).index(vf.CASE)
    B = np.load(os.path.join(FIGS, "flexure_bayes.npz"))     # scripts/diagnostics/flexure_bayes.py
    ap = vf.apres_gradient("GA04", "diurnal")
    ps.apply()
    fig, (axa, axb) = plt.subplots(2, 1, figsize=(ps.WIDTH * 0.62, 9.0), sharex=True,
                                   gridspec_kw=dict(hspace=0.16, left=0.15, right=0.97, top=0.765, bottom=0.085))
    axa.fill_between(vf.LAB_F, vf.LAB_E * vf.AREA_RATIO / 1e9, vf.LAB_E / 1e9, color=ps.BAND, lw=0, zorder=1)
    axa.plot(vf.LAB_F, vf.LAB_E / 1e9, color=ps.OUT, lw=ps.LW, marker="o", ms=4.5, zorder=2, **ps.OUTLINE)
    axb.plot(vf.LAB_F, vf.LAB_Q, color=ps.OUT, lw=ps.LW, marker="o", ms=4.5, zorder=2, **ps.OUTLINE)
    axa.axhline(vf.E_U / 1e9, **ps.REFERENCE)
    Eg = np.logspace(np.log10(0.2e9), np.log10(40e9), 90)
    dgr = np.linspace(-0.3, 1.45, 71)
    for i, line in enumerate(np.atleast_1d(D.lines)):
        n = str(line.name).split("_")[-1]
        f = D.fits[c, i]
        _, Elo, E, Ehi, _ = B[n + "_E"]
        _, qlo, q, qhi, _ = np.maximum(np.tan(B[n + "_delta"]), Q_FLOOR)
        kw = dict(color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], ms=9, lw=1.3, zorder=4, clip_on=False, **ps.OUTLINE)
        axa.errorbar([F_TIDE * DODGE[n]], [E], yerr=[[E - Elo], [Ehi - E]], **kw)
        axb.errorbar([F_TIDE * DODGE[n]], [q], yerr=[[q - qlo], [qhi - q]], **kw)
        print("%s receivers: |E| %.2f (%.2f to %.2f) GPa, Q^-1 %.2f (%.2f to %.2f)" % (n, E, Elo, Ehi, q, qlo, qhi))
        xg, dg = vf.site_x(line, "GA04")
        if dg > 100:
            continue
        G = np.array([[-vf.LEVER * np.interp(xg, *vf.beam(f.x0, E_, f.h_spec, dl, n=500)[::2]) for dl in dgr] for E_ in Eg])

        def solve(a_, b_):
            ia, ib = np.unravel_index(np.argmin(np.abs(G - (a_ - 1j * b_))), G.shape)
            return Eg[ia], np.tan(dgr[ib])
        E0, q0 = solve(ap["a"], ap["b"])
        JK = np.array([solve(a_, b_) for a_, b_ in zip(ap["Ja"], ap["Jb"])])
        m = ap["n"]
        jk = lambda v: np.sqrt((m - 1) / m * np.sum((v - v.mean()) ** 2))      # noqa: E731
        sE, sq = E0 * jk(np.log(JK[:, 0])), jk(JK[:, 1])
        kw = dict(color=ps.LINE_COLOR[n], marker="*", ms=16, lw=1.3, zorder=5, **ps.OUTLINE)
        axa.errorbar([F_TIDE * DODGE_AP[n]], [E0 / 1e9], yerr=[sE / 1e9], **kw)
        axb.errorbar([F_TIDE * DODGE_AP[n]], [q0], yerr=[sq], **kw)
        print("ApRES on %s geometry: |E| %.2f +/- %.2f GPa, Q^-1 %.2f +/- %.2f" % (n, E0 / 1e9, sE / 1e9, q0, sq))
    # the sled radar alone: all four lines' strain gradients, no receivers' heights
    tot = vf.radar_report()
    iE, idl = np.unravel_index(np.argmin(tot), tot.shape)
    Ein = vf.RADAR_ES[tot.min(1) <= 1]; din = vf.RADAR_DELTAS[tot.min(0) <= 1]
    E, q = vf.RADAR_ES[iE], np.tan(vf.RADAR_DELTAS[idl])
    kw = dict(color=ps.FIT, marker="P", ms=11, lw=1.3, zorder=6, **ps.OUTLINE)
    axa.errorbar([F_TIDE * DODGE_RADAR], [E / 1e9], yerr=[[(E - Ein.min()) / 1e9], [(Ein.max() - E) / 1e9]], **kw)
    axb.errorbar([F_TIDE * DODGE_RADAR], [q], yerr=[[q - np.tan(din.min())], [np.tan(din.max()) - q]], **kw)
    axa.set_xscale("log"); axb.set_yscale("log")
    axa.set_xlim(3e-6, 20); axa.set_ylim(0, 10.5); axb.set_ylim(Q_FLOOR, 8)
    axa.set_ylabel("Modulus magnitude [GPa]")
    axb.set_ylabel(r"Attenuation $Q^{-1}$")
    axb.set_xlabel("Frequency [Hz]")
    axb.set_xticks(10.0 ** np.arange(-5, 2))
    sec = axa.secondary_xaxis("top")                  # the same axis as an oscillation period
    per = (("1 day", 86400.0), ("1 hour", 3600.0), ("1 minute", 60.0), ("1 second", 1.0))
    sec.set_xticks([1 / p for _, p in per]); sec.set_xticklabels([l for l, _ in per])
    sec.minorticks_off()
    sec.set_xlabel("Oscillation period", fontsize=15)
    for ax, l in zip((axa, axb), "ab"):
        ps.grid(ax)
        ps.letter_above(ax, l)
    h = [Line2D([], [], color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], ls="none", ms=8, label="Receivers, line " + n, **ps.OUTLINE) for n in LINES]
    h += [Line2D([], [], color=ps.FIT, marker="P", ms=10, ls="none", label="Sled radar strain, all lines", **ps.OUTLINE)]
    h += [Line2D([], [], color=ps.OUT, marker="*", ms=14, ls="none", label="ApRES at GA04", **ps.OUTLINE),
          Line2D([], [], color=ps.OUT, marker="o", ms=4.5, lw=ps.LW, label="Laboratory ice", **ps.OUTLINE),
          Patch(facecolor=ps.BAND, edgecolor="none", label="Laboratory modulus range"),
          Line2D([], [], label="Unrelaxed modulus", **ps.REFERENCE)]
    ps.key(fig, h, ncol=2, columnspacing=1.4, handlelength=1.8, handletextpad=0.5)
    print(ps.save_checked(fig, os.path.join(FIGS, "flexure_rheology")))


if __name__ == "__main__":
    main()
