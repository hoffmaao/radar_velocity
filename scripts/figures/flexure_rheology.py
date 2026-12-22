"""Stiffness and attenuation of the floating ice at the tide, beside laboratory ice.

Left, the floating ice at the diurnal tidal frequency, 1.1e-5 Hz, from strain
inside it alone (flexure_englacial.py; no GNSS height enters): the profiling
radar on each of the four lines, on the four together, and the ApRES at GA04,
the last two in the colours of Figure 4 (apres_radar_depth.py). Transparent:
not measured, or hardly - one line barely narrows the modulus, and no radar
estimate constrains the attenuation (its interval is about the prior's). The
ApRES and the radar on GL2 in one beam, the main estimate, is in the text.
Posterior median and 68% interval. Right, on the same
vertical scale, the polycrystalline ice of Yamauchi et al. (2024, Rev. Sci.
Instrum. 95, 075108) against frequency, drawn as in their Fig. 11 from their
supplementary data (data/yamauchi_2024_fig11.csv): the modulus calculated with
the sample's final area (black) and its initial area (grey), two calculations
from one measurement, not a range; the primary run filled, the additional run
open; dashed, the unrelaxed modulus. Grey band: the frequencies the survey's
repeats sample, one over the longest line's span of passes to one over the
closest two passes of a line. (A sinusoid needs two samples a cycle, so evenly
spaced repeats would resolve only up to half the upper edge.) The tide is a decade slower than their
slowest oscillation, so the field has its own panels instead of a point far
off the end of the curves.

(a, b) the magnitude of Young's modulus, (c, d) the attenuation Q^-1 =
tan(loss angle).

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

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, HERE)
sys.path.insert(0, os.path.join(os.path.dirname(HERE), "diagnostics"))
import paperstyle as ps  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402

FIGS = vf.FIGS
FAINT = 0.35
#: The panels by name: column label, key in flexure_englacial.npz, colour, marker, size, opacity in the modulus and
#: in the attenuation panel.
FIELD = [(n, n, ps.LINE_COLOR[n], ps.LINE_MARKER[n], 11, FAINT, FAINT) for n in ("GL1", "GL2", "GL3", "GL4")]
FIELD += [("Four\nlines", "radar", ps.RADAR, "P", 14, 1, FAINT), ("ApRES", "ApRES", ps.BLACK, "*", 17, 1, 1)]
Q_FLOOR = 0.05
LAB_INITIAL = "0.62"          # the grey of their Fig. 11


def sampled():
    """Frequencies [Hz] of the longest span and of the closest repeat of the passes the fits use, over the lines."""
    D = vf.loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    T = [np.sort(np.asarray(l.tmid, float)[np.asarray(l.pass_ok).astype(bool) & np.isfinite(l.tide)]) for l in np.atleast_1d(D.lines)]
    span, gap = max(np.ptp(t) for t in T), min(np.diff(t).min() for t in T)
    print("repeats: closest %.2f h, longest span %.2f d: %.2e to %.2e Hz" % (gap / 3600, span / 86400, 1 / span, 1 / gap))
    return 1 / span, 1 / gap


def main():
    B = np.load(os.path.join(FIGS, "flexure_englacial.npz"))
    ps.apply()
    fig, ((ana, axa), (anb, axb)) = plt.subplots(2, 2, figsize=(ps.WIDTH * 0.88, 8.2), sharex="col", sharey="row",
                                                 gridspec_kw=dict(width_ratios=[1, 1.55], wspace=0.07, hspace=0.18, left=0.1, right=0.985, top=0.86, bottom=0.12))
    for x, (name, k, color, marker, ms, *alphas) in enumerate(FIELD):
        E, q = B[k + "_E"][1:4], B[k + "_Q"][1:4]
        print("%s: |E| %.2f (%.2f to %.2f) GPa, Q^-1 %.2f (%.2f to %.2f)" % (name.replace("\n", " "), E[1], E[0], E[2], q[1], q[0], q[2]))
        for ax, v, alpha in ((ana, E, alphas[0]), (anb, q, alphas[1])):
            ax.plot([x, x], [v[0], v[2]], color=color, lw=2.4, alpha=alpha, solid_capstyle="butt", zorder=4)
            ax.plot([x], [v[1]], ls="none", color=color, marker=marker, ms=ms, alpha=alpha, zorder=5, **ps.OUTLINE)
    for run, face in (("primary", None), ("additional", "white")):
        f, Ei, Ef, q = vf.lab(run)
        for ax, v, c in ((axa, Ei / 1e9, LAB_INITIAL), (axa, Ef / 1e9, ps.BLACK), (axb, q, ps.BLACK)):
            if np.isfinite(v).any():
                ax.plot(f, v, color=c, lw=ps.LW, marker="o", ms=6.5, mfc=face or c, mec=c, mew=1.4, zorder=3 if face else 2)
    band = sampled()
    for ax in (axa, axb):
        ax.axvspan(*band, color=ps.GREY, alpha=0.25, lw=0, zorder=0)
    for ax in (ana, axa):
        ax.axhline(vf.E_U / 1e9, **ps.REFERENCE)
    axa.set_xscale("log"); axb.set_yscale("log")
    axa.set_xlim(2e-6, 20); axa.set_ylim(0, 10.5); axb.set_ylim(Q_FLOOR, 5)
    ana.set_xlim(-0.6, len(FIELD) - 0.4)
    anb.set_xticks(range(len(FIELD))); anb.set_xticklabels([f[0] for f in FIELD])
    anb.set_yticks([0.1, 1]); anb.set_yticklabels(["0.1", "1"])
    axb.set_xticks(10.0 ** np.arange(-5, 2))
    ana.set_ylabel("Modulus magnitude [GPa]")
    anb.set_ylabel(r"Attenuation $Q^{-1}$")
    anb.set_xlabel("Strain inside the floating ice, daily tide")
    axb.set_xlabel("Loading frequency [Hz]")
    for ax, l in zip((ana, axa, anb, axb), "abcd"):
        ps.grid(ax)
        ps.letter_above(ax, l)
    fig.align_ylabels((ana, anb))
    h = [Line2D([], [], color=ps.BLACK, marker="o", ms=6.5, lw=ps.LW, label="Laboratory, final area"),
         Line2D([], [], color=LAB_INITIAL, marker="o", ms=6.5, lw=ps.LW, label="Laboratory, initial area"),
         Line2D([], [], color=ps.BLACK, marker="o", ms=6.5, mfc="white", mew=1.4, lw=ps.LW, label="Laboratory, additional run"),
         Line2D([], [], label="Solid elastic ice", **ps.REFERENCE),
         Patch(facecolor=ps.GREY, alpha=0.25, label="Sampled by our repeats")]
    ps.key(fig, h, ncol=3, fontsize=13, columnspacing=1.2, handlelength=1.9, handletextpad=0.5)
    print(ps.save_checked(fig, os.path.join(FIGS, "flexure_rheology")))


if __name__ == "__main__":
    main()
