"""The two deformation regimes the repeat-pass radar measures.

ELASTIC, top row: the bending of the layers by the tide. Passes days
apart on the 2022 Windless Bight lines; the surface-referenced phase of
every pair, stacked against the tide difference (vdef.tidalStack,
figs/tidal_stack_nozc.mat), gives the displacement of each layer relative
to the surface per metre of tide.
  (a) that response against depth, each line's median over its blocks
      seaward of the grounding line with the interquartile band;
  (b) the same response at 130 m depth along each line, against distance
      from the grounding line, with the pass-jackknife sigma.

VISCOUS, bottom rows: spreading of the shelf and compaction of the firn.
Passes a season apart (February and December 2024) on the camp-to-McMurdo
transect; the displacement of each layer comes from the range-bin offset
of the layering (coarse) and, where the two tracks lie close enough for
the pair to stay coherent, from the phase after that offset is removed
(fine) (scripts/diagnostics/transect_strain.m, figs/transect_strain.mat).
  (c) the displacement rate against depth, the median over the blocks with
      a tracked ice base, referenced at the base of the firn: curved where
      the firn compacts, a straight line below it whose slope is the
      viscous vertical strain rate; the same-season null pairs through the
      identical chain;
  (d) that strain rate along the transect; (e) the firn compaction rate.

Morrow et al. (2026) style (paperstyle.py). Run with the figure env:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/deformation_regimes.py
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
import transect_data as td  # noqa: E402

Z_TIDE = 130.0          # depth of the along-line tidal response [m]
BASE_MARGIN = 15.0      # tidal response is not drawn within this of the ice base [m]


def tidal():
    M = loadmat(os.path.join(td.FIGS, "tidal_stack_nozc.mat"), squeeze_me=True, struct_as_record=False)
    out = []
    for o in np.atleast_1d(M["OUT"]):
        z = np.asarray(o.zsel, float)
        a = np.array(o.a_t, float) * 1e3            # mm per m of tide
        sd = np.array(o.a_t_sd, float) * 1e3
        a[z[:, None] > (np.asarray(o.base, float) - BASE_MARGIN)[None, :]] = np.nan
        out.append(dict(name=str(o.name).split("_")[-1], z=z, a=a, sd=sd, x=(np.asarray(o.x_sea, float) - gl.crossing(str(o.name)[-3:])) / 1e3))
    return out


def main():
    T = tidal()
    D = td.load()
    ps.apply()
    fig = plt.figure(figsize=(ps.WIDTH, 11.0))
    outer = fig.add_gridspec(2, 1, height_ratios=[1.0, 1.75], hspace=0.36,
                             left=0.085, right=0.985, top=0.925, bottom=0.065)
    top = outer[0].subgridspec(1, 2, width_ratios=[1, 2.3], wspace=0.24)
    bot = outer[1].subgridspec(2, 2, width_ratios=[1, 2.3], wspace=0.24, hspace=0.24)
    axa, axb = fig.add_subplot(top[0, 0]), fig.add_subplot(top[0, 1])
    axc = fig.add_subplot(bot[:, 0])
    axd = fig.add_subplot(bot[0, 1])
    axe = fig.add_subplot(bot[1, 1], sharex=axd)

    # ---- elastic ----
    for t in T:
        col, mk = ps.LINE_COLOR[t["name"]], ps.LINE_MARKER[t["name"]]
        sea = t["x"] > 0.25
        med = np.nanmedian(t["a"][:, sea], axis=1)
        q1, q3 = np.nanpercentile(t["a"][:, sea], [25, 75], axis=1)
        ok = np.isfinite(med)
        axa.fill_betweenx(t["z"][ok], q1[ok], q3[ok], color=col, alpha=0.15, lw=0)
        axa.plot(med[ok], t["z"][ok], color=col, lw=ps.LW)
        k = np.argmin(np.abs(t["z"] - Z_TIDE))
        o = np.argsort(t["x"])
        axb.errorbar(t["x"][o], t["a"][k, o], yerr=t["sd"][k, o], color=col, marker=mk, ms=6.5, lw=ps.LW,
                     elinewidth=0.9, capsize=0, **ps.OUTLINE)
    axa.axvline(0, **ps.REFERENCE)
    axa.axhline(Z_TIDE, **ps.REFERENCE)
    axa.invert_yaxis()
    axa.set_xlabel(r"Tidal displacement [mm m$^{-1}$]")
    axa.set_ylabel("Depth [m]")
    axb.axhline(0, **ps.REFERENCE)
    axb.axvline(0, **ps.REFERENCE)
    axb.set_xlabel(gl.AXIS_LABEL)
    axb.set_ylabel(r"Tidal displacement [mm m$^{-1}$]")
    for ax in (axa, axb):
        lo, hi = (ax.get_xlim() if ax is axa else ax.get_ylim())
        m = 1.25 * max(abs(lo), abs(hi))
        (ax.set_xlim if ax is axa else ax.set_ylim)(-m, m)
        ps.grid(ax)

    # ---- viscous + firn ----
    z, x = D["z"], D["x"]
    has_base = np.isfinite(D["z_base"])
    kf = np.argmin(np.abs(z - D["z_firn"]))

    def profile(dh):
        """median over the blocks of the displacement rate, each block referenced at the base of the firn"""
        A = dh / D["dt_yr"]
        A = A - np.nanmedian(A[max(kf - 1, 0):kf + 2], axis=0)[None, :]
        n = np.isfinite(A).sum(axis=1)
        med = np.full(len(z), np.nan)
        q = np.full((2, len(z)), np.nan)
        use = n >= max(5, 0.25 * A.shape[1])
        med[use] = np.nanmedian(A[use], axis=1)
        q[:, use] = np.nanpercentile(A[use], [25, 75], axis=1)
        return med, q
    zmax = np.nanmedian(D["z_base"][has_base]) - 10
    drew_fine = False
    for st, col in (("coarse", ps.COARSE), ("fine", ps.RADAR)):
        med, q = profile(D[st]["dh"][:, has_base])
        ok = np.isfinite(med) & (z <= zmax)
        if ok.sum() < 3:
            continue
        axc.fill_betweenx(z[ok], q[0, ok], q[1, ok], color=col, alpha=0.18, lw=0)
        axc.plot(med[ok], z[ok], color=col, lw=ps.LW)
        drew_fine = drew_fine or st == "fine"
    for u, ls in ((0, "-"), (1, "--")):
        med, _ = profile(D["coarse"]["null_dh"][:, u, :][:, has_base])
        ok = np.isfinite(med) & (z <= zmax)
        axc.plot(med[ok], z[ok], color=ps.NULL, lw=ps.LW, ls=ls)
    axc.axvline(0, **ps.REFERENCE)
    axc.axhline(D["z_firn"], **ps.REFERENCE)
    axc.invert_yaxis()
    axc.set_xlabel(r"Displacement rate [m yr$^{-1}$]")
    axc.set_ylabel("Depth [m]")
    lo, hi = axc.get_xlim()
    m = 1.2 * max(abs(lo), abs(hi))
    axc.set_xlim(-m, m)
    ps.grid(axc)

    for ax, f, scale, lab in ((axd, "eps_v", 1e3, r"Strain rate [$10^{-3}$ yr$^{-1}$]"),
                              (axe, "C", 1.0, r"Compaction [m yr$^{-1}$]")):
        c, fi = D["coarse"], D["fine"]
        ax.axhline(0, **ps.REFERENCE)
        ax.plot(x, c["null_" + f][0] * scale, "o", color=ps.NULL, ms=4.5, alpha=0.75, **ps.OUTLINE)
        ax.plot(x, c["null_" + f][1] * scale, "s", mfc="white", mec=ps.NULL, mew=1.0, ms=4.5, ls="none")
        ax.plot(x, c[f] * scale, "o", color=ps.COARSE, ms=4.5, alpha=0.6, **ps.OUTLINE)
        ax.plot(x, td.running_median(x, c[f] * scale), color=ps.COARSE, lw=ps.LW)
        ok = np.isfinite(fi[f])
        ax.plot(x[ok], fi[f][ok] * scale, "D", color=ps.RADAR, ms=5.5, **ps.OUTLINE)
        v = np.r_[c[f] * scale, c["null_" + f].ravel() * scale]
        lo, hi = np.nanpercentile(v, [2, 98])
        pad = 0.5 * (hi - lo)
        ax.set_ylim(lo - pad, hi + pad)
        ax.set_ylabel(lab)
        ps.grid(ax)
    plt.setp(axd.get_xticklabels(), visible=False)
    axe.set_xlabel("Distance from camp [km]")

    for ax, l in zip((axa, axb, axc, axd, axe), "abcde"):
        ps.letter_above(ax, l)
    h1 = [Line2D([], [], color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], lw=ps.LW, ms=6.5, **ps.OUTLINE,
                 label="Line " + n) for n in ("GL1", "GL2", "GL3", "GL4")]
    ps.panel_key(axb, h1, ncol=4)
    h2 = [Line2D([], [], color=ps.COARSE, marker="o", lw=ps.LW, ms=6, **ps.OUTLINE, label="Range bins")]
    if drew_fine or np.isfinite(D["fine"]["eps_v"]).any():
        h2.append(Line2D([], [], color=ps.RADAR, marker="D", lw=ps.LW, ms=6, **ps.OUTLINE, label="With phase"))
    h2 += [Line2D([], [], color=ps.NULL, marker="o", lw=ps.LW, ms=6, **ps.OUTLINE, label="February null"),
           Line2D([], [], color=ps.NULL, marker="s", mfc="white", mec=ps.NULL, mew=1.0, lw=ps.LW, ls="--", ms=6,
                  label="December null")]
    ps.panel_key(axd, h2, columnspacing=1.0, handlelength=1.8, bbox_to_anchor=(0.54, 1.0))
    print(ps.save_checked(fig, os.path.join(td.FIGS, "deformation_regimes")))


if __name__ == "__main__":
    main()
