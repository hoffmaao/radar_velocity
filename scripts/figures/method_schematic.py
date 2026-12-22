#!/usr/bin/env python3
"""Method schematic: the concept figure for repeat-pass vertical strain.

  (a) two passes at different tides: the antenna rides the surface and the
      surface rides the tide, so the vertical baseline B_z is the tide.
      A layer rides that heave and moves a further dh relative to the
      surface, the only part the method sees (not to scale);
  (b) the experiment: a layered floating column, the same line walked
      again and again;
  (c) a real interferogram (line GL3) as layer displacement relative to
      the surface, against distance from the grounding line: the pair
      with the strongest credible strain signal of the current build
      (scripts/diagnostics/igram_schematic.m); its times and tides print
      to stdout;
  (d) two passes with their surface returns aligned, and (e) the
      displacement between them, growing with depth;
  (f) the real pass times and tides of that line, every pair an
      interferogram, and the fit that separates the secular rate from
      the tidal response. The pair of (c) is highlighted.

The layout is Andrew's (kept on request, 21 Dec 2026): a drawing with its
labels on it, unlike the data figures. Type, palette and panel letters
are the paper's (paperstyle.py).

Input: data/EAGER_2022_igram_schematic.mat, extracted on the CReSIS
server by scripts/diagnostics/igram_schematic.m from the multipass product
of the current build (vdef.productDirs) through the production chain
(vdef.multilook with the vvel_defaults window; coalignment only on a
build that needs it), cropped to the column and decimated. The file
records the product, the build and the ref/sec pass indices.

    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/method_schematic.py
Writes figs/EAGER_2022_method_schematic.{png,pdf}
"""
import datetime
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Polygon, Rectangle

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grounding_line as gl  # noqa: E402
import grl_style  # noqa: E402  (arrow shapes only)
import paperstyle as ps  # noqa: E402

BLUE, ORANGE = ps.BLUE, ps.ORANGE            # the pass at the lower and at the higher tide
RAY, SNOW, FLOW = "0.35", ps.OLIVE, ps.PINK  # rays and baseline; accumulation; vertical velocity
INK, INK_SOFT = ps.BLACK, ps.GREY
ICE = "#eef3f8"; OCEAN = "#cfe3f5"; BED = "#d9cfc0"; LAYER = "#9db8d2"

C_LIGHT = 299792458.0

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))

# masked (incoherent) samples in a flat grey that cannot be mistaken for zero
DIV = ps.gmt_cmap("vik").copy()
DIV.set_bad("#c9c9c9")

sharp, arrow = grl_style.sharp, grl_style.arrow


def load_igram():
    from scipy.io import loadmat
    fn = os.path.join(ROOT, "data", "EAGER_2022_igram_schematic.mat")
    d = loadmat(fn, squeeze_me=True)
    return {k: v for k, v in d.items() if not k.startswith("__")}


def boxmean(a, kt, kx):
    """Separable 'same'-support boxcar mean with edge correction."""
    def box1(m, k, axis):
        if k <= 1:
            return m
        m = np.moveaxis(m, axis, 0)
        n = m.shape[0]
        c = np.concatenate([np.zeros((1,) + m.shape[1:], m.dtype),
                            np.cumsum(m, axis=0)], axis=0)
        lo = np.clip(np.arange(n) - k // 2, 0, n)
        hi = np.clip(np.arange(n) + (k - k // 2), 0, n)
        cnt = (hi - lo).reshape((n,) + (1,) * (m.ndim - 1))
        s = (c[hi] - c[lo]) / cnt
        return np.moveaxis(s, 0, axis)
    return box1(box1(a, kt, 0), kx, 1)


def pass_label(t_posix):
    t = datetime.datetime.fromtimestamp(t_posix, datetime.timezone.utc)
    return t.strftime("%d %b %H:%M")


def panel_a_geometry(ax):
    """Two-pass geometry: the antenna rides the surface, which rides the
    tide, so the vertical baseline IS the tide; rays go straight down.

    Everything belonging to one epoch shares one colour: pass i (the
    reference, at the HIGHER tide in the embedded pair) is orange - solid
    surface, marker, label, solid layer; pass j is blue - dashed surface,
    dotted layer. Blue = lower tide matches panel (b).

    SIGN CONVENTION, and it must stay this way: a HIGHER tide THINS the
    column (the measured sign, admittance -1.24 mm/m). Between the passes
    the surface falls by the heave B = y_i - y_j; the layer falls by that
    heave PLUS a further DH, so the layer sits DEEPER below the surface at
    the lower-tide epoch j than at the higher-tide epoch i. The rigid part
    B is invisible to the method - only the surface-referenced remainder
    is measurable - so the faint tick marks where the layer would sit had
    it merely ridden the tide, and the dh arrow spans DH alone, never the
    heave. dh here is the same quantity as the panel (b) profile and the
    interferogram colourbar: layer displacement relative to the surface."""
    y_i, y_j = 7.6, 6.4      # surface height at each pass epoch
    B = y_i - y_j            # tidal heave of the surface between passes
    DH = 0.75                # layer displacement relative to the surface,
                             # exaggerated (it is mm against m of heave)
                             # but kept well under B so the two read apart
    # pass i sits right of the B_z label so its ray clears the text. At
    # print width "$B_z$ = tide" is wider relative to the panel than it was
    # on the old 320 mm canvas, and 3.7 put the ray through the label - so
    # both antennas move right. The surface runs to 9.7, so pass j's label
    # at xj + 0.4 still has room.
    xi, xj = 4.5, 6.4        # antenna positions along the line

    # coordinate frame, top right: z up, x (along track) right, y into the
    # page. The axes are laid out in POINTS from the origin, so x and z are
    # the same length whatever the panel aspect, and both start at the edge
    # of the y glyph instead of under it.
    ox, oy = 8.2, 9.0
    L, R = 22, 4.5               # axis length and y-glyph radius [pt]
    ax.plot(ox, oy, "o", ms=2 * R, mfc="white", mec=INK, mew=1.0, zorder=7)
    ax.plot(ox, oy, "x", ms=R * 1.25, mew=1.0, color=INK, zorder=8)
    for dx, dy, lab, off, ha, va in ((0, L, "$z$", (5, L - 1), "left", "top"),
                                     (L, 0, "$x$", (L, 3), "center", "bottom")):
        ax.annotate("", xy=(ox, oy), xytext=(dx, dy), textcoords="offset points",
                    arrowprops=sharp("<|-", color=INK, lw=1.1, shrinkB=R + 0.5))
        ax.annotate(lab, xy=(ox, oy), xytext=off, textcoords="offset points",
                    fontsize=9, color=INK, ha=ha, va=va)
    # y to the LEFT of its glyph: below it sits the pass-i label
    ax.annotate("$y$", xy=(ox, oy), xytext=(-R - 2.5, 0),
                textcoords="offset points", fontsize=9, color=INK,
                ha="right", va="center")

    # the surface at the two epochs: the whole shelf rides the tide
    ax.plot([0.3, 9.7], [y_i, y_i], color=ORANGE, lw=2.2)
    ax.plot([0.3, 9.7], [y_j, y_j], color=BLUE, lw=1.6, ls="--")
    ax.text(9.55, y_i + 0.25, "air", fontsize=9, color=INK_SOFT, ha="right")
    ax.text(9.55, y_j - 0.65, "ice", fontsize=9, color=INK_SOFT, ha="right")

    # vertical baseline = the tidal heave of the surface
    arrow(ax, (0.9, y_j), (0.9, y_i), "<|-|>", head=(4.0, 1.8), color=RAY,
          lw=1.0)
    ax.text(1.25, (y_i + y_j) / 2, "$B_z$ = tide", fontsize=8, color=RAY,
            ha="left", va="center")

    # antennas ON the surface, one per epoch
    ax.plot(xi, y_i + 0.1, "s", ms=6, color=ORANGE)
    ax.text(xi + 0.4, y_i + 0.22, "pass $i$", fontsize=9, color=ORANGE,
            ha="left", va="bottom")
    ax.plot(xj, y_j + 0.1, "s", ms=6, color=BLUE)
    ax.text(xj + 0.4, y_j + 0.22, "pass $j$", fontsize=9, color=BLUE,
            ha="left", va="bottom")

    # nadir rays to the layer at each epoch. The layer baseline sits high
    # enough that the epoch-j layer, the rigid-heave tick and the dh arrow
    # all clear the bottom of the axes.
    XL0, XL1 = 1.2, 6.6          # layer extent along track
    LY0, LY1 = 3.95, 3.00        # epoch-i layer height at each end
    lay = lambda x: LY0 - (LY0 - LY1) / (XL1 - XL0) * (x - XL0)
    # each ray's tip lands ON its layer
    arrow(ax, (xi, y_i), (xi, lay(xi)), color=RAY, lw=1.3)
    arrow(ax, (xj, y_j), (xj, lay(xj) - (B + DH)), color=RAY, lw=1.3)

    # the layer at each epoch, coloured like its pass: solid orange at the
    # higher-tide epoch i, dotted blue at epoch j, which rode the surface
    # down by the heave B and then a further DH as the column thickened
    xs = np.linspace(XL0, XL1, 50)
    ax.plot([XL0, XL1], [LY0, LY1], color=ORANGE, lw=1.6)
    ax.plot(xs, lay(xs) - (B + DH), ls=":", color=BLUE, lw=1.3)
    ax.text(1.15, LY0 + 0.2, "layer", fontsize=9, color=ORANGE, ha="left",
            va="bottom")
    # where the layer would sit had it only ridden the tide: the rigid part
    # the method cannot see. Faint and local to the dh annotation.
    xt = np.array([3.95, 4.75])
    ax.plot(xt, lay(xt) - B, ls="--", color=INK_SOFT, lw=0.8)
    _ya, _yb = lay(4.3) - B, lay(4.3) - B - DH
    ax.plot([4.3, 4.3], [_ya, _yb], color=INK, lw=1.0, zorder=6)
    for _y in (_ya, _yb):
        ax.plot([4.16, 4.44], [_y, _y], color=INK, lw=1.0, zorder=6)
    # beside the bar, not under it: below, it ran into panel (b)'s
    # "low tide" header
    ax.text(4.55, (_ya + _yb) / 2, "$dh$", fontsize=9, color=INK,
            ha="left", va="center")

    ax.set_xlim(0, 10); ax.set_ylim(0.9, 10.4)
    ax.axis("off")


def panel_a_block(ax):
    """The experiment: a layered floating column walked 13 times."""
    X0, X1 = 1.2, 7.6           # front face extent
    SKX, SKY = 1.6, 0.9         # depth-direction skew

    def para(x0, x1, y0, y1, **kw):
        ax.add_patch(Polygon([(x0, y0), (x1, y0), (x1 + SKX, y1 + SKY),
                              (x0 + SKX, y1 + SKY)], closed=True, **kw))

    # ocean under the floating column
    ax.add_patch(Rectangle((X0, 1.9), X1 - X0, 0.7, fc=OCEAN, ec="none"))
    ax.add_patch(Polygon([(X1, 1.9), (X1, 2.6), (X1 + SKX, 3.5),
                          (X1 + SKX, 2.8)], closed=True, fc="#bcd6ee",
                         ec="none"))
    ax.text(X0 + 0.3, 2.22, "ocean", fontsize=9, color=INK_SOFT)

    # the ice column
    ax.add_patch(Rectangle((X0, 2.6), X1 - X0, 2.6, fc=ICE, ec=INK_SOFT,
                           lw=0.8))
    ax.add_patch(Polygon([(X1, 2.6), (X1, 5.2), (X1 + SKX, 6.1),
                          (X1 + SKX, 3.5)], closed=True, fc="#dde7f1",
                         ec=INK_SOFT, lw=0.8))
    para(X0, X1, 5.2, 5.2, fc="#f4f8fc", ec=INK_SOFT, lw=0.8)

    # internal layers as stacked sheets, topmost drawn last. Each sheet
    # gets front, top AND right-side faces so it reads as a closed slab
    # rather than an open box at the right-hand end.
    for k in range(4):
        y0 = 5.42 + 0.42 * k
        ax.add_patch(Rectangle((X0, y0), X1 - X0, 0.12, fc=ICE, ec=LAYER,
                               lw=0.8, zorder=3 + k))
        ax.add_patch(Polygon([(X1, y0), (X1, y0 + 0.12),
                              (X1 + SKX, y0 + 0.12 + SKY),
                              (X1 + SKX, y0 + SKY)], closed=True,
                             fc="#dfe9f3", ec=LAYER, lw=0.8, zorder=3 + k))
        para(X0, X1, y0 + 0.12, y0 + 0.12, fc="#f4f8fc", ec=LAYER, lw=0.8,
             zorder=3 + k)

    # the repeated passes on the surface sheet, both walking directions
    ytop = 5.42 + 0.42 * 3 + 0.12
    for f, col, flip in ((0.30, "#444444", False), (0.52, "#7a7a7a", True),
                         (0.74, "#ababab", False)):
        xa = X0 + f * SKX + 0.55
        xb = X1 + f * SKX - 0.55
        ya = ytop + f * SKY
        if flip:
            xa, xb = xb, xa
        arrow(ax, (xa, ya), (xb, ya), head=(4.5, 2.0), color=col, lw=1.3,
              zorder=8)
        for xd in np.linspace(xa, xb, 6)[1:-1]:
            ax.plot(xd, ya, "o", ms=3, mfc="white", mec=col, mew=0.7,
                    zorder=9)
    # what moves the layers
    ax.plot(0.8, 8.0, "v", ms=8, color=SNOW, zorder=5)
    ax.text(1.15, 8.0, "accumulation", fontsize=9, color=INK, va="center")
    # The arrow moves right of the rotated label; at x=0.55 its head, which
    # is ~0.3 data units across, ran through the glyphs of "vertical
    # velocity" sitting at 0.22.
    arrow(ax, (0.88, 5.5), (0.88, 3.9), head=(6.0, 2.8), color=FLOW,
          lw=2.0)
    # Set VERTICALLY beside the arrow. At print width the panel has only
    # ~1.3 data units of clear space left of the block, which will not hold
    # "velocity" horizontally at 8 pt; rotated, the label needs only its
    # line height and drops into empty panel instead of over the artwork.
    ax.text(0.24, 4.7, "vertical velocity", fontsize=9, color=INK,
            rotation=90, ha="center", va="center")

    ax.set_xlim(0, 10); ax.set_ylim(1.2, 10.4)
    ax.axis("off")


def from_grounding_line(d):
    """Distance of the interferogram's columns from the grounding line [km], seaward positive."""
    from scipy.io import loadmat
    line = str(d["product"])[-3:] if "product" in d else "GL3"
    F = loadmat(os.path.join(gl.FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    o = next(q for q in np.atleast_1d(F.lines) if str(q.name).endswith(line))
    at, s = np.asarray(d["x_km"], float) * 1e3, np.asarray(o.along_full, float)
    assert abs(np.ptp(at) - np.ptp(s)) < 60, "the interferogram and the line do not span the same track"
    return (o.x_flip_sign * (at - at[0] + s[0] - o.x_flip_ref) - gl.crossing(line)) / 1e3


def panel_a_igram(ax, cax, d):
    """The real pair, as a map of vertical displacement."""
    ph = np.asarray(d["phase"], dtype=float)
    coh = np.asarray(d["coherence"], dtype=float)
    x = from_grounding_line(d); z = d["depth_m"]; tw = d["twtt_us"]; nloc = d["n_local"]

    cpx = coh * np.exp(1j * ph)
    cpx[~np.isfinite(cpx)] = 0.0
    sm = boxmean(cpx, 3, 9)

    # surface reference, as in the production chain: the phase 50 ns below
    # the surface return defines zero for each column
    iref = int(np.argmin(np.abs(tw - 0.05)))
    refc = sm[max(iref - 1, 0):iref + 2, :].mean(axis=0)
    refc = refc / np.maximum(np.abs(refc), 1e-12)
    phi = np.angle(sm * np.conj(refc)[None, :])

    # metres of layer displacement per phase cycle, at each depth
    cyc_m = C_LIGHT / (2.0 * float(d["fc"]) * nloc)
    dh_mm = -phi / (2 * np.pi) * cyc_m[:, None] * 1e3

    rows = np.isfinite(z) & (z <= 300.0)
    dh = np.where(coh > 0.3, dh_mm, np.nan)[rows]

    o = np.argsort(x)
    pcm = ax.pcolormesh(x[o], z[rows], np.ma.masked_invalid(dh[:, o]), cmap=DIV,
                        vmin=-60, vmax=60, shading="nearest", rasterized=True)
    ax.set_ylim(300, 0)
    ax.set_xlim(x.min(), x.max())
    ax.axvline(0, color=INK_SOFT, lw=0.8, ls="--")
    ax.set_xlabel(gl.AXIS_LABEL)
    ax.set_ylabel("Depth [m]")

    dtide = float(d["tide_sec"]) - float(d["tide_ref"])
    dt_days = abs(float(d["t_sec"]) - float(d["t_ref"])) / 86400.0
    prod = str(d["product"]) if "product" in getattr(d, "files", d) else "GL3"
    prod = prod.replace("EAGER_2022_", "")
    print("panel (c) pair (%s): %s vs %s, tide %+.2f m, %.2f days apart" %
          (prod, pass_label(float(d["t_sec"])), pass_label(float(d["t_ref"])),
           dtide, dt_days))

    cb = plt.colorbar(pcm, cax=cax)
    cb.set_label("Layer displacement [mm]")


ZS = [1.2, 3.1, 5.4]              # layer depths (drawing units)
GROW = [0.10, 0.28, 0.52]         # displacement growing with depth


def panel_b(ax):
    """The two-pass column sketch; the dh(z) response lives in its own
    formal axes (panel_b_profile)."""
    for k, (x0, col, lbl) in enumerate(
            [(1.6, BLUE, "low tide"),
             (4.4, ORANGE, "high tide")]):
        ax.plot([x0, x0], [0.4, 7.6], color=INK_SOFT, lw=0.8)
        # surface return, aligned between passes
        ax.plot([x0 - 0.35, x0 + 0.35], [7.2, 7.2], color=col, lw=3.0)
        for z, g in zip(ZS, GROW):
            # rising tide thins the column (the measured sign), so the
            # high-tide pass's layers sit SHALLOWER relative to the surface
            y = 7.2 - z + (g if k == 1 else 0.0)
            ax.plot([x0 - 0.28, x0 + 0.28], [y, y], color=col, lw=2.0)
        ax.text(x0, 7.95, lbl, fontsize=9, color=col, ha="center")
    # connectors showing the growing offset
    for z, g in zip(ZS, GROW):
        ax.annotate("", xy=(4.05, 7.2 - z + g), xytext=(1.95, 7.2 - z),
                    arrowprops=dict(arrowstyle="-", ls=":", color=INK_SOFT))
    ax.set_xlim(0.3, 5.8); ax.set_ylim(0, 8.6)
    ax.axis("off")


def panel_b_profile(ax):
    """The layer displacement response dh(z), on formal labelled axes.
    The values are the schematic ones from the column sketch, so the axes
    carry labels but no numeric ticks."""
    dh = [0.0] + GROW
    z = [0.0] + ZS
    ax.plot(dh, z, "-o", color=INK, lw=1.8, ms=4)
    ax.set_xlim(-0.04, GROW[-1] * 1.18)
    ax.set_ylim(ZS[-1] * 1.18, -0.15)               # depth increases down
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("Layer displacement", fontsize=9, color=INK)
    ax.set_ylabel("Depth", fontsize=9, color=INK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK_SOFT)
        ax.spines[side].set_linewidth(0.8)


def panel_c(ax, d):
    """The tide sampling and pair network, on formal labelled axes: time
    on x, metres of tide on y.

    The axes are unticked and generically labelled, so the x origin is
    arbitrary: work in days since the first pass rather than anchoring to
    a calendar date. The harmonic basis is in cycles per day, so a
    constant shift only moves the fitted phase - the curve is unchanged.
    Every limit and callout position is derived from the data, so a
    re-extract over a different window still renders in frame."""
    # the real sampling: per-pass times and tides (the CATS2008
    # tide at each pass) of the line the pair is from
    t = (d["t_pass"] - d["t_pass"].min()) / 86400.0
    eta = d["tide_pass"] - d["tide_pass"].mean()
    span = float(t.max() - t.min())

    # display curve: diurnal + semidiurnal harmonics through the samples
    w1, w2 = 2 * np.pi, 4 * np.pi          # per day
    def design(tt):
        return np.column_stack([np.ones_like(tt), np.cos(w1 * tt),
                                np.sin(w1 * tt), np.cos(w2 * tt),
                                np.sin(w2 * tt)])
    coef, *_ = np.linalg.lstsq(design(t), eta, rcond=None)
    rms = float(np.sqrt(np.mean((design(t) @ coef - eta) ** 2)))
    print(f"panel (f) tide harmonics: rms misfit {rms*1000:.0f} mm")

    # a small left overhang, and a right one long enough to carry the
    # curve out under the "tide(t)" label
    ts = np.linspace(t.min() - 0.031 * span, t.max() + 0.115 * span, 400)
    ax.plot(ts, design(ts) @ coef, color=INK_SOFT, lw=1.2, zorder=1)

    # limits from the data: a small left pad, a wider right pad holding the
    # curve overhang, the "tide(t)" label and the callout; y symmetric
    # about zero with headroom for the callout below the mesh
    x_lo, x_hi = t.min() - 0.11 * span, t.max() + 0.42 * span
    y_hi = 1.44 * float(np.abs(eta).max())

    # all-pairs chords, very light: the network
    n = len(t)
    for i in range(n):
        for j in range(i + 1, n):
            ax.plot([t[i], t[j]], [eta[i], eta[j]],
                    color=BLUE, lw=0.6, alpha=0.22, zorder=2)
    # the pair embedded in panel (a); older extracts called ref_idx main_idx
    ref_key = "ref_idx" if "ref_idx" in getattr(d, "files", d) else "main_idx"
    ia, ja = int(d["sec_idx"]) - 1, int(d[ref_key]) - 1
    ax.plot([t[ia], t[ja]], [eta[ia], eta[ja]],
            color=ORANGE, lw=1.8, zorder=3)
    # point the callout at the later end of the chord, wherever the pair sits
    ie = ia if t[ia] > t[ja] else ja
    ax.annotate("pair shown above",
                xy=(t[ie] + 0.011 * span, eta[ie] + 0.013 * y_hi),
                xytext=(t[ie] + 0.10 * span, -0.92 * y_hi),
                fontsize=9, color=ORANGE, ha="center",
                arrowprops=sharp("-|>", color=ORANGE, lw=0.9, shrinkB=2))
    for ti, ei in zip(t, eta):
        ax.plot(ti, ei, "o", ms=6, mfc=ORANGE, mec="white", mew=0.8,
                zorder=4)
    ax.text(ts[-1] + 0.015 * span, float((design(ts[-1:]) @ coef)[0]), "tide(t)",
            fontsize=9, color=INK_SOFT, va="center")

    # generic axes: the per-epoch displacement rides the tide in time, so
    # the panel reads as the estimation concept, not a tide gauge record.
    # The samples ARE the real pass times and tides; the labels stay
    # general and the ticks stay off.
    ax.set_xlim(x_lo, x_hi)
    ax.set_ylim(-y_hi, y_hi)
    ax.set_xticks([]); ax.set_yticks([])
    ax.set_xlabel("Time", fontsize=9, color=INK)
    ax.set_ylabel("Displacement", fontsize=9, color=INK)
    for side in ("top", "right"):
        ax.spines[side].set_visible(False)
    for side in ("left", "bottom"):
        ax.spines[side].set_color(INK_SOFT)
        ax.spines[side].set_linewidth(0.8)


def panel_c_formula(ax):
    """The joint fit, with its two terms named."""
    ax.text(5.0, 2.15, r"$x_k = a + b\,t_k + c\,\mathrm{tide}(t_k)$",
            fontsize=11, color=INK, ha="center")
    ax.annotate("secular strain rate", xy=(4.3, 1.75), xytext=(1.2, 0.35),
                fontsize=9, color=INK,
                arrowprops=sharp("-|>", color=INK_SOFT, lw=0.9, shrinkA=2))
    ax.annotate("tidal response", xy=(6.3, 1.75), xytext=(7.2, 0.35),
                fontsize=9, color=INK,
                arrowprops=sharp("-|>", color=INK_SOFT, lw=0.9, shrinkA=2))
    ax.set_xlim(0, 10); ax.set_ylim(0, 3)
    ax.axis("off")


def main():
    d = load_igram()

    ps.apply()
    # drawn at print size (170 mm): the paper's 12 in canvas and its type, scaled together
    plt.rcParams.update({"font.size": 8.5, "axes.labelsize": 9.5, "xtick.labelsize": 8, "ytick.labelsize": 8,
                         "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
                         "xtick.major.size": 2.5, "ytick.major.size": 2.5})
    # Authored AT PRINT SIZE: two-column width, so the 8 pt set here is
    # 8 pt on the page. Was 12.6 in (320 mm), which scaled into a 170 mm
    # column turned every label into 4-6 pt.
    fig = plt.figure(figsize=grl_style.figsize(grl_style.TWO_COL_MM, 0.72))
    fig.patch.set_facecolor("white")

    # panel designators and header lines are deliberately absent: the
    # (a)/(b)/(c) lettering is added separately in the slide or manuscript
    ax_geo = fig.add_axes([0.02, 0.535, 0.21, 0.395])
    ax_blk = fig.add_axes([0.245, 0.545, 0.27, 0.375])
    ax_ig  = fig.add_axes([0.583, 0.60, 0.297, 0.30])
    cax    = fig.add_axes([0.888, 0.60, 0.011, 0.30])
    panel_a_geometry(ax_geo)
    panel_a_block(ax_blk)
    panel_a_igram(ax_ig, cax, d)

    axb = fig.add_axes([0.03, 0.125, 0.24, 0.42])
    axp = fig.add_axes([0.30, 0.165, 0.115, 0.30])
    axc = fig.add_axes([0.46, 0.28, 0.45, 0.245])
    axf = fig.add_axes([0.465, 0.125, 0.44, 0.115])
    panel_b(axb)
    panel_b_profile(axp)
    panel_c(axc, d)
    panel_c_formula(axf)

    for a, l, x, y in ((ax_geo, "a", 0.035, 0.915), (ax_blk, "b", 0.27, 0.915), (ax_ig, "c", 0.553, 0.935),
                       (axb, "d", 0.035, 0.515), (axp, "e", 0.29, 0.515), (axc, "f", 0.44, 0.545)):
        fig.text(x, y, l, ha="center", va="center", fontsize=8.5, bbox=dict(ps.LETTER_BOX, lw=0.6))
    for a, b in ps.overlaps(fig):
        if a.startswith("text") and b.startswith("text"):
            print("OVERLAP: %s  <->  %s" % (a, b))
    out = os.path.join(gl.FIGS, "EAGER_2022_method_schematic")
    fig.savefig(out + ".pdf", bbox_inches="tight", pad_inches=0.05, metadata={"CreationDate": None, "Producer": None, "Creator": None})
    fig.savefig(out + ".png", bbox_inches="tight", pad_inches=0.05, metadata={"Software": ""}, dpi=300)
    print("wrote %s.{png,pdf}" % out)


if __name__ == "__main__":
    main()
