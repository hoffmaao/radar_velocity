#!/usr/bin/env python3
"""Tidal strain and secular strain rate over each line's radargram.

One figure per line (GL1-GL4), three panels on ONE axis, the distance along
the line from the grounding line, so a feature in a profile can be read
straight down into the ice it was measured in:

  (a) tidal strain at 130 m, per metre of tide
  (b) secular vertical strain rate, depth-mean over 45-210 m
  (c) the radargram (multi-pass incoherent power, radargrams_nozc.mat)

The strain GRADIENT - the bending - is deliberately not here: it maps to
the tide less directly, and the along-line bending is already drawn
against the beam in strain_flexure.m.

ONE ESTIMATOR PER QUANTITY, EVERY BLOCK. Each block's tidal response
profile dh(z) goes through apres_radar_depth.legendre_fit over 45-210 m: a
quadratic in depth, strain its analytic derivative, the covariance
inflated by the measured residual correlation length; (a) reads that
strain at 130 m. Each block's secular rate profile - the stack's v_t,
fitted jointly with the tide - goes through the same fit at first order;
with no per-depth error for v_t (the stack saves none) the scatter about
the line sets it.

RATE CLIPPING. The stack scans the rate over a fixed grid (vdef.tidalStack
opts.vgrid; -6..6 mm/day until Oct 2026, -30..30 since, recorded per row as
v_edge). A cell AT the grid edge means the true rate is outside the scan;
on the old grid most depths toward the grounding zone did this. Those cells are
dropped from (b), and a block clipped at more than CLIP_FRAC of its depths
is drawn open in both panels - its tidal response was fitted
jointly with a rate pinned to the wrong value, so (a) is suspect there too.

Inputs: data/EAGER_2022_radar_block_profiles.csv (export_block_profiles.m)
and figs/radargrams_nozc.mat.

The dots above (c) mark the line's first (white) and last (black) column, as
on the maps. Morrow et al. (2026) style (paperstyle.py). Run from the repo root:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/line_profiles.py
Writes figs/EAGER_2022_<line>_profiles.{png,pdf}, and the per-block values as
data/EAGER_2022_line_profiles.csv (line, lat, lon, tidal_strain,
tidal_strain_sd [1e-5 per m of tide, at 130 m], tidal_strain_grad [the
same per m of depth: the fitted strain is a straight line in depth over
45-210 m], secular_rate, secular_rate_sd [1e-3/yr], clipped_frac), which
tidal_fence_movie.m draws - the curves under the fence AND the fence
colour - so the movie and these figures show the same numbers.
"""
import csv
import os
import sys
from collections import defaultdict

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from pyproj import Transformer
from scipy.io import loadmat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import apres_radar_depth as D  # noqa: E402
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402

ROOT = D.ROOT
BLOCKS = os.path.join(ROOT, "data", "EAGER_2022_radar_block_profiles.csv")
RADARGRAMS = os.path.join(ROOT, "figs", "radargrams_nozc.mat")
OUT = os.path.join(ROOT, "figs", "EAGER_2022_{}_profiles")
SUMMARY = os.path.join(ROOT, "data", "EAGER_2022_line_profiles.csv")

LINES = ("GL1", "GL2", "GL3", "GL4")
MIN_DEPTHS = 8          # a block needs this many depths in 45-210 m
EDGE_TOL = 0.01         # mm/day: a rate this close to the grid edge is at it
CLIP_FRAC = 0.25        # blocks clipped at more depths than this are drawn open
Y_RANGE = (5.5, 65.0)    # one range of (a) and of (b) for the four lines
DB_LO, DB_HI = 8, 99.5  # radargram percentile stretch

TO_PS = Transformer.from_crs("EPSG:4326", "EPSG:3031", always_xy=True)


def tidal_strain(z, y, e):
    """Tidal strain at Z_REF [1e-5 per m of tide] of one dh(z) profile, with its
    error and its depth gradient [1e-5 per m of tide, per m of depth]: the fit is
    quadratic in dh, so strain is a straight line in depth and these two numbers
    give it everywhere in the fit window (the movie's fence colour)."""
    s = (z >= D.FIT_LO) & (z <= D.FIT_HI) & np.isfinite(y) & np.isfinite(e) & (e > 0)
    if s.sum() < MIN_DEPTHS:
        return None
    f = D.legendre_fit(z[s], y[s], e[s])
    i = int(np.argmin(abs(f["z"] - D.Z_REF)))
    g = np.polyfit(f["z"], f["strain"], 1)[0]
    return f["strain"][i], f["sd"][i], g


def secular(z, v):
    """Depth-mean secular vertical strain rate [1e-3/yr] of a rate profile [mm/day]."""
    s = (z >= D.FIT_LO) & (z <= D.FIT_HI) & np.isfinite(v)
    if s.sum() < MIN_DEPTHS:
        return np.nan, np.nan
    r = v[s] - np.polyval(np.polyfit(z[s], v[s], 1), z[s])
    e = np.full(z.shape, max(np.sqrt((r ** 2).sum() / (s.sum() - 2)), 1e-6))
    f = D.legendre_fit(z[s], v[s], e[s], K=1)
    k = 365.25 / 100.0        # strain is d/dz x 100; mm/day per m -> 1e-3/yr
    return f["strain"][0] * k, f["sd"][0] * k


def radar_blocks():
    """{line: [(x_ps, y_ps, strain, sd, rate, sd, clipped fraction, lat, lon, strain gradient)]}."""
    prof = defaultdict(list)
    for r in csv.DictReader(open(BLOCKS)):
        prof[(r["line"], float(r["lat"]), float(r["lon"]))].append(
            (float(r["depth_m"]), float(r["a_t"]), float(r["a_t_sd"]), float(r["v_t"]),
             float(r["v_edge"])))
    out = defaultdict(list)
    for (ln, la, lo), rows in prof.items():
        z, y, e, vt, ve = (np.array(c, float) for c in zip(*rows))
        ts = tidal_strain(z, y, e)
        if ts is None:
            continue
        s = (z >= D.FIT_LO) & (z <= D.FIT_HI) & np.isfinite(vt)
        clip = np.abs(vt) >= ve - EDGE_TOL
        frac = float(clip[s].mean()) if s.any() else 1.0
        x, yps = TO_PS.transform(lo, la)
        # the drawn columns first, as draw() indexes them: strain, sd, rate, sd, clipped
        out[ln].append((x, yps) + ts[:2] + secular(z, np.where(clip, np.nan, vt)) + (frac, la, lo, ts[2]))
    return out


def write_summary(R):
    with open(SUMMARY, "w", newline="") as fh:
        w = csv.writer(fh)
        w.writerow(["line", "lat", "lon", "tidal_strain", "tidal_strain_sd", "tidal_strain_grad",
                    "secular_rate", "secular_rate_sd", "clipped_frac"])
        for ln in LINES:
            for b in R[ln]:
                w.writerow([ln, f"{b[7]:.7f}", f"{b[8]:.7f}", f"{b[2]:.4f}", f"{b[3]:.4f}",
                            f"{b[9]:.6f}"] + [f"{v:.4f}" for v in b[4:7]])
    return SUMMARY


def radargram(ln):
    """The line's radargram, columns ordered seaward: x [km from the grounding line], z [m], img [dB],
    and x of its first and last column as surveyed."""
    S = loadmat(RADARGRAMS, squeeze_me=True, struct_as_record=False)[ln]
    x = gl.distance(ln, S.lat, S.lon)
    x, o = np.unique(x, return_index=True)
    ends = gl.distance(ln, np.asarray(S.lat, float)[[0, -1]], np.asarray(S.lon, float)[[0, -1]])
    return dict(x=x, z=np.asarray(S.z, float), img=np.asarray(S.img, float)[:, o], start=ends[0], end=ends[1])


def draw_radargram(fig, ax, G):
    """The radargram in ax with its power bar beside it and the line's two ends marked above it."""
    v = G["img"][np.isfinite(G["img"])]
    pm = ax.pcolormesh(G["x"], G["z"], G["img"], cmap="gray_r", vmin=np.percentile(v, DB_LO), vmax=np.percentile(v, DB_HI),
                       shading="nearest", rasterized=True)
    ax.set_ylim(G["z"].max(), 0)
    ax.set_ylabel("Depth [m]")
    ax.set_xlabel(gl.AXIS_LABEL)
    ps.row_colorbar(fig, pm, ax, "Power [dB]")
    tr = ax.get_xaxis_transform()
    ax.plot([G["start"]], [1.04], transform=tr, clip_on=False, zorder=8, **ps.LINE_START)
    ax.plot([G["end"]], [1.04], transform=tr, clip_on=False, zorder=8, **ps.LINE_END)


END_KEYS = [Line2D([], [], label="Line start", **ps.LINE_START), Line2D([], [], label="Line end", **ps.LINE_END),
            Line2D([], [], label="Grounding line", **ps.REFERENCE)]


def draw(ln, G, blocks):
    fig = plt.figure(figsize=(ps.WIDTH, 10.4))
    gs = fig.add_gridspec(3, 1, height_ratios=[1, 1, 1.5], hspace=0.24, left=0.09, right=0.9, top=0.925, bottom=0.07)
    ax = [fig.add_subplot(gs[k, 0]) for k in range(3)]
    sb = gl.distance(ln, [b[7] for b in blocks], [b[8] for b in blocks])
    xl = (min(G["x"][0], sb.min()) - 0.08, max(G["x"][-1], sb.max()) + 0.08)
    labs = (r"Tidal strain [$10^{-5}$ m$^{-1}$]", r"Secular rate [$10^{-3}$ yr$^{-1}$]")
    good = np.array([b[6] <= CLIP_FRAC for b in blocks])
    for k, (a, lab) in enumerate(zip(ax[:2], labs)):
        a.axhline(0, **ps.REFERENCE)
        v, e = np.array([b[2 + 2 * k] for b in blocks]), np.array([b[3 + 2 * k] for b in blocks])
        for m, face in ((good, ps.RADAR), (~good, "white")):
            if m.any():
                a.errorbar(sb[m], v[m], yerr=e[m], ls="none", marker="o", ms=8, lw=1.3, color=ps.RADAR, mfc=face, zorder=3, **ps.OUTLINE)
        assert np.nanmax(np.abs(v) + e) < Y_RANGE[k], "%s: a block lies beyond the common range" % ln
        a.set_ylim(-Y_RANGE[k], Y_RANGE[k])
        a.set_ylabel(lab)
        a.tick_params(labelbottom=False)
        ps.grid(a)
    draw_radargram(fig, ax[2], G)
    for a, l in zip(ax, "abc"):
        a.axvline(0, **ps.REFERENCE)
        a.set_xlim(*xl)
        ps.letter_above(a, l, dx=-0.42)
    fig.align_ylabels(ax)
    h = [Line2D([], [], ls="none", marker="o", ms=8, color=ps.RADAR, label="Radar, 500 m blocks", **ps.OUTLINE)]
    if not good.all():
        h.append(Line2D([], [], ls="none", marker="o", ms=8, color=ps.RADAR, mfc="white", label="Rate outside the scan", **ps.OUTLINE))
    ps.key(fig, h + END_KEYS)
    fn = ps.save_checked(fig, OUT.format(ln))
    plt.close(fig)
    return fn[1]


def main():
    ps.apply()
    R = radar_blocks()
    print(f"wrote {write_summary(R)}")
    for ln in LINES:
        fn = draw(ln, radargram(ln), R[ln])
        nclip = sum(b[6] > CLIP_FRAC for b in R[ln])
        print(f"wrote {fn}: {len(R[ln])} blocks, {nclip} rate-clipped")


if __name__ == "__main__":
    main()
