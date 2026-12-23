"""The tidal vertical velocity below the firn in map view, at four times of one tidal cycle.

The map-view companion of scripts/figures/tidal_velocity_movie.py. Every
radargram column of the four 2022 lines (about one every 10 m) is one post
at its true position, coloured by the upward velocity of the ice below the
firn relative to the 60 m layer,

    w(x, t) = -abar(x) * d(tide)/dt,

abar the tidal response referenced at 60 m (figs/tidal_stack_nozc_ref60.mat,
a_t) averaged over depth from 70 m to 30 m above the ice base in each 200 m
block, interpolated along track between blocks. Its sigma is the
delete-one-pass jackknife of the SAME depth mean (a_t_jk), and a post is
drawn full size where |abar| is at least two sigma and shrinks in
proportion below that, so a line shows what it has measured.

Rows: the fastest falling tide, low water, the fastest rising tide and high
water of the 24.84 h window the movie plays (the largest range that starts
inside the survey), in the order they happen. Left of each map, the tide
through the window with that time marked. At high and low water the tide
rate is zero and so is the velocity: the response is elastic, in phase with
the tide.

The map frame is EPSG:3031 rotated so the survey runs along x, seaward to
the right, origin where the lines cross the grounding line on average, true scale (the
lines are about 130 m apart). The dashed line joins the lines' crossings of it; the
open dot is the first column of each product and the filled dot its last, in
the line's colour on the survey map (survey_locator.py).

Writes figs/tidal_velocity_map.{png,pdf}.

Morrow et al. (2026) style (paperstyle.py). Run with the figure env:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/tidal_velocity_map.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from matplotlib.lines import Line2D
from scipy.io import loadmat
import pyproj

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402
from tidal_velocity_movie import tide_series, FIGS, LINES, PERIOD_H, BASE_GAP  # noqa: E402

Z_TOP = 70.0           # the depth mean starts here [m], below the firn step
POST = 34.0            # full-size post area [points^2]


def depth_mean(O):
    """Per block: depth mean of the response over Z_TOP..base - BASE_GAP and its pass-jackknife sigma."""
    z = np.asarray(O.zsel, float)
    a, jk = np.array(O.a_t, float), np.array(O.a_t_jk, float)
    nb = a.shape[1]
    m, sd = np.full(nb, np.nan), np.full(nb, np.nan)
    for b in range(nb):
        k = (z >= Z_TOP) & (z <= O.base[b] - BASE_GAP) & np.isfinite(a[:, b])
        if k.sum() < 4:
            continue
        m[b] = a[k, b].mean()
        j = np.array([jk[k, b, q].mean() for q in range(jk.shape[2]) if np.isfinite(jk[k, b, q]).all()])
        if len(j) > 3:
            sd[b] = np.sqrt((len(j) - 1) / len(j) * ((j - j.mean()) ** 2).sum())
    return m, sd


def main():
    S = np.atleast_1d(loadmat(os.path.join(FIGS, "tidal_stack_nozc_ref60.mat"), squeeze_me=True, struct_as_record=False)["OUT"])
    RG = loadmat(os.path.join(FIGS, "radargrams_nozc.mat"), squeeze_me=True, struct_as_record=False)
    FF = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    tr = pyproj.Transformer.from_crs(4326, 3031, always_xy=True)

    # rotated survey frame: along the survey (seaward positive), across it, origin at the mean grounding-line crossing
    P, ground = {}, []
    for n in LINES:
        O = next(o for o in S if str(o.name).endswith(n))
        bx, by = tr.transform(np.asarray(O.lon, float), np.asarray(O.lat, float))
        cx, cy = tr.transform(np.asarray(RG[n].lon, float), np.asarray(RG[n].lat, float))
        xs = np.asarray(O.x_sea, float) / 1e3
        o = np.argsort(xs)
        ground.append((np.interp(gl.crossing(n) / 1e3, xs[o], bx[o]), np.interp(gl.crossing(n) / 1e3, xs[o], by[o])))
        P[n] = dict(O=O, bx=bx, by=by, cx=cx, cy=cy, xs=xs)
    allxy = np.concatenate([np.c_[p["cx"], p["cy"]] for p in P.values()])
    w, v = np.linalg.eigh(np.cov(allxy.T))
    u = v[:, np.argmax(w)]
    p1 = P[LINES[0]]
    i0, i1 = np.argmin(p1["xs"]), np.argmax(p1["xs"])
    if u @ np.array([p1["bx"][i1] - p1["bx"][i0], p1["by"][i1] - p1["by"][i0]]) < 0:
        u = -u
    org = np.mean(ground, axis=0)
    rot = lambda x, y: (((x - org[0]) * u[0] + (y - org[1]) * u[1]) / 1e3,          # noqa: E731
                        ((x - org[0]) * -u[1] + (y - org[1]) * u[0]) / 1e3)
    hs, hn = rot(*np.array(ground).T)

    posts = []
    for n in LINES:
        p = P[n]
        m, sd = depth_mean(p["O"])
        s, c = rot(p["cx"], p["cy"])
        bs, _ = rot(p["bx"], p["by"])
        o = np.argsort(bs)
        ok = np.isfinite(m[o])
        a = np.interp(s, bs[o][ok], m[o][ok], left=np.nan, right=np.nan)
        ok = np.isfinite(sd[o]) & np.isfinite(m[o])
        e = np.interp(s, bs[o][ok], sd[o][ok], left=np.nan, right=np.nan)
        q = np.clip(np.abs(a) / (2 * e), 0, 1)
        posts.append(dict(name=n, s=s, c=c, a=a, q=q))
        print("%s: depth-mean response %+.2f..%+.2f mm/m, median sigma %.2f; %d of %d posts at two sigma" % (
            n, 1e3 * np.nanmin(a), 1e3 * np.nanmax(a), 1e3 * np.nanmedian(e), np.sum(q >= 1), np.isfinite(a).sum()))

    # the tidal cycle of the movie and its four times
    ts, eta = tide_series()
    eta = eta - eta.mean()
    tp = np.concatenate([np.asarray(l.tmid, float)[np.isfinite(l.tmid)] for l in np.atleast_1d(FF.lines)])
    T = PERIOD_H * 3600.0
    c0 = np.arange(tp.min(), tp.max() - T, 1800.0)
    t0 = c0[int(np.argmax([np.ptp(eta[(ts >= c) & (ts <= c + T)]) for c in c0]))]
    tide = lambda t: np.interp(t, ts, eta)                              # noqa: E731
    rate = lambda t: (tide(t + 900.0) - tide(t - 900.0)) / 0.5          # noqa: E731
    tw = t0 + np.linspace(0, T, 1500)
    # low water, and the last high water of the window, with the extreme rates either side of low
    k_lo = np.argmin(tide(tw))
    k_fall = np.argmin(rate(tw[:k_lo]))
    k_rise = k_lo + np.argmax(rate(tw[k_lo:]))
    k_hi = k_rise + np.argmax(tide(tw[k_rise:]))
    times = [tw[k] for k in (k_fall, k_lo, k_rise, k_hi)]
    amax = np.nanmax(np.abs(np.concatenate([p["a"] for p in posts])))
    rmax = np.max(np.abs(rate(tw)))
    vlim = np.ceil(2 * 1e3 * amax * rmax * 10) / 10
    for t in times:
        print("t = %5.2f h: tide %+.2f m, rate %+.3f m/h" % ((t - t0) / 3600, tide(t), rate(t)))
    print("peak velocity %.2f mm/h; colour limits +/- %.1f mm/h" % (1e3 * amax * rmax, vlim))

    ps.apply()
    cmap, norm = ps.gmt_cmap("vik"), Normalize(-vlim, vlim)
    fig = plt.figure(figsize=(ps.WIDTH, 8.6))
    gs = fig.add_gridspec(4, 2, width_ratios=[1, 4.6], wspace=0.2, hspace=0.42, left=0.075, right=0.9, top=0.875, bottom=0.085)
    smin, smax = min(p["s"].min() for p in posts), max(p["s"].max() for p in posts)
    cmin, cmax = min(p["c"].min() for p in posts), max(p["c"].max() for p in posts)
    maps = []
    for r, t in enumerate(times):
        axt, ax = fig.add_subplot(gs[r, 0]), fig.add_subplot(gs[r, 1])
        axt.plot((tw - t0) / 3600, tide(tw), color=ps.BLACK, lw=ps.LW)
        axt.plot([(t - t0) / 3600], [tide(t)], marker="D", ms=9, color=ps.BLACK, ls="none", zorder=6, **ps.OUTLINE)
        axt.axhline(0, **ps.REFERENCE)
        axt.set_xlim(-0.6, PERIOD_H + 0.6)
        axt.set_ylim(-0.75, 0.75)
        axt.set_ylabel("Tide [m]")
        ps.grid(axt)
        ax.plot(hs, hn, **ps.REFERENCE)
        for p in posts:
            ax.plot(p["s"], p["c"], color="0.2", lw=0.5, zorder=2)
            wv = -1e3 * p["a"] * rate(t)
            ok = np.isfinite(wv)
            ax.scatter(p["s"][ok], p["c"][ok], s=np.maximum(POST * p["q"][ok], 1.5), c=wv[ok], cmap=cmap, norm=norm,
                       marker="s", linewidths=0, zorder=3)
            col = ps.LINE_COLOR[p["name"]]
            ax.plot([p["s"][0]], [p["c"][0]], zorder=6, **dict(ps.LINE_START, mec=col, mew=2.2))
            ax.plot([p["s"][-1]], [p["c"][-1]], zorder=6, **dict(ps.LINE_END, mfc=col, mec=col))
        ax.set_aspect("equal", adjustable="box")
        ax.set_xlim(smin - 0.2, smax + 0.2)
        ax.set_ylim(cmin - 0.17, cmax + 0.17)
        ax.set_ylabel("Across [km]")
        ps.grid(ax)
        if r < 3:
            axt.tick_params(labelbottom=False)
            ax.tick_params(labelbottom=False)
        ps.letter_above(axt, "abcdefgh"[2 * r], dx=-0.42)
        ps.letter_above(ax, "abcdefgh"[2 * r + 1], dx=-0.42)
        maps.append(ax)
    axt.set_xlabel("Time [h]")
    maps[-1].set_xlabel(gl.AXIS_LABEL)
    fig.canvas.draw()
    p0, p1 = maps[-1].get_position(), maps[0].get_position()
    H = p1.y1 - p0.y0
    cax = fig.add_axes([p0.x1 + 0.014, p0.y0 + 0.08 * H, 0.014, 0.84 * H])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label(r"Upward velocity below the firn [mm h$^{-1}$]", rotation=90, fontsize=17, labelpad=10)
    cb.ax.tick_params(labelsize=12)
    h = [Line2D([], [], color=ps.BLACK, lw=ps.LW, label="Tide"),
         Line2D([], [], label="Time of the map", marker="D", ms=9, color=ps.BLACK, ls="none", **ps.OUTLINE),
         Line2D([], [], label="Line start", **ps.LINE_START), Line2D([], [], label="Line end", **ps.LINE_END),
         Line2D([], [], label="Grounding line", **ps.REFERENCE),
         Line2D([], [], label="Twice its error or more", marker="s", ms=POST ** 0.5, color="0.45", ls="none"),
         Line2D([], [], label="Equal to its error", marker="s", ms=(POST / 2) ** 0.5, color="0.45", ls="none")]
    h += [Line2D([], [], label="Line " + n, **dict(ps.LINE_END, mfc=ps.LINE_COLOR[n], mec=ps.LINE_COLOR[n])) for n in LINES]
    h = [h[k] for k in (0, 1, 4, 2, 3, 5, 7, 8, 9, 10, 6)]     # the four lines together on the second row
    ps.key(fig, h, ncol=6, columnspacing=1.0, handlelength=1.6, handletextpad=0.4)
    print(ps.save_checked(fig, os.path.join(FIGS, "tidal_velocity_map")))


if __name__ == "__main__":
    main()
