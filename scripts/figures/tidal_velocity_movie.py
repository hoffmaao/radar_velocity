"""The tidal vertical velocity inside the ice, on the radargrams, through one tidal cycle.

Each 2022 line is a depth-distance section: its radargram (main pass of the
surface-coupled build, figs/radargrams_nozc.mat) in grey, and over it the
vertical velocity of the layers RELATIVE TO THE 60 m LAYER,

    w(x, z, t) = -a(x, z) * d(tide)/dt,

positive upward. a(x, z) is the measured tidal response referenced 60 m
below the surface (figs/tidal_stack_nozc_ref60.mat, a_t: displacement away
from the reference per metre of tide, trend-controlled; positive is deeper,
hence the minus sign), in its 200 m blocks and 10 m depth cells, a three-cell
running mean in depth, interpolated between blocks. The tide is the
CATS2008 prediction every response was fitted against
(scripts/diagnostics/cats2008_apres_window.csv); the cycle is the 24.84 h
window of largest range that starts between the first and last pass.

Why relative to 60 m: the whole column rides the tide by about a metre, and
the response referenced near the surface carries a step across the lower
firn that is not strain in the ice (scripts/figures/tidal_reality_check.py).
What is left below 60 m is the depth-varying part: layers that close on or
open from the 60 m layer as the shelf bends. The colour is opaque where the
velocity is large and lets the echoes through where it is small, and it
fades where the response is within its own error (opacity proportional to
|a| / (2 sigma) up to one, sigma the delete-one-pass jackknife a_t_sd), so
a noisy line does not paint a section it has not measured; nothing is
drawn within 30 m of the ice base or below it, or where no response was
estimated. The strain is in phase with the tide, so the velocity peaks at
mid-tide and vanishes at high and low water.

The panels above the sections are the tide over the window and its rate,
with the current time marked. Sections share one distance axis, seaward of
each line's crossing of the grounding line; the white dot is the first column of the product and the
black dot the last.

Writes figs/EAGER_2022_tidal_velocity_movie.mp4 and a still
(figs/tidal_velocity_still.{png,pdf}) at the fastest rising tide.

Morrow et al. (2026) style (paperstyle.py). Run with the figure env:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/tidal_velocity_movie.py [--still]
"""
import os
import subprocess
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import Normalize
from scipy.io import loadmat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))
TIDE_CSV = os.path.join(ROOT, "scripts", "diagnostics", "cats2008_apres_window.csv")
LINES = ("GL1", "GL2", "GL3", "GL4")
PERIOD_H = 24.84
NFRAMES, FPS = 72, 12
Z_MAX = 300.0          # deepest depth drawn [m]
BASE_GAP = 30.0        # nothing within this of the ice base [m]
SMOOTH_Z = 3           # running mean in depth [cells of 10 m]
DATENUM_1970 = 719529.0


def tide_series():
    """CATS2008 at the site: UTC seconds since 1970 and tide [m]."""
    d = np.genfromtxt(TIDE_CSV, delimiter=",", skip_header=1, usecols=(0, 2))
    return (d[:, 0] - DATENUM_1970) * 86400.0, d[:, 1]


def polar_stereo(lat, lon):
    """EPSG:3031 on the sphere-free shortcut that is enough for a 5 km line: a local
    tangent-plane east, north [m] about the line's own mean position."""
    lat, lon = np.asarray(lat, float), np.asarray(lon, float)
    r = 6371e3
    return r * np.cos(np.deg2rad(np.mean(lat))) * np.deg2rad(lon - np.mean(lon)), r * np.deg2rad(lat - np.mean(lat))


def section(name, O, R):
    """One line: radargram grey image, response field on the radargram grid, x of its columns."""
    # distance from the grounding line of every radargram column, from the blocks' own values
    lat = np.r_[np.asarray(O.lat, float), np.asarray(R.lat, float)]
    lon = np.r_[np.asarray(O.lon, float), np.asarray(R.lon, float)]
    e, n = polar_stereo(lat, lon)
    nb = len(O.lat)
    G = np.c_[np.ones(nb), e[:nb], n[:nb]]
    sea = (np.asarray(O.x_sea, float) - gl.crossing(name)) / 1e3
    p = np.linalg.lstsq(G, sea, rcond=None)[0]
    x = p[0] + p[1] * e[nb:] + p[2] * n[nb:]
    z = np.asarray(R.z, float)
    kz = z <= Z_MAX
    img = np.asarray(R.img, float)[kz]
    lo, hi = np.nanpercentile(img, [5, 99.5])
    grey = 0.97 - 0.82 * np.clip((img - lo) / (hi - lo), 0, 1)
    # the response, smoothed in depth, on the radargram grid
    zs, xs = np.asarray(O.zsel, float), sea
    below = zs[:, None] > (np.asarray(O.base, float) - BASE_GAP)[None, :]
    o = np.argsort(xs)

    def on_grid(f):
        f = np.array(f, float)
        f[below] = np.nan
        k = np.ones(SMOOTH_Z)
        ok = np.isfinite(f)
        num = np.apply_along_axis(lambda c: np.convolve(c, k, "same"), 0, np.where(ok, f, 0.0))
        den = np.apply_along_axis(lambda c: np.convolve(c, k, "same"), 0, ok.astype(float))
        f = np.where(ok & (den > 0), num / np.maximum(den, 1), np.nan)
        fz = np.array([np.interp(z[kz], zs, f[:, b], left=np.nan, right=np.nan) for b in o]).T   # depth x block
        g = np.full((kz.sum(), len(x)), np.nan)
        for i in range(kz.sum()):
            g[i] = np.interp(x, xs[o], fz[i], left=np.nan, right=np.nan)
        g[z[kz][:, None] > (np.asarray(R.base, float) - BASE_GAP)[None, :]] = np.nan
        return g
    A = on_grid(O.a_t)
    # the running mean of sigma, not sigma of the running mean: neighbouring depth cells share
    # their passes, so their errors do not average down
    with np.errstate(invalid="ignore", divide="ignore"):
        Q = np.clip(np.abs(A) / (2 * on_grid(O.a_t_sd)), 0, 1)
    Q[~np.isfinite(Q)] = 0.0
    if x[0] > x[-1]:                     # draw seaward to the right; remember which end is the start
        return dict(name=name, x=x[::-1], z=z[kz], grey=grey[:, ::-1], A=A[:, ::-1], Q=Q[:, ::-1], start_right=True)
    return dict(name=name, x=x, z=z[kz], grey=grey, A=A, Q=Q, start_right=False)


def main(still_only=False):
    S5 = np.atleast_1d(loadmat(os.path.join(FIGS, "tidal_stack_nozc_ref60.mat"), squeeze_me=True, struct_as_record=False)["OUT"])
    RG = loadmat(os.path.join(FIGS, "radargrams_nozc.mat"), squeeze_me=True, struct_as_record=False)
    FF = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    secs = [section(n, next(o for o in S5 if str(o.name).endswith(n)), RG[n]) for n in LINES]

    # the tidal cycle
    ts, eta = tide_series()
    eta = eta - eta.mean()
    tp = np.concatenate([np.asarray(l.tmid, float)[np.isfinite(l.tmid)] for l in np.atleast_1d(FF.lines)])
    T = PERIOD_H * 3600.0
    c0 = np.arange(tp.min(), tp.max() - T, 1800.0)
    rng = [np.ptp(eta[(ts >= c) & (ts <= c + T)]) for c in c0]
    t0 = c0[int(np.argmax(rng))]
    tide = lambda t: np.interp(t, ts, eta)                                   # noqa: E731
    rate = lambda t: (tide(t + 900.0) - tide(t - 900.0)) / 0.5               # m per hour  # noqa: E731
    tf = t0 + np.arange(NFRAMES) * T / NFRAMES
    tw = t0 + np.linspace(0, T, 300)
    hours = lambda t: (t - t0) / 3600.0                                      # noqa: E731
    assert ts.min() < t0 - 900 and ts.max() > t0 + T + 900, "the window leaves the CATS2008 prediction"
    rmax = np.max(np.abs(rate(tw)))
    amax = np.nanpercentile(np.abs(np.concatenate([s["A"][np.isfinite(s["A"])] for s in secs])), 98)
    vlim = np.ceil(2 * 1e3 * amax * rmax * 10) / 10 / 2 * 1.5                # mm per hour, not tight around the values
    vlim = np.round(vlim, 1)
    print("window starts %.2f h after the first pass, tide range %.2f m, peak rate %.3f m/h" % ((t0 - tp.min()) / 3600, max(rng), rmax))
    print("response |a| 98th percentile %.2f mm/m -> peak velocity %.2f mm/h; colour limits +/- %.1f mm/h" % (1e3 * amax, 1e3 * amax * rmax, vlim))

    ps.apply()
    cmap = ps.gmt_cmap("vik")
    norm = Normalize(-vlim, vlim)
    fig = plt.figure(figsize=(ps.WIDTH, 11.6))
    outer = fig.add_gridspec(2, 1, height_ratios=[1, 5.6], hspace=0.2, left=0.09, right=0.9, top=0.955, bottom=0.055)
    top = outer[0].subgridspec(1, 2, wspace=0.24)
    bot = outer[1].subgridspec(4, 1, hspace=0.3)
    axt, axr = fig.add_subplot(top[0, 0]), fig.add_subplot(top[0, 1])
    axs = [fig.add_subplot(bot[k, 0]) for k in range(4)]

    axt.plot(hours(tw), tide(tw), color=ps.INDEPENDENT, lw=ps.LW)
    axr.plot(hours(tw), rate(tw), color=ps.INDEPENDENT, lw=ps.LW)
    dots = []
    for ax, f, lab in ((axt, tide, "Tide [m]"), (axr, rate, r"Tide rate [m h$^{-1}$]")):
        ax.axhline(0, **ps.REFERENCE)
        ax.set_xlim(0, PERIOD_H)
        m = 1.25 * np.max(np.abs(f(tw)))
        ax.set_ylim(-m, m)
        ax.set_xlabel("Time [h]")
        ax.set_ylabel(lab)
        dots.append((ax.plot([], [], marker="o", ms=10, color=ps.INDEPENDENT, ls="none", zorder=6, **ps.OUTLINE)[0], f))
        ps.grid(ax)

    xlim = (min(s["x"].min() for s in secs), max(s["x"].max() for s in secs))
    overlays = []
    for ax, s in zip(axs, secs):
        ext = (s["x"][0], s["x"][-1], s["z"][-1], s["z"][0])
        ax.imshow(s["grey"], extent=ext, aspect="auto", cmap="gray", vmin=0, vmax=1, interpolation="bilinear", zorder=1)
        ov = ax.imshow(np.zeros(s["A"].shape + (4,)), extent=ext, aspect="auto", interpolation="bilinear", zorder=2)
        overlays.append(ov)
        ax.plot([s["x"][0], s["x"][-1]], [60, 60], zorder=3, **ps.REFERENCE)
        ax.plot([0, 0], [0, Z_MAX], zorder=3, **ps.REFERENCE)
        ax.set_xlim(xlim)
        ax.set_ylim(Z_MAX, 0)
        ax.set_ylabel("Depth [m]")
        a, b = (s["x"][-1], s["x"][0]) if s["start_right"] else (s["x"][0], s["x"][-1])
        tr = ax.get_xaxis_transform()
        ax.plot([a], [1.06], transform=tr, clip_on=False, zorder=8, **ps.LINE_START)
        ax.plot([b], [1.06], transform=tr, clip_on=False, zorder=8, **ps.LINE_END)
        if ax is not axs[-1]:
            ax.tick_params(labelbottom=False)
    axs[-1].set_xlabel(gl.AXIS_LABEL)
    for ax, l in zip([axt, axr], "ab"):
        ps.letter_above(ax, l)
    for ax, l in zip(axs, "cdef"):
        ps.letter_above(ax, l, dx=-0.42)
    p0, p1 = axs[-1].get_position(), axs[0].get_position()
    cax = fig.add_axes([p0.x1 + 0.014, p0.y0 + 0.08 * (p1.y1 - p0.y0), 0.014, 0.84 * (p1.y1 - p0.y0)])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax)
    cb.set_label(r"Upward velocity relative to the 60 m layer [mm h$^{-1}$]", rotation=90, fontsize=17, labelpad=10)
    cb.ax.tick_params(labelsize=12)

    def draw(t):
        r = rate(t)
        for ov, s in zip(overlays, secs):
            w = -1e3 * s["A"] * r                                   # mm per hour, upward
            rgba = cmap(norm(np.nan_to_num(w)))
            rgba[..., 3] = np.where(np.isfinite(w), np.clip(np.abs(w) / (0.5 * vlim), 0, 1) ** 0.7 * 0.85 * s["Q"], 0.0)
            ov.set_data(rgba)
        for d, f in dots:
            d.set_data([hours(t)], [f(t)])

    k_still = int(np.argmax(rate(tf)))
    draw(tf[k_still])
    print(ps.save_checked(fig, os.path.join(FIGS, "tidal_velocity_still")))
    if still_only:
        return
    out = os.path.join(FIGS, "EAGER_2022_tidal_velocity_movie.mp4")
    wpx, hpx = (int(round(v * 120 / 2) * 2) for v in fig.get_size_inches())
    fig.set_dpi(120)
    cmd = ["ffmpeg", "-y", "-loglevel", "error", "-f", "rawvideo", "-pix_fmt", "rgba", "-s", "%dx%d" % (wpx, hpx),
           "-r", str(FPS), "-i", "-", "-c:v", "libx264", "-crf", "18", "-pix_fmt", "yuv420p", "-threads", "1",
           "-fflags", "+bitexact", "-flags:v", "+bitexact", "-map_metadata", "-1", out]
    ff = subprocess.Popen(cmd, stdin=subprocess.PIPE)
    for t in tf:
        draw(t)
        fig.canvas.draw()
        buf = np.asarray(fig.canvas.buffer_rgba())
        assert buf.shape[:2] == (hpx, wpx), buf.shape
        ff.stdin.write(buf.tobytes())
    ff.stdin.close()
    assert ff.wait() == 0
    print(out)


if __name__ == "__main__":
    main(still_only="--still" in sys.argv[1:])
