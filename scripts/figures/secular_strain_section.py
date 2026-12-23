"""The secular vertical strain rate of the four 2022 lines in section: distance from the grounding line against depth.

At each depth and in running windows of 5 blocks (625 m) along the line,
the steady rate v of the layer relative to the reference near the surface
(5 m) is the one at which all pairs add coherently, fitted jointly with the
tidal response as in +vdef/tidalStack.m (the two-regressor scan, then a
climb to the continuous maximum); nothing is unwrapped. The strain rate is
the slope of v with depth in a running window of SPAN metres, so it does not
depend on the reference. Positive is vertical extension.

Its sigma is the delete-one-pass jackknife of that slope; the run prints each
line's median, and secular_strain_confidence shows the size of the strain rate
over it, cell by cell. Neighbouring cells share data over 625 m and SPAN.

One panel per line, GL1 to GL4, each over its own whole length, seaward to the
right: the strain rate colours the line's radargram (figs/radargrams_nozc.mat,
its loss of power with depth taken out), whose echoes darken it. The dots at
the upper corners are the line's two ends in its colour on the survey map.
Windows are cut short at the line's ends. The radargram alone shows within SPAN/2 of the first depth or of BASE_GAP above the base. Seaward of
1 km the bands of either sign repeat in the radar's other channels (r 0.5-0.9);
cell by cell they do not repeat from line to line (r < 0.4), but averaged along
the lines their variation with depth does (secular_strain_profiles.py). They
are not receiver noise, and not established as deformation of the ice. The input is
figs/fine_igrams.mat (scripts/diagnostics/export_fine_igrams.m). The run
prints how far its rate lies from the saved stack's (tidal_stack_nozc_ref60),
the section beside GA04 against the ApRES, and the rate steady flow requires
of the measured change in thickness along the line.

Writes figs/secular_strain_section.{png,pdf,npz} and secular_strain_confidence.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/secular_strain_section.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.cm import ScalarMappable
from matplotlib.colors import BoundaryNorm, ListedColormap
from matplotlib.lines import Line2D
from scipy.io import loadmat

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), "diagnostics")]
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402
from line_profiles import radargram  # noqa: E402
from tidal_strain_rates import apres, Z_APRES  # noqa: E402

WIN = 4                    # a window reaches this many 125 m blocks, end to end
SPAN = 80.0                # depth window of the slope [m]
BASE_GAP = 30.0            # nothing closer to the ice base than this [m]
MIN_PAIRS = 8
VLIM, STEP = 60, 10        # colour limits and bands [1e-3 /yr]
AGRID = np.arange(-25, 25.1, 0.5) * 1e-3      # trial tidal responses [m per m]
VGRID = np.arange(-60, 60.1, 1.0) * 1e-3      # trial rates [m per day]
Z_MAX = 315.0              # depth of the panels [m]
GAIN, DARK = 20.0, 0.4     # radargram: half window of the depth gain [m], lightness of its strongest echo
GROUND = dict(ls="--", color="k", lw=1.6, zorder=6)
ICE_SPEED = 0.185 * 365.25  # along the lines [m/yr], measured by the radar on GL1 and GL3 (site_comparison.py)
SITE, SITE_KM = "GA04", -0.24


def rate(Z, dtide, dt, kz):
    """The steady rate [m/day] at which the weighted pair phasors Z add coherently, the tidal response free."""
    F = np.abs(np.exp(-1j * kz * np.outer(VGRID, dt)) @ (Z[:, None] * np.exp(-1j * kz * np.outer(dtide, AGRID))))
    i, j = np.unravel_index(F.argmax(), F.shape)
    th, A, m = np.array([AGRID[j], VGRID[i]]), kz * np.c_[dtide, dt], np.abs(Z)
    A1, f = np.c_[np.ones(len(Z)), A], F[i, j]
    for _ in range(50):
        r = Z * np.exp(-1j * A @ th)
        r = np.angle(r * np.conj(r.sum()))
        w = m * np.maximum(np.cos(r), 0.05)
        d, s = np.linalg.solve(A1.T @ (w[:, None] * A1), A1.T @ (m * np.sin(r)))[1:], 1.0
        while s > 1e-4 and np.abs((Z * np.exp(-1j * A @ (th + s * d))).sum()) < f:
            s /= 2
        if s <= 1e-4:
            break
        th = th + s * d
        f = np.abs((Z * np.exp(-1j * A @ th)).sum())
        if np.abs(s * d).max() < 1e-9:
            break
    return th[1]


def rates(L, wins, ref):
    """Rates [mm/day], depth x window x (all passes, then each pass left out), with each window's position and base."""
    I, W = (np.nan_to_num(getattr(L, k + ref)) for k in "IW")
    pr, z = np.asarray(L.pairs, int) - 1, np.asarray(L.z, float)
    dtide, dt = L.tide[pr[:, 1]] - L.tide[pr[:, 0]], (L.tmid[pr[:, 1]] - L.tmid[pr[:, 0]]) / 86400
    keep = [np.ones(len(pr), bool)] + [(pr != p).all(1) for p in np.unique(pr)]
    d, v = gl.distance(str(L.name)[-3:], L.lat, L.lon), np.full((len(z), len(wins), len(keep)), np.nan)
    base = np.array([np.nanmean(L.base[s]) for s in wins])
    for c, s in enumerate(wins):
        Y = (I[:, s] * W[:, s]).sum(1)
        for k in np.where(z <= base[c] - BASE_GAP)[0]:
            for q, use in enumerate(keep):
                g = use & (np.abs(Y[k]) > 0)
                if g.sum() >= MIN_PAIRS:
                    v[k, c, q] = 1e3 * rate(Y[k, g], dtide[g], dt[g], L.kz[k])
    return np.array([d[s].mean() for s in wins]), base, v


def strain_rate(z, v):
    """Slope of v with depth in a running SPAN window [1e-3 /yr] and its jackknife sigma. Whole windows only."""
    e = np.full(v.shape, np.nan)
    for k, zc in enumerate(z):
        m = np.abs(z - zc) <= SPAN / 2 + 1
        if zc - SPAN / 2 < z[0] - 2.5 or zc + SPAN / 2 > z[-1] + 2.5:
            continue
        x = z[m] - z[m].mean()
        e[k] = np.tensordot(x, v[m], (0, 0)) / (x ** 2).sum() * 365.25
    j = e[:, :, 1:]
    n = np.isfinite(j).sum(2)
    with np.errstate(invalid="ignore", divide="ignore"):
        sd = np.sqrt((n - 1) / n * ((j - j.mean(2, keepdims=True)) ** 2).sum(2))
    return e[:, :, 0], sd


def check_stack(L):
    """Median |difference| from the saved stack's rate [mm/day], on the stack's own blocks and 60 m reference."""
    S = np.atleast_1d(loadmat(os.path.join(gl.FIGS, "tidal_stack_nozc_ref60.mat"), squeeze_me=True, struct_as_record=False)["OUT"])
    o = next(q for q in S if str(q.name) == str(L.name))
    _, _, v = rates(L, [slice(WIN * b, WIN * (b + 1)) for b in range(len(o.x_sea))], "60")
    iz = [np.argmin(np.abs(L.z - q)) for q in o.zsel]
    return np.nanmedian(np.abs(v[iz, :, 0] - 1e3 * o.v_t)[np.asarray(o.zsel) >= 70])


def shade(G):
    """The radargram as a lightness, 1 (weak) to DARK (strong), its smooth loss of power with depth taken out."""
    img = np.where(np.isfinite(G["img"]), G["img"], np.nan)
    ok = np.isfinite(img).any(1)
    p = np.full(len(img), np.nan)
    p[ok] = np.nanmean(img[ok], 1)
    k = max(1, int(round(GAIN / np.median(np.diff(G["z"])))))
    q = np.pad(np.interp(G["z"], G["z"][ok], p[ok]), k, mode="edge")
    c = np.cumsum(np.r_[0, q])
    img = img - ((c[2 * k + 1:] - c[:-2 * k - 1]) / (2 * k + 1))[:, None]
    lo, hi = np.nanpercentile(img[G["z"] < 290], [5, 99])
    return 1 - (1 - DARK) * np.clip((np.nan_to_num(img, nan=lo) - lo) / (hi - lo), 0, 1)


def main():
    X = np.atleast_1d(loadmat(os.path.join(gl.FIGS, "fine_igrams.mat"), squeeze_me=True, struct_as_record=False)["X"])
    R, (av, asd) = {}, apres()[2]
    for L in X:
        n, z = str(L.name)[-3:], np.asarray(L.z, float)
        _, base, v = rates(L, [slice(max(0, b - WIN // 2), b + WIN // 2 + 1) for b in range(len(L.lat))], "5")
        x = gl.distance(n, L.lat, L.lon)
        e, sd = strain_rate(z, v)
        o = np.argsort(x)
        R[n] = dict(x=x[o], z=z, base=base[o], e=e[:, o], sd=sd[:, o])
        f = np.isfinite(e) & np.isfinite(sd)
        print("%s: rate within %.3f mm/day of the stack; median sigma %.1f, two sigma in %.0f%% of %d cells; range %+.0f..%+.0f; largest |rate| %.0f of %.0f mm/day" % (
            n, check_stack(L), np.median(sd[f]), 100 * np.mean(np.abs(e[f]) >= 2 * sd[f]), f.sum(), np.nanmin(e), np.nanmax(e), np.nanmax(np.abs(v[:, :, 0])), 1e3 * VGRID[-1]))
        c, m = np.argmin(np.abs(x - SITE_KM)), (z >= Z_APRES[0]) & (z <= Z_APRES[1])
        q = [np.polyfit(z[m & g], w[m & g], 1)[0] * 365.25 for w in v[:, c].T for g in [np.isfinite(w)] if (m & g).sum() > 6]
        print("   beside %s over %d-%d m: %+.0f +/- %.0f; ApRES %+.0f +/- %.1f" % (
            SITE, *Z_APRES, q[0], np.sqrt((len(q) - 2) / (len(q) - 1) * ((np.array(q[1:]) - np.mean(q[1:])) ** 2).sum()), 1e3 * av, 1e3 * asd))
        h = []
        for a, b in ((-0.5, 0), (0, 0.5), (0.5, 1), (1, 4.5)):
            m = (x >= a) & (x <= b) & np.isfinite(base)
            h.append("%+.1f to %+.1f km %+.0f" % (a, b, ICE_SPEED * np.polyfit(x[m], base[m], 1)[0] / base[m].mean()))
        print("   steady flow through the measured thickness, no melt or accumulation: " + ", ".join(h))
        for lab, a, b in (("grounding line +/- 0.5 km", -0.6, 0.5), ("1-4.5 km", 1.0, 4.5)):
            c = (x >= a) & (x < b)
            print("   %-26s" % lab + "  ".join("%d-%d m %+.0f (sigma %.0f)" % (p, q, np.nanmedian(e[(z >= p) & (z < q)][:, c]), np.nanmedian(sd[(z >= p) & (z < q)][:, c]))
                                               for p, q in ((50, 100), (100, 150), (150, 200))))
    np.savez(os.path.join(gl.FIGS, "secular_strain_section.npz"), **{n + "_" + k: a for n, r in R.items() for k, a in r.items()})
    draw(R)
    draw(R, ratio=True)


def draw(R, ratio=False):
    """The strain rate over the radargrams or, with ratio, its size over its standard error, without them."""
    ps.apply()
    lev = np.arange(0, 6) if ratio else np.arange(-VLIM, VLIM + 1, STEP)
    cmap = ListedColormap(plt.get_cmap("Purples")(np.linspace(0.22, 1, len(lev) - 1))) if ratio else ps.gmt_cmap("vik", len(lev) - 1)
    norm = BoundaryNorm(lev, cmap.N)
    fig, axs = plt.subplots(4, 1, figsize=(ps.WIDTH, 12.4))
    fig.subplots_adjust(left=0.08, right=0.89, top=0.915, bottom=0.06, hspace=0.3)
    for ax, (n, r), l in zip(axs, sorted(R.items()), "abcd"):
        G = radargram(n)
        k = G["z"] <= Z_MAX
        x, z, g = G["x"], G["z"][k], np.ones((k.sum(), len(G["x"]))) if ratio else shade(G)[k]
        v = np.abs(r["e"]) / r["sd"] if ratio else r["e"]
        # every radargram pixel takes the colour of its strain cell, darkened by the echo; white where no strain is given
        col = np.ones(v.shape + (3,))
        ok = np.isfinite(v)
        col[ok] = cmap(np.clip(norm(v[ok]), 0, cmap.N - 1))[:, :3]
        iz, ix = (np.abs(a[:, None] - b[None, :]).argmin(1) for a, b in ((z, r["z"]), (x, r["x"])))
        rgb = col[iz][:, ix]
        rgb[(z < r["z"][0]) | (z > r["z"][-1])] = 1
        ax.pcolormesh(x, z, rgb * g[:, :, None], shading="nearest", rasterized=True, zorder=2)
        o = np.isfinite(r["base"])
        ax.plot(x, np.interp(x, r["x"][o], r["base"][o]), color=ps.BLACK, lw=ps.LW, zorder=5)
        ax.axvline(0, **GROUND)
        ax.set_xlim(x[0], x[-1]); ax.set_ylim(Z_MAX, 0)
        ax.set_ylabel("Depth [m]"); ax.tick_params(axis="y", pad=9)
        ps.letter_above(ax, l, dx=-0.42)
        for q, m in ((G["start"], dict(ps.LINE_START, mec=ps.LINE_COLOR[n], mew=2.2)), (G["end"], dict(ps.LINE_END, mfc=ps.LINE_COLOR[n], mec=ps.LINE_COLOR[n]))):
            ax.plot([round((q - x[0]) / (x[-1] - x[0]))], [1], transform=ax.transAxes, clip_on=False, zorder=8, **dict(m, ms=12))
    axs[-1].set_xlabel(gl.AXIS_LABEL)
    fig.canvas.draw()
    p0, p1 = axs[-1].get_position(), axs[0].get_position()
    cax = fig.add_axes([p0.x1 + 0.02, p0.y0 + 0.08 * (p1.y1 - p0.y0), 0.014, 0.84 * (p1.y1 - p0.y0)])
    cb = fig.colorbar(ScalarMappable(norm=norm, cmap=cmap), cax=cax, extend="max" if ratio else "both", ticks=lev if ratio else lev[::2])
    cb.set_label("Strain rate / standard error" if ratio else r"Secular vertical strain rate [$10^{-3}$ yr$^{-1}$]", rotation=90, fontsize=17, labelpad=8)
    cb.ax.tick_params(labelsize=12)
    h = [Line2D([], [], color=ps.BLACK, lw=ps.LW, label="Ice base"), Line2D([], [], label="Grounding line", **GROUND),
         Line2D([], [], label="Line start", **ps.LINE_START), Line2D([], [], label="Line end", **ps.LINE_END)]
    h += [Line2D([], [], label="Line " + n, **dict(ps.LINE_END, mfc=ps.LINE_COLOR[n], mec=ps.LINE_COLOR[n])) for n in sorted(R)]
    ps.key(fig, h, ncol=4, columnspacing=1.6, handlelength=1.8)
    print(ps.save_checked(fig, os.path.join(gl.FIGS, "secular_strain_confidence" if ratio else "secular_strain_section")))
    plt.close(fig)


if __name__ == "__main__":
    if "--draw" in sys.argv[1:]:                 # redraw from the saved sections
        N = np.load(os.path.join(gl.FIGS, "secular_strain_section.npz"))
        S = {n: {k[4:]: N[k] for k in N.files if k.startswith(n)} for n in sorted({k[:3] for k in N.files})}
        draw(S)
        draw(S, ratio=True)
    else:
        main()
