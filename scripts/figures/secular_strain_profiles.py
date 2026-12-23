"""The secular vertical strain rate against depth, averaged along the four 2022 lines, in the grounding zone and seaward.

The sections of secular_strain_section.py averaged along each line, over (a)
the grounding zone, NEAR, and (b) the floating ice seaward, FAR. The band is
one standard error, the delete-one-pass jackknife of the average itself, for
each line; the black line is the mean of the four. (a) also has the ApRES at
GA04, whose steady rate at each depth is fitted jointly with the tide and
whose slope with depth is taken in the same running window (its formal error,
0.1-0.3e-3 /yr, is narrower than the curve).

The run prints how well the lines' profiles agree with each other (mean of
their correlations) and how often profiles shifted and flipped in depth at
random agree as well.

Writes figs/secular_strain_profiles.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/secular_strain_profiles.py
"""
import os

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from scipy.io import loadmat

import secular_strain_section as sec
import grounding_line as gl
import paperstyle as ps
import apres_tidal_phase as ap
import site_comparison as sc

NEAR, FAR = (-0.4, 0.5), (1.0, 4.2)
MIN_COVER = 0.6            # a depth needs a value in this share of the blocks averaged


def slopes(z, v):
    """Slope of v (depth x ...) in the running SPAN window [1e-3 /yr]."""
    e = np.full(v.shape, np.nan)
    for k, zc in enumerate(z):
        m = np.abs(z - zc) <= sec.SPAN / 2 + 1
        if zc - sec.SPAN / 2 < z[0] - 2.5 or zc + sec.SPAN / 2 > z[-1] + 2.5:
            continue
        x = z[m] - z[m].mean()
        e[k] = np.tensordot(x, v[m], (0, 0)) / (x ** 2).sum() * 365.25
    return e


def along_mean(e, x, span):
    """Mean over the blocks in span, depth x (all passes, each pass left out), and the jackknife error."""
    q = e[:, (x >= span[0]) & (x <= span[1])]
    ok = np.isfinite(q)
    m = np.where(ok, q, 0).sum(1) / np.maximum(ok.sum(1), 1)
    m[ok.mean(1) < MIN_COVER] = np.nan
    j = m[:, 1:]
    n = j.shape[1]
    return m[:, 0], np.sqrt((n - 1) / n * ((j - j.mean(1, keepdims=True)) ** 2).sum(1))


def apres_profile():
    """Depth and secular strain rate [1e-3 /yr] of GA04, with the 12 h block jackknife error."""
    _, T, H, z = sc.apres_chain()
    tt, h = ap.tide_series("GA04")
    X = np.c_[np.ones(len(T)), np.interp(T, tt, h), (T - T[0]) / 86400]
    bl = np.floor((T - T[0]) / 43200).astype(int)
    keep = [np.ones(len(T), bool)] + [bl != b for b in np.unique(bl)]
    v = np.array([1e3 * np.linalg.lstsq(X[k], H[k], rcond=None)[0][2] for k in keep]).T
    zi = np.arange(np.ceil(z.min() / 5) * 5, z.max(), 5.0)
    e = np.full((len(zi), v.shape[1]), np.nan)
    for k, zc in enumerate(zi):
        m = np.abs(z - zc) <= sec.SPAN / 2
        if zc - sec.SPAN / 2 >= z.min() and zc + sec.SPAN / 2 <= z.max() and m.sum() > 5:
            e[k] = np.polyfit(z[m], v[m], 1)[0] * 365.25
    j, n = e[:, 1:], v.shape[1] - 1
    return zi, e[:, 0], np.sqrt((n - 1) / n * ((j - j.mean(1, keepdims=True)) ** 2).sum(1))


def agreement(P):
    """Mean pairwise correlation of the profiles, and the share of random depth shifts and flips that reach it."""
    F = P[:, np.isfinite(P).all(0)]

    def mean_r(F):
        return np.corrcoef(F)[np.triu_indices(len(F), 1)].mean()
    rng, r = np.random.default_rng(1), mean_r(F)
    null = [mean_r(np.array([np.roll(f[::rng.choice([1, -1])], rng.integers(F.shape[1])) for f in F])) for _ in range(5000)]
    return r, np.mean(np.array(null) >= r)


def main():
    X = np.atleast_1d(loadmat(os.path.join(gl.FIGS, "fine_igrams.mat"), squeeze_me=True, struct_as_record=False)["X"])
    out = {NEAR: {}, FAR: {}}
    for L in X:
        n, z = str(L.name)[-3:], np.asarray(L.z, float)
        _, _, v = sec.rates(L, [slice(max(0, b - sec.WIN // 2), b + sec.WIN // 2 + 1) for b in range(len(L.lat))], "5")
        e, x = slopes(z, v), gl.distance(n, L.lat, L.lon)
        for s in out:
            out[s][n] = along_mean(e, x, s)
    za, a, sa = apres_profile()
    ps.apply()
    fig, axs = plt.subplots(1, 2, figsize=(ps.WIDTH * 0.72, 6.4), sharey=True)
    fig.subplots_adjust(left=0.1, right=0.985, top=0.83, bottom=0.12, wspace=0.12)
    for ax, s, l in zip(axs, out, "ab"):
        ax.axvline(0, **ps.REFERENCE)
        P = np.array([out[s][n][0] for n in sorted(out[s])])
        for n in sorted(out[s]):
            m, sd = out[s][n]
            ax.fill_betweenx(z, m - sd, m + sd, color=ps.LINE_COLOR[n], alpha=0.15, lw=0)
            ax.plot(m, z, color=ps.LINE_COLOR[n], lw=ps.LW, marker=ps.LINE_MARKER[n], ms=6, markevery=3, **ps.OUTLINE)
        mean = np.where(np.isfinite(P).all(0), P.sum(0), np.nan) / len(P)
        ax.plot(mean, z, color=ps.FIT, lw=3.0, zorder=5)
        r, p = agreement(P)
        print("%.1f to %.1f km: mean correlation between lines %.2f, by chance %.3f" % (*s, r, p))
        for q in range(8, len(z), 3):
            if np.isfinite(P[:, q]).any():
                print("   %3.0f m  mean %+5.1f  " % (z[q], mean[q]) + "  ".join("%s %+5.1f +/- %4.1f" % (n, out[s][n][0][q], out[s][n][1][q]) for n in sorted(out[s])))
        ax.set_xlabel(r"Strain rate [$10^{-3}$ yr$^{-1}$]")
        ps.grid(ax); ps.letter_above(ax, l, dx=0.1)
    axs[0].plot(a, za, color="k", lw=2.4, ls=(0, (3, 1.4)), zorder=6)
    print("ApRES: " + "  ".join("%.0f m %+.1f +/- %.1f" % q for q in zip(za[::3], a[::3], sa[::3]) if np.isfinite(q[1])))
    axs[0].set_ylim(225, 40)
    axs[0].set_xlim(-10, 60); axs[1].set_xlim(-25, 25)
    axs[0].set_ylabel("Depth [m]")
    h = [Line2D([], [], color=ps.LINE_COLOR[n], marker=ps.LINE_MARKER[n], lw=ps.LW, ms=7, label="Line " + n, **ps.OUTLINE) for n in sorted(out[NEAR])]
    h += [Line2D([], [], color=ps.FIT, lw=3.0, label="Mean of the lines"), Line2D([], [], color="k", lw=2.4, ls=(0, (3, 1.4)), label="ApRES at GA04")]
    ps.key(fig, h, ncol=3)
    print(ps.save_checked(fig, os.path.join(gl.FIGS, "secular_strain_profiles")))


if __name__ == "__main__":
    main()
