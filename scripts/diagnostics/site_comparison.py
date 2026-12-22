"""Why the profiling radar and the ApRES differ in tidal strain at GA04: sampling, frame, instrument, location.

Every number is the vertical strain at 130 m depth and its gradient, over 70-200 m, from one quadratic model:
tidal strain per metre of tide [1e-5] and secular strain per day [1e-5].

  sampling    the ApRES record read only at the profiling radar's pass times and fitted like the radar;
  frame       the radar's pairs compared at fixed GPS positions (fine_igrams.mat) and with every pass moved
              onto the ice (fine_igrams_ice.mat), using the offsets the radar itself measures between passes
              (along_lag.mat), which also give the ice velocity and its tidal part;
  instrument  the radar's tidal strain 3-4 km seaward, where flexure is over: a bias of the whole radar shows there;
  location    the radar in 250 m windows along the grounding zone, their scatter beyond the errors, and the second
              ApRES (GA05, 149 m from GA04) over the same interval.

The radar fit unwraps nothing: for each pair the coherent sum over depth of the interferogram against the model
phase, maximised over the four parameters, so an offset common to all depths drops out; errors are a
delete-one-pass jackknife. Nothing here feeds a figure of the paper.

    python site_comparison.py            the comparison
    python site_comparison.py --shifts   write figs/along_shift.mat for export_fine_igrams (opts.along_shift)
Run with the figure env; inputs from export_fine_igrams.m, along_track_lag.m, export_apres_pairs.py.
"""
import os
import sys

import numpy as np
from scipy.io import loadmat, savemat
from scipy.optimize import minimize

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), "figures")]
import apres_tidal_phase as ap  # noqa: E402
import grounding_line as gl  # noqa: E402

UNIT = np.array([1e-5, 1e-7, 1e-5, 1e-7])
SITE_KM = -0.24                      # GA04 from the grounding line, along GL1 and GL2
ZC, ZLO, ZHI = 130.0, 70.0, 200.0


def load(name, var):
    return np.atleast_1d(loadmat(os.path.join(gl.FIGS, name), squeeze_me=True, struct_as_record=False)[var])


def jackknife(J):
    n = len(J)
    return np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0))


def regress(t, tide, y):
    X = np.c_[np.ones(len(t)), tide, (t - t[0]) / 86400]
    f = lambda k: np.linalg.lstsq(X[k], y[k], rcond=None)[0]                  # noqa: E731
    a = np.arange(len(t))
    p = f(a)
    return p, jackknife(np.array([f(np.delete(a, i)) for i in a])), (y - X @ p).std()


def network(pairs, obs):
    """Per-pass values (zero mean) from pair differences, robust to a few bad pairs."""
    ps_ = np.unique(pairs)
    G = np.zeros((len(pairs), len(ps_)))
    G[np.arange(len(pairs)), np.searchsorted(ps_, pairs[:, 0])] = -1
    G[np.arange(len(pairs)), np.searchsorted(ps_, pairs[:, 1])] = 1
    w = np.ones(len(obs))
    for _ in range(20):
        e = np.linalg.lstsq(np.vstack([G * w[:, None], np.ones(len(ps_))]), np.r_[obs * w, 0], rcond=None)[0]
        w = 1 / np.sqrt(np.maximum(np.abs(obs - G @ e), 0.02))
    return ps_, e


def setup(L, sel, ref):
    I, W = getattr(L, "I" + ref)[:, sel].astype(complex), getattr(L, "W" + ref)[:, sel].astype(float)
    m = (L.z >= ZLO) & (L.z <= min(ZHI, np.median(L.base[sel]) - 30))
    Y, w = (I * W).sum(1)[m] / np.maximum((np.abs(I) * W).sum(1)[m], 1e-12), W.sum(1)[m]
    z, pr = np.asarray(L.z, float)[m] - ZC, np.asarray(L.pairs) - 1
    return dict(Y=Y * w / w.max(), n=w.sum(0) / w.max(), pr=pr, B=np.asarray(L.kz, float)[m][:, None] * np.c_[z, z ** 2 / 2],
                dT=L.tide[pr[:, 1]] - L.tide[pr[:, 0]], dt=(L.tmid[pr[:, 1]] - L.tmid[pr[:, 0]]) / 86400)


def cost(p, S, use):
    q = np.asarray(p) * UNIT
    ph = S["B"] @ (np.outer(q[:2], S["dT"][use]) + np.outer(q[2:], S["dt"][use]))
    return -(np.abs((S["Y"][:, use] * np.exp(-1j * ph)).sum(0)) / np.maximum(S["n"][use], 1e-9)).mean()


def solve(S, use, p0=None):
    if p0 is None:
        g = [(a, -4, v, c) for v in np.arange(-6, 21, 2.0) for a in (-6, -3, 0, 3, 6) for c in (-20, 0, 20)]
        starts = sorted(g, key=lambda p: cost(p, S, use))[:6]
    else:
        starts = [p0]
    step = np.vstack([np.zeros(4), np.diag([2, 8, 2, 8.0])])
    r = [minimize(cost, s, args=(S, use), method="Nelder-Mead",
                  options=dict(xatol=1e-3, fatol=1e-8, maxiter=3000, initial_simplex=np.asarray(s) + step)) for s in starts]
    return min(r, key=lambda q: q.fun).x


def radar(L, centre, half, ref):
    """(tidal strain, gradient, secular strain, gradient) and errors for the blocks within half km of centre."""
    d = gl.distance(str(L.name)[-3:], L.lat, L.lon)
    S = setup(L, np.where(np.abs(d - centre) <= half)[0], ref)
    every = np.ones(len(S["pr"]), bool)
    p = solve(S, every)
    return p, jackknife(np.array([solve(S, (S["pr"] != k).all(1), p) for k in np.unique(S["pr"])]))


def apres_chain():
    """Cumulative column change of GA04 [m]: its half-hour pairs are consecutive and share bursts."""
    A = load("apres_pairs.mat", "A")[0]
    G = A.GA04
    o = np.argsort(G.t1)
    o = o[np.asarray(G.dt, float)[o] <= ap.MAX_DT]
    assert np.all(np.abs(G.t1[o][1:] - G.t2[o][:-1]) < 60), "GA04's pairs are not consecutive"
    return A, np.r_[G.t1[o][0], G.t2[o]], np.vstack([np.zeros(len(G.z)), np.cumsum(np.asarray(G.DH, float)[o], 0)]), np.asarray(G.z, float)


def strain(z, D):
    m = (z >= ZLO) & (z <= ZHI)
    return np.polyfit(z[m] - ZC, np.atleast_2d(D)[:, m].T, 2)[1] * 1e5


def lags():
    for q in load("along_lag.mat", "Q"):
        ps_, e = network(np.asarray(q.pairs) - 1, np.nanmedian(q.lag[:, :, 0], 0))
        yield q, ps_, e


def write_shifts():
    rows = []
    for q, ps_, e in lags():
        s = np.zeros(len(q.tmid)); s[ps_] = e
        rows.append((str(q.name), s))
    a = np.empty(len(rows), dtype=[("name", object), ("shift", object)])
    for k, r in enumerate(rows):
        a[k] = r
    savemat(os.path.join(gl.FIGS, "along_shift.mat"), {"SH": a})


def pool(v):
    """Mean of (value, error) rows with their scatter beyond the errors (DerSimonian-Laird)."""
    v = np.array(v, float)
    w = 1 / v[:, 1] ** 2
    m = (w * v[:, 0]).sum() / w.sum()
    q = (w * (v[:, 0] - m) ** 2).sum()
    t2 = max(0.0, (q - len(v) + 1) / (w.sum() - (w ** 2).sum() / w.sum()))
    w = 1 / (v[:, 1] ** 2 + t2)
    return (w * v[:, 0]).sum() / w.sum(), w.sum() ** -0.5, np.sqrt(t2)


def main():
    A, T, H, z = apres_chain()
    y = strain(z, H)
    tt, h = ap.tide_series("GA04")
    gps, ice = load("fine_igrams.mat", "X"), load("fine_igrams_ice.mat", "X")
    print("SAMPLING: ApRES strain at the radar's pass times (full record +0.8 per m, +4.5 per day)")
    for L in gps:
        t = np.asarray(L.tmid, float)[np.unique(np.asarray(L.pairs)) - 1]
        t = t[(t >= T[0]) & (t <= T[-1])]
        p, sd, _ = regress(t, np.interp(t, tt, h), np.interp(t, T, y))
        print("  %s, %d passes: tidal %+.2f +/- %.2f, secular %+.2f +/- %.2f" % (L.name[-3:], len(t), p[1], sd[1], p[2], sd[2]))
    print("FRAME: along-track offsets the radar measures between passes (positive landward), 20-60 m depth")
    for (q, ps_, e), L in zip(lags(), gps):
        p, sd, r = regress(q.tmid[ps_], L.tide[ps_], e)
        print("  %s: %+.3f +/- %.3f m/day, %+.3f +/- %.3f m per m of tide, residual %.2f m" % (q.name[-3:], p[2], sd[2], p[1], sd[1], r))
    for lab, X in (("GPS frame", gps), ("ice frame", ice)):
        v = []
        for L in X:
            p, sd = radar(L, SITE_KM, 0.31, "5")
            v.append((p[0], sd[0]))
            print("  %s %s, 625 m at GA04: tidal %+.2f +/- %.2f, secular %+.2f +/- %.2f" % (lab, L.name[-3:], p[0], sd[0], p[2], sd[2]))
        print("    four lines pooled: %+.2f +/- %.2f, scatter %.2f" % pool(v))
    v = [tuple(q[0] for q in radar(L, c, 0.25, "60")) for L in ice for c in (3.0, 3.5, 4.0)]
    print("INSTRUMENT: tidal strain 3-4 km seaward %+.2f +/- %.2f (scatter %.2f)" % pool(v))
    print("LOCATION: 250 m windows, tidal | secular")
    near, sec = [], []
    for L in ice:
        o = []
        for c in (-0.40, -0.15, 0.10, 0.35, 0.60):
            p, sd = radar(L, c, 0.126, "5")
            near.append((p[0], sd[0])); sec.append((p[2], sd[2]))
            o.append("%+.2f km %+.1f(%.1f) | %+.1f(%.1f)" % (c, p[0], sd[0], p[2], sd[2]))
        print("  %s  %s" % (L.name[-3:], "   ".join(o)))
    m, e, s = pool(near)
    print("  tidal strain over the grounding zone: mean %+.2f +/- %.2f, place-to-place scatter %.2f; GA04 (+0.80) is %.1f of (scatter + error) from the mean" % (
        m, e, s, (0.80 - m) / np.sqrt(s ** 2 + e ** 2 + 0.11 ** 2)))
    G5 = A.GA05
    k = int(np.argmax(G5.dt))
    D4 = np.array([np.interp(G5.t2[k], T, H[:, j]) - np.interp(G5.t1[k], T, H[:, j]) for j in range(len(z))])
    print("  ApRES over the same %.1f days: GA05 %+.2f, GA04 %+.2f per day, %.0f m apart" % (
        G5.dt[k], strain(np.asarray(G5.z, float), G5.DH[k])[0] / G5.dt[k], strain(z, D4)[0] / G5.dt[k], np.hypot(G5.x - A.GA04.x, G5.y - A.GA04.y)))


if __name__ == "__main__":
    write_shifts() if "--shifts" in sys.argv[1:] else main()
