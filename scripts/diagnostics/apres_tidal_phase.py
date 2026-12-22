#!/usr/bin/env python3
"""Does the englacial strain at the ApRES sites lag the tide? A probe of anelasticity from forced bending.

The ApRES at a site repeats a burst every half hour for days, so unlike the
sled radar (a dozen passes, tide and hour of day nearly the same regressor)
it samples the tidal cycle continuously. Each consecutive pair gives the
column change dh(z) over its interval (figs/apres_pairs.mat, from
scripts/diagnostics/export_apres_pairs.py, true depth). Per pair the
vertical strain is the weighted slope of dh on depth over Z_FIT, and the
gradient of strain with depth the curvature of a quadratic there. Each is
regressed over the pairs on

    y_k = v * dt_k + a * d(tide)_k + b * d(quadrature tide)_k

tide = CATS2008 at the site, quadrature tide = its Hilbert transform (the
tide delayed a quarter cycle at every frequency), differences over the
pair. A response a0 * tide(t - lag) has b/a = tan(delta), delta the loss
angle, lag = delta / omega: elastic b = 0; a Maxwell dashpot of relaxation
time tau gives tan(delta) = 1 / (omega * tau).

With --bands the tide is split into its diurnal (0.7-1.3 cycles per day)
and semidiurnal (1.6-2.4) parts, each with its own quadrature, so the loss
angle is estimated at two frequencies: Andrade creep makes it fall slowly
with frequency (omega^-alpha, alpha about a third), a Maxwell element as
1/omega (half at the semidiurnal period). The record is under a week, so
the two main diurnal constituents are not separated, and a daily
non-tidal process at the site lands in the diurnal band.

Errors: delete-one-block jackknife over contiguous 12 h blocks (successive
pairs share a burst, so their errors are correlated).

Run from the repo root:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/diagnostics/apres_tidal_phase.py [--bands]
"""
import csv
import os
import sys

import numpy as np
from scipy.io import loadmat
from scipy.signal import hilbert, butter, sosfiltfilt

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))
TIDE_CSV = os.path.join(HERE, "cats2008_apres_sites.csv")
Z_FIT = (60.0, 200.0)      # m true depth: below the firn step, above the basal echo
MAX_DT = 0.1               # days: consecutive bursts only
BLOCK_H = 12.0
BANDS = {"diurnal": (0.7, 1.3), "semidiurnal": (1.6, 2.4)}      # cycles per day
PERIOD_H = {"all": 24.84, "diurnal": 24.84, "semidiurnal": 12.42}


def tide_series(site):
    rows = [l for l in open(TIDE_CSV) if not l.startswith("#")]
    rec = list(csv.DictReader(rows))
    t = (np.array([float(r["datenum"]) for r in rec]) - 719529.0) * 86400.0
    h = np.array([float(r[site]) for r in rec])
    return t, h - h.mean()


def regressors(site, bands):
    """name -> (in-phase, quadrature) callables of UTC seconds."""
    t, h = tide_series(site)
    fs = 86400.0 / np.median(np.diff(t))           # samples per day
    parts = {"all": h}
    if bands:
        parts = {k: sosfiltfilt(butter(4, v, btype="band", fs=fs, output="sos"), h) for k, v in BANDS.items()}
    out = {}
    for k, p in parts.items():
        q = np.imag(hilbert(p))
        out[k] = (lambda x, p=p: np.interp(x, t, p), lambda x, q=q: np.interp(x, t, q), np.std(p) * np.sqrt(2))
    return out


def pair_strain(z, DH, DHE):
    """Per pair: strain (slope of dh on depth) and strain gradient (curvature) over Z_FIT."""
    m = (z >= Z_FIT[0]) & (z <= Z_FIT[1])
    zz = z[m] - z[m].mean()
    s, g = np.full(len(DH), np.nan), np.full(len(DH), np.nan)
    for k in range(len(DH)):
        y, e = DH[k, m], DHE[k, m]
        ok = np.isfinite(y) & np.isfinite(e) & (e > 0)
        if ok.sum() < 8:
            continue
        w = 1 / np.maximum(e[ok], np.nanmedian(e[ok]))        # a floor: formal errors are far below the pair scatter
        s[k] = np.polyfit(zz[ok], y[ok], 1, w=w)[0]
        g[k] = 2 * np.polyfit(zz[ok], y[ok], 2, w=w)[0]
    return s, g


def fit(y, X, blocks):
    ok = np.isfinite(y) & np.all(np.isfinite(X), axis=1)
    med = np.median(y[ok]); mad = 1.48 * np.median(np.abs(y[ok] - med))
    ok &= np.abs(y - med) < 6 * mad
    p = np.linalg.lstsq(X[ok], y[ok], rcond=None)[0]
    ub = np.unique(blocks[ok])
    J = np.array([np.linalg.lstsq(X[ok & (blocks != b)], y[ok & (blocks != b)], rcond=None)[0] for b in ub])
    n = len(ub)
    return p, J, n, ok.sum(), np.std(y[ok] - X[ok] @ p)


def report(lab, a, b, Ja, Jb, n, period_h, unit, scale):
    jk = lambda v: np.sqrt((n - 1) / n * np.sum((v - v.mean()) ** 2))      # noqa: E731
    d, Jd = np.arctan2(b, a), np.arctan2(Jb, Ja)
    if a < 0:                                   # the loss angle of a negative admittance: lag of -response
        d, Jd = np.arctan2(-b, -a), np.arctan2(-Jb, -Ja)
    amp = np.hypot(a, b)
    print("    %-12s a = %+7.2f +/- %.2f, b = %+7.2f +/- %.2f %s | amplitude %.2f (%.1f sigma) | loss angle %+.2f +/- %.2f rad = lag %+.2f +/- %.2f h" % (
        lab, a * scale, jk(Ja) * scale, b * scale, jk(Jb) * scale, unit, amp * scale, amp / max(jk(np.hypot(Ja, Jb)), 1e-30),
        d, jk(Jd), d * period_h / (2 * np.pi), jk(Jd) * period_h / (2 * np.pi)))
    return d, jk(Jd)


def main(bands=False):
    A = loadmat(os.path.join(FIGS, "apres_pairs.mat"), squeeze_me=True, struct_as_record=False)["A"]
    for site in A._fieldnames:
        S = getattr(A, site)
        t1, t2, dt = (np.atleast_1d(getattr(S, k)).astype(float) for k in ("t1", "t2", "dt"))
        if t1.size < 50:
            print("%s: %d pairs, skipped" % (site, t1.size))
            continue
        z, DH, DHE = np.asarray(S.z, float), np.atleast_2d(S.DH), np.atleast_2d(S.DHE)
        use = dt <= MAX_DT
        s, g = pair_strain(z, DH, DHE)
        R = regressors(site, bands)
        cols, names = [dt], []
        for k, (fi, fq, amp) in R.items():
            cols += [fi(t2) - fi(t1), fq(t2) - fq(t1)]
            names.append(k)
        X = np.array(cols).T
        blocks = np.floor((t1 - t1.min()) / (BLOCK_H * 3600)).astype(int)
        span = (t2.max() - t1.min()) / 86400
        print("\n%s: %d consecutive pairs (median interval %.0f min) over %.2f days; tide amplitude %s" % (
            site, use.sum(), np.median(dt[use]) * 1440, span, ", ".join("%s %.2f m" % (k, R[k][2]) for k in names)))
        for lab, y, unit, scale in (("strain", s, "1e-5 per m of tide", 1e5), ("strain gradient", g, "1e-7 per m^2 per m of tide", 1e7)):
            yy, XX, bb = y[use], X[use], blocks[use]
            p, J, n, nok, rms = fit(yy, XX, bb)
            print("  %s over %g-%g m: %d pairs, %d blocks, pair rms %.2f %s; secular %+.2f per day" % (
                lab, Z_FIT[0], Z_FIT[1], nok, n, rms * scale, unit.split(" per m of")[0], p[0] * scale))
            for i, k in enumerate(names):
                report(k, p[1 + 2 * i], p[2 + 2 * i], J[:, 1 + 2 * i], J[:, 2 + 2 * i], n, PERIOD_H[k], unit, scale)


if __name__ == "__main__":
    main(bands="--bands" in sys.argv[1:])
