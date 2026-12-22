#!/usr/bin/env python3
"""Radar against ApRES at GA04, resolved in depth - and what actually differs.

SUPERSEDES THE SCALAR COMPARISON of the retired convergence.py, which set the ApRES
number against the radar number at the site and reported a ~4 sigma
tension. That framing could not have been right: the two were never the
same quantity. The radar admittance is a 0-100 m column mean; the ApRES
scalar is the slope of its own fit interval, which fit_used_mask shows is
101-224 m on every pair. Comparing them is comparing different depths of a
column whose strain varies with depth - which is the entire signal.

THREE CORRECTIONS THIS FIGURE APPLIES.

 1. DEPTH-RESOLVED, NOT SCALAR. The rate method is run at each depth from
    fine_dh_m directly - dh(z)/dt = A(z) d(tide)/dt - instead of on the
    project's fitted scalar. Every pair contributes independently, so
    there is no chaining and none of the cumulative drift that produced
    the retracted +3.79.

 2. ONE DEPTH AXIS. ApRES converts range with a CONSTANT permittivity of
    3.18 and no firn correction (scripts/apres/config.py); the radar uses
    vdef.firnColumn. The ApRES axis is therefore shallow by 7 m at 30 m
    and about 14 m below the firn, so its "101-224 m" is really 115-238 m
    in the radar's frame. Every depth-matched comparison before this one
    was misaligned by that much. ApRES is mapped onto the radar's scale
    here before anything is compared.

 3. A SMOOTH MODEL WITH AN HONEST ERROR. Interval "strain" was a straight
    line fitted to dh over a hand-chosen window. It has no physics in it -
    bending makes strain LINEAR in depth, so dh is quadratic - and it is
    unstable: the radar gave +2.58 over 30-100 m and -1.44 over 45-100 m,
    a swing of 3.6x its own formal sigma. Its error bar was also
    optimistic, because adjacent depths are correlated by the fast-time
    multilook and the range resolution, exactly as vdef.invertStrainRate
    already allows for with an effective sample count. Here dh(z) is
    fitted with the same LEGENDRE basis, strain is the analytic
    derivative, and the covariance is inflated by the MEASURED residual
    correlation length. Panel (b)'s band is what that buys.

WHAT THE FIGURE SHOWS. Line GL2 against GA04. One line is noisy: it agrees
with the ApRES within its errors but does not resolve the gradient. The
four lines pooled, printed beside it, do. Pooled, the two strain profiles are PARALLEL. Decomposed
in panel (c), the bending curvature - the gradient of strain with depth,
which is what the tide actually drives - agrees between the instruments,
while a depth-uniform offset of about 4 mm per 100 m does not. So the
disagreement is not depth-dependent processing; it is a bulk term. That
is the shape of the mis-registration leak documented in the README:
a shift d leaves d*(dtau'(t) - dtau'(t_ref)), which is linear in depth,
hence a constant strain offset, and tide-proportional, hence in the
admittance.

DATA. The radar profile is committed at
data/EAGER_2022_GA04_radar_depth_profile.csv, written by
scripts/diagnostics/apres_site_profile.m from the coherent tidal stack of
the surface-coupled rebuild: every block within 300 m of GA04, pooled per
line and then across lines with the stack's pass-jackknife errors, every
10 m relative to the stack's ~5 m phase reference (a constant in depth,
so it moves the displacement and not the strain). The ApRES side is computed here
from the pair archive, which is local-only.

Run from the repo root:
    python3 scripts/figures/apres_radar_depth.py
"""
import csv, glob, math, os, sys
from datetime import datetime, timezone

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import paperstyle as ps  # noqa: E402

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
RADAR_CSV = os.path.join(ROOT, "data", "EAGER_2022_GA04_radar_depth_profile.csv")
TIDE_CSV = os.path.join(ROOT, "scripts", "diagnostics", "cats2008_apres_sites.csv")
APRES = os.path.expanduser("~/projects/EAGER_ApRES/results")
OUT = os.path.join(ROOT, "figs", "EAGER_2022_apres_radar_depth.png")

SITE = "GA04"
LINE = "GL2"                  # drawn: it passes 74 m from the site and carries the rheology (flexure_joint.py)
DT_LO, DT_HI = 0.01, 0.1      # d; the rate method needs SHORT pairs
ZLO, ZHI, ZSTEP = 30.0, 220.0, 2.0
FIT_LO, FIT_HI = 45.0, 210.0  # where both instruments have real coverage
ORDER = 2                     # bending: strain linear in depth
Z_REF = 130.0                 # where the depth-uniform level is quoted


# --------------------------------------------------------------------------
def firn_to_true():
    """Map an ApRES constant-permittivity range onto true depth.

    ApRES assumes er = 3.18 everywhere. The radar uses a Herron-Langway
    firn density with the Kovacs mixing law (vdef.firnColumn /
    vdef.defaultParams), where the wave is faster in the firn, so a given
    traveltime corresponds to a GREATER depth than the constant-er
    conversion returns.
    """
    rho_sfc, rho_bco, bco = 0.35, 0.81, 60.0
    kov_a, rho_ice, c = 0.845e-3, 917.0, 299792458.0
    d = np.linspace(0, 400, 40001)
    beta = np.log(1 / rho_sfc - 1)
    slope = np.log(1 / rho_bco - 1) - beta
    rho = np.minimum(1 / (1 + np.exp(beta + slope * d / bco)), 1.0)
    n = 1 + kov_a * rho * rho_ice
    twtt = 2 * np.cumsum(np.gradient(d) * n) / c
    z_const = c * twtt / (2 * np.sqrt(3.18))
    return lambda zc: np.interp(zc, z_const, d)


def dnum(dt):
    ep = datetime(1970, 1, 1, tzinfo=timezone.utc)
    return 719529.0 + (dt - ep).total_seconds() / 86400.0


def apres_profile(with_rate=False):
    """ApRES admittance at each depth, by the rate method. No chaining.

    Returns (z, A, S, npair): true depth [m], the tidal admittance and its
    error [mm per m of tide]. with_rate=True appends (C, CS), the secular
    rate - the regression's intercept, dh/dt at zero tide rate - and its
    error [mm/day], the ApRES counterpart of the stack's v_t.
    """
    if not os.path.exists(TIDE_CSV):
        sys.exit(f"missing {TIDE_CSV}")
    t, h = [], []
    rows = [l for l in open(TIDE_CSV) if not l.startswith("#")]
    for r in csv.DictReader(rows):
        t.append(float(r["datenum"])); h.append(float(r[SITE]))
    t, h = np.array(t), np.array(h)

    def tide_rate(x):
        i = int(np.searchsorted(t, x))
        if i < 2 or i > len(t) - 3:
            return None
        return (h[i + 1] - h[i - 1]) / (t[i + 1] - t[i - 1])

    Z = np.arange(ZLO, ZHI + 1e-9, ZSTEP)
    fs = sorted(glob.glob(os.path.join(APRES, SITE, "pairs", "*.npz")))
    if not fs:
        sys.exit(f"no ApRES pairs under {APRES}/{SITE} - this side is local-only")
    DH, TR = [], []
    for f in fs:
        d = np.load(f)
        dt_days = float(d["dt_days"])
        if not (DT_LO < dt_days < DT_HI):
            continue
        t1 = datetime.fromisoformat(str(d["t1"]).replace(" ", "T"))
        if t1.tzinfo is None:
            t1 = t1.replace(tzinfo=timezone.utc)
        tr = tide_rate(dnum(t1) + dt_days / 2)
        if tr is None:
            continue
        # EVERY PAIR HAS ITS OWN DEPTH AXIS - all 101 points, but the grids
        # shift by up to 0.96 m against a 1.1-1.8 m step, so stacking by
        # index mixes depths that differ by most of a sample.
        z = np.asarray(d["fine_range_m"], float)
        y = np.asarray(d["fine_dh_m"], float)
        ok = np.isfinite(z) & np.isfinite(y)
        if ok.sum() < 20:
            continue
        o = np.argsort(z[ok])
        DH.append(np.interp(Z, z[ok][o], y[ok][o], left=np.nan, right=np.nan) / dt_days)
        TR.append(tr)
    DH, TR = np.array(DH), np.array(TR)
    A = np.full(Z.size, np.nan); S = np.full(Z.size, np.nan)
    C = np.full(Z.size, np.nan); CS = np.full(Z.size, np.nan)
    for k in range(Z.size):
        y = DH[:, k]
        m = np.isfinite(y)
        if m.sum() < 10:
            continue
        x = TR[m] - TR[m].mean(); yy = y[m] - y[m].mean()
        sxx = (x ** 2).sum()
        if sxx == 0:
            continue
        a = (x * yy).sum() / sxx
        res = yy - a * x
        s2 = (res ** 2).sum() / (m.sum() - 2)
        A[k] = a
        S[k] = math.sqrt(s2 / sxx)
        C[k] = y[m].mean() - a * TR[m].mean()
        CS[k] = math.sqrt(s2 * (1.0 / m.sum() + TR[m].mean() ** 2 / sxx))
    out = (firn_to_true()(Z), 1e3 * A, 1e3 * S, DH.shape[0])
    return out + (1e3 * C, 1e3 * CS) if with_rate else out


def radar_profile(line=LINE):
    """The radar's profile at the site: one line's, or the four lines pooled (line=None)."""
    rows = list(csv.DictReader(
        [l for l in open(RADAR_CSV) if not l.startswith("#")]))
    z = np.array([float(r["depth_m"]) for r in rows])
    v = np.array([float(r["v_" + line if line else "pooled"]) for r in rows])
    e = np.array([float(r["e_" + line if line else "formal"]) for r in rows])
    return z, v, e


# --------------------------------------------------------------------------
def legendre_fit(z, y, sig, K=ORDER):
    """Weighted Legendre fit of dh(z); strain is the analytic derivative.

    The covariance is scaled by the residual correlation length, measured
    as the lag at which the residual autocorrelation first falls below
    1/e. That is what turns a formally tiny error into an honest one.
    """
    ok = np.isfinite(z) & np.isfinite(y) & np.isfinite(sig) & (sig > 0)
    z, y, sig = z[ok], y[ok], sig[ok]
    z0, z1 = z.min(), z.max()
    x = 2 * (z - z0) / (z1 - z0) - 1.0
    P = np.zeros((len(x), K + 1)); dP = np.zeros((len(x), K + 1))
    P[:, 0] = 1.0
    if K >= 1:
        P[:, 1] = x; dP[:, 1] = 1.0
    for k in range(1, K):
        P[:, k + 1] = ((2 * k + 1) * x * P[:, k] - k * P[:, k - 1]) / (k + 1)
        dP[:, k + 1] = (2 * k + 1) * P[:, k] + dP[:, k - 1]
    W = np.diag(1 / sig ** 2)
    Ainv = np.linalg.inv(P.T @ W @ P)
    coef = Ainv @ (P.T @ W @ y)
    resid = y - P @ coef
    chi2 = float((resid ** 2 / sig ** 2).sum() / max(len(x) - (K + 1), 1))
    r = resid - resid.mean()
    ac = np.correlate(r, r, "full")[len(r) - 1:]
    ac = ac / ac[0] if ac[0] else ac
    kk = int(np.argmax(ac < 1 / np.e))
    L = float(max(kk, 1))
    cov = Ainv * max(chi2, 1.0) * L
    dxdz = 2.0 / (z1 - z0)
    strain = (dP @ coef) * dxdz * 100.0
    var = np.einsum("ij,jk,ik->i", dP, cov, dP) * dxdz ** 2 * 100.0 ** 2
    return dict(z=z, fit=P @ coef, strain=strain, sd=np.sqrt(var),
                chi2=chi2, L=L)


def main():
    ps.apply()
    zr, mr, er = radar_profile()
    za, ma, ea, npair = apres_profile()

    F = {}
    for nm, (z, m, e) in (("radar", (zr, mr, er)), ("ApRES", (za, ma, ea)), ("pooled", radar_profile(None))):
        s = (z >= FIT_LO) & (z <= FIT_HI)
        F[nm] = legendre_fit(z[s], m[s], e[s])

    # the decomposition: curvature (gradient) vs depth-uniform level
    dec = {}
    for nm, f in F.items():
        g = np.polyfit(f["z"], f["strain"], 1)[0] * 100.0
        ge = math.hypot(f["sd"][0], f["sd"][-1]) / (f["z"][-1] - f["z"][0]) * 100.0
        i = int(np.argmin(abs(f["z"] - Z_REF)))
        dec[nm] = (g, ge, f["strain"][i], f["sd"][i])

    # Two panels, one message. (a) is the measurement: each instrument's
    # tidal response at every depth, with its smooth bending fit. (b) is
    # that fit's derivative, the tidal strain: the two lines run PARALLEL
    # (the bending agrees) but OFFSET (a depth-uniform term does not). The
    # sigma comparison of slope and offset prints to stdout for the caption.
    # Single column: a small canvas with the paper's type sizes, so the text
    # is large beside the panels (printed at 8.5 cm, about 10 pt).
    fig, ax = plt.subplots(1, 2, figsize=(5.8, 5.1), sharey=True,
                           gridspec_kw=dict(wspace=0.14, left=0.15, right=0.98, top=0.765, bottom=0.19))
    zp, mp, ep = radar_profile(None)
    for nm, c, z, m, e, order in (("radar", ps.LINE_COLOR[LINE], zr, mr, er, 2), ("pooled", ps.RADAR, zp, mp, ep, 3), ("ApRES", ps.BLACK, za, ma, ea, 4)):
        f = F[nm]
        k = (z >= FIT_LO) & (z <= FIT_HI)
        if nm == "radar":                                     # one noisy line: each depth with its error
            ax[0].errorbar(m[k], z[k], xerr=e[k], ls="none", marker=ps.LINE_MARKER[LINE], ms=5, color=c, lw=1.0, zorder=order, **ps.OUTLINE)
        else:
            ax[0].fill_betweenx(z[k], (m - e)[k], (m + e)[k], color=c, alpha=0.2, lw=0, zorder=order)
            ax[0].plot(m[k], z[k], color=c, lw=1.0, alpha=0.7, zorder=order)
        ax[0].plot(f["fit"], f["z"], color=c, lw=ps.LW + 0.8, zorder=order + 3)
        ax[1].fill_betweenx(f["z"], f["strain"] - f["sd"], f["strain"] + f["sd"], color=c, alpha=0.2, lw=0, zorder=order)
        ax[1].plot(f["strain"], f["z"], color=c, lw=ps.LW + 0.8, zorder=order + 3)
    ax[0].set_xlabel("Displacement\n[mm m$^{-1}$]")
    ax[0].set_ylabel("Depth [m]")
    ax[1].set_xlabel("Strain\n[$10^{-5}$ m$^{-1}$]")
    for a, lab in zip(ax, "ab"):
        a.axvline(0, **ps.REFERENCE)
        a.set_ylim(FIT_HI, FIT_LO)
        ps.grid(a)
        ps.letter_above(a, lab)
    ax[0].set_yticks([50, 100, 150, 200])
    ax[0].set_xlim(-14, 16); ax[0].set_xticks([-10, 0, 10])
    ax[1].set_xlim(-18, 18); ax[1].set_xticks([-10, 0, 10])
    ps.key(fig, [Line2D([], [], color=ps.LINE_COLOR[LINE], lw=ps.LW + 0.8, label="Radar, " + LINE),
                 Line2D([], [], color=ps.RADAR, lw=ps.LW + 0.8, label="Radar, four lines"),
                 Line2D([], [], color=ps.BLACK, lw=ps.LW + 0.8, label="ApRES " + SITE)], ncol=2, fontsize=14, handlelength=1.4, columnspacing=1.0)
    items = [("bending (strain gradient per 100 m)", 0),
             (f"depth-uniform level (strain at {Z_REF:.0f} m)", 2)]

    os.makedirs(os.path.dirname(OUT), exist_ok=True)
    print("wrote %s and %s" % ps.save_checked(fig, os.path.splitext(OUT)[0]))
    print(f"ApRES {SITE}: {npair} pairs, axis mapped {ZLO:.0f}-{ZHI:.0f} m "
          f"(reported) -> {za[0]:.0f}-{za[-1]:.0f} m (true)")
    for nm, f in F.items():
        print(f"  {nm:6s} chi2/dof {f['chi2']:.2f}, residual correlation "
              f"length {f['L']:.0f} samples")
    for lab, idx, who in [i + (w,) for w in ("radar", "pooled") for i in items]:
        vr, ere = dec[who][idx], dec[who][idx + 1]
        va, ea_ = dec["ApRES"][idx], dec["ApRES"][idx + 1]
        ns = abs(vr - va) / math.hypot(ere, ea_)
        print(f"  {lab:44s} {LINE if who == 'radar' else who:6s} {vr:+6.2f}+/-{ere:4.2f}  "
              f"ApRES {va:+6.2f}+/-{ea_:4.2f}  {ns:4.1f} sigma")


if __name__ == "__main__":
    main()
