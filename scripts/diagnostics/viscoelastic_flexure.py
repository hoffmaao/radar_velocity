#!/usr/bin/env python3
"""Tidal flexure with a complex (viscoelastic) rigidity: what the phase of the bending says about the ice.

An elastic beam (vdef.beamFlexure) answers the tide in phase everywhere. If
the ice is anelastic at the tidal frequency its modulus is complex,
E* = |E| exp(i delta) (strain lags stress by the loss angle delta), and the
beam equation for the complex amplitude W(x) of w = Re[W exp(i omega t)],

    d2/dx2 [ D*(x) d2W/dx2 ] + rho_w g W = rho_w g A0,   D* = E* h^3 / (12 (1 - nu^2)),

has a complex flexural length: the deflection, and the curvature the radar
and the ApRES see as a gradient of strain with depth, LAG THE TIDE BY AN
AMOUNT THAT VARIES ALONG THE BEAM. This module solves that equation (same
boundary conditions and thickness profiles as the elastic fits) and
compares it with three data sets:

  receivers  in-phase surface admittance a(x) (the saved fits), and the
             surface QUADRATURE b(x): block heights, relative to the
             far-field blocks of the same pass (per-pass height offsets
             cancel), regressed on the tide and its Hilbert quadrature;
  ApRES      the complex strain gradient at GA04 (half-hourly record,
             scripts/diagnostics/apres_tidal_phase.py);
  sled radar the in-phase strain gradient per block
             (figs/elasticity_strain_gradient.mat).

Convention: tide = cos(omega t), quadrature = sin(omega t); a response
a cos + b sin has W = a - i b and lags by atan2(b, a).

Run from the repo root:
    ~/micromamba/envs/figure-tutorials/bin/python scripts/diagnostics/viscoelastic_flexure.py
"""
import os
import sys

import numpy as np
from scipy.io import loadmat
from scipy.signal import hilbert
from scipy.linalg import solve_banded
import pyproj

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, HERE)
from apres_tidal_phase import tide_series, pair_strain, regressors, fit, MAX_DT, BLOCK_H  # noqa: E402

FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))
RHO_W, G, NU = 1028.0, 9.81, 0.3
LEVER = NU / (1 - NU)
PERIOD_H = 24.84
CASE = "a(x) only"


def beam(x0, E, hspec, delta=0.0, n=1200, pad=12.0, nu=NU):
    """Complex tidal deflection W(x) per metre of tide of a beam clamped at x0 [m], free-floating far seaward.
    E [Pa] is |E*|, delta its loss angle; hspec = (x, h) thickness profile. Returns x, W, W''."""
    hx, hh = np.asarray(hspec, float).T
    Ec = E * np.exp(1j * delta)
    lam = (4 * E * np.mean(hh) ** 3 / (12 * (1 - nu ** 2)) / (RHO_W * G)) ** 0.25
    x = np.linspace(x0, max(hx.max(), x0) + pad * lam, n)
    dx = (x[1] - x[0]) / lam                                  # in flexural lengths
    h = np.interp(x, hx, hh)
    d = (h / np.mean(hh)) ** 3 * np.exp(1j * delta)           # D* / D_ref
    # d2/ds2 (d W'') + 4 W = 4, s = x / lam; self-adjoint second differences
    # pentadiagonal, banded storage ab[2 + i - j, j] = A[i, j]
    ab = np.zeros((5, n), complex)
    rhs = np.full(n, 4.0, complex)
    i = np.arange(2, n - 2)
    q = dx ** 4
    ab[4, i - 2] = d[i - 1] / q
    ab[3, i - 1] = (-2 * d[i - 1] - 2 * d[i]) / q
    ab[2, i] = (d[i - 1] + 4 * d[i] + d[i + 1]) / q + 4.0
    ab[1, i + 1] = (-2 * d[i] - 2 * d[i + 1]) / q
    ab[0, i + 2] = d[i + 1] / q
    ab[2, 0] = 1; rhs[0] = 0                                  # W = 0
    ab[3, 0], ab[2, 1] = -1, 1; rhs[1] = 0                    # W' = 0
    ab[2, n - 1] = 1; rhs[n - 1] = 1                          # W = A0
    ab[2, n - 2], ab[1, n - 1] = -1, 1; rhs[n - 2] = 0        # W' = 0
    W = solve_banded((2, 2), ab, rhs)
    W2 = np.gradient(np.gradient(W, x), x)
    return x, W, W2


def lag(W):
    return -np.angle(W)


def gps_quadrature(line):
    """Per 200-column block: in-phase and quadrature admittance of the surface height RELATIVE to the far field."""
    Z = np.array(line.Z, float)
    tide = np.array(line.tide, float)
    ok = np.asarray(line.pass_ok).astype(bool) & np.isfinite(tide)
    t, h = tide_series("GA04")
    q = np.interp(np.asarray(line.tmid, float), t, np.imag(hilbert(h)))
    xs = line.x_flip_sign * (np.asarray(line.along_full, float) - line.x_flip_ref)
    far = xs > 3000
    edges = np.arange(np.floor(xs.min() / 250) * 250, xs.max() + 250, 250)
    zf = np.nanmean(Z[far], axis=0)
    out = []
    for e0 in edges[:-1]:
        m = (xs >= e0) & (xs < e0 + 250)
        if m.sum() < 50 or e0 >= 3000:
            continue
        y = np.nanmean(Z[m], axis=0) - zf
        k = ok & np.isfinite(y) & np.isfinite(q)
        X = np.c_[np.ones(k.sum()), tide[k], q[k]]
        p = np.linalg.lstsq(X, y[k], rcond=None)[0]
        idx = np.where(k)[0]
        J = np.array([np.linalg.lstsq(np.delete(X, j, 0), np.delete(y[k], j), rcond=None)[0] for j in range(len(idx))])
        n = len(idx)
        sd = np.sqrt((n - 1) / n * ((J - J.mean(0)) ** 2).sum(0))
        out.append((e0 + 125, p[1], sd[1], p[2], sd[2]))
    r = np.corrcoef(tide[ok], q[ok])[0, 1]
    return np.array(out), r


def apres_gradient(site="GA04", band=None):
    A = loadmat(os.path.join(FIGS, "apres_pairs.mat"), squeeze_me=True, struct_as_record=False)["A"]
    S = getattr(A, site)
    t1, t2, dt = (np.atleast_1d(getattr(S, k)).astype(float) for k in ("t1", "t2", "dt"))
    _, g = pair_strain(np.asarray(S.z, float), np.atleast_2d(S.DH), np.atleast_2d(S.DHE))
    R = regressors(site, band is not None)
    cols, names = [dt], list(R)
    for k in names:
        cols += [R[k][0](t2) - R[k][0](t1), R[k][1](t2) - R[k][1](t1)]
    X = np.array(cols).T
    j = 1 + 2 * names.index(band if band is not None else "all")
    use = dt <= MAX_DT
    blocks = np.floor((t1 - t1.min()) / (BLOCK_H * 3600)).astype(int)
    p, J, n, _, _ = fit(g[use], X[use], blocks[use])
    jk = lambda v: np.sqrt((n - 1) / n * np.sum((v - v.mean()) ** 2))      # noqa: E731
    return dict(a=p[j], b=p[j + 1], a_sd=jk(J[:, j]), b_sd=jk(J[:, j + 1]), W=p[j] - 1j * p[j + 1],
                lag=np.arctan2(-p[j + 1], -p[j]), lag_sd=jk(np.arctan2(-J[:, j + 1], -J[:, j])),
                Ja=J[:, j], Jb=J[:, j + 1], n=n, tide_amp=R[names[names.index(band if band is not None else "all")]][2])


def site_x(line, name):
    tr = pyproj.Transformer.from_crs(4326, 3031, always_xy=True)
    for l in open(os.path.join(ROOT, "data", "gis", "McM_GNSS_ApRES.txt")):
        p = l.split()
        if p and p[0] == name:
            sx, sy = tr.transform(float(p[2]), float(p[1]))
    x, y = tr.transform(np.asarray(line.lon_full, float), np.asarray(line.lat_full, float))
    d = np.hypot(x - sx, y - sy)
    i = np.argmin(d)
    return (line.x_flip_sign * (np.asarray(line.along_full, float) - line.x_flip_ref))[i], d[i]


def main():
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c = list(D.cases).index(CASE)
    ap = apres_gradient("GA04")
    print("ApRES GA04 strain gradient: a = %+.2f +/- %.2f, b = %+.2f +/- %.2f e-7 per m^2 per m; lag %.2f +/- %.2f rad" % (
        ap["a"] * 1e7, ap["a_sd"] * 1e7, ap["b"] * 1e7, ap["b_sd"] * 1e7, ap["lag"], ap["lag_sd"]))
    deltas = np.array([0.0, 0.1, 0.2, 0.3, 0.4, 0.6])
    for i, line in enumerate(np.atleast_1d(D.lines)):
        f = D.fits[c, i]
        n = str(line.name).split("_")[-1]
        xg, dg = site_x(line, "GA04")
        # the elastic solver reproduces the saved fit
        x, W, W2 = beam(f.x0, f.E, f.h_spec)
        wf = np.interp(x, np.asarray(f.x_grid, float), np.asarray(f.w_grid, float) / f.amplitude)
        chk = np.max(np.abs(W.real - wf)[x < np.asarray(f.x_grid).max()])
        print("\n%s: E* %.2f GPa, clamp %.0f m; this solver against the saved elastic fit: max difference %.1e; GA04 at %.0f m (%.0f m off the line)" % (
            n, f.E / 1e9, f.x0, chk, xg, dg))
        Q, r = gps_quadrature(line)
        print("  receivers, surface quadrature relative to the far field (corr(tide, quadrature) over the passes %+.2f):" % r)
        print("    x km      " + " ".join("%6.2f" % (q[0] / 1e3) for q in Q))
        print("    a - a_ff  " + " ".join("%+6.2f" % q[1] for q in Q))
        print("    b         " + " ".join("%+6.2f" % q[3] for q in Q))
        print("    sd(b)     " + " ".join("%6.2f" % q[4] for q in Q))
        print("  delta   lag of W'' at GA04 | gradient at GA04 (in phase, e-7)  | surface b at the blocks (model, amplitude %.2f)" % f.amplitude)
        for dl in deltas:
            x, W, W2 = beam(f.x0, f.E, f.h_spec, dl)
            g = -LEVER * np.interp(xg, x, W2.real) - 1j * LEVER * np.interp(xg, x, W2.imag)
            bmod = -f.amplitude * np.interp(Q[:, 0], x, W.imag)
            chi = np.sum(((Q[:, 3] - bmod) / Q[:, 4]) ** 2) / len(Q)
            print("  %.2f    %+.3f rad          | %+6.2f (measured %+.2f, ratio %.2f) | %s  chi2 %.2f" % (
                dl, lag(-g), g.real * 1e7, ap["a"] * 1e7, ap["a"] / g.real, " ".join("%+5.2f" % v for v in bmod[::2]), chi))


def line_misfit(Q, f, E, x0, delta, ap=None, xg=None):
    """chi2 of the receivers' complex admittance relative to the far field (amplitude fitted), and of the
    ApRES complex gradient when given. Returns chi2_gps, chi2_apres, amplitude."""
    hx = np.asarray(f.h_spec, float)[:, 0]
    if x0 >= Q[0, 0] + 125:
        return np.inf, np.inf, np.nan
    x, W, W2 = beam(x0, E, f.h_spec, delta, n=700)
    Wb = np.array([np.mean(np.interp(np.linspace(c - 125, c + 125, 11), x, W, left=0)) for c in Q[:, 0]])
    far = (x > 3000) & (x < hx.max())
    m = Wb - np.mean(W[far])                                  # relative to the far-field blocks, as the data
    y = np.r_[Q[:, 1], Q[:, 3]]; sd = np.r_[Q[:, 2], Q[:, 4]]
    mm = np.r_[m.real, -m.imag]                               # a = Re W, b = -Im W
    amp = np.sum(y * mm / sd ** 2) / np.sum(mm ** 2 / sd ** 2)
    cg = np.sum(((y - amp * mm) / sd) ** 2)
    ca = 0.0
    if ap is not None:
        g = -LEVER * np.interp(xg, x, W2)                     # amplitude 1: the gradient is per metre of tide
        ca = ((ap["a"] - g.real) / ap["a_sd"]) ** 2 + ((ap["b"] + g.imag) / ap["b_sd"]) ** 2
    return cg, ca, amp


def joint_fit():
    """Per line: profile the misfit over the loss angle, |E| and the clamp refitted at each."""
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c = list(D.cases).index(CASE)
    ap = apres_gradient("GA04")
    deltas = np.arange(0.0, 1.01, 0.1)
    Es = np.logspace(np.log10(0.8e9), np.log10(15e9), 25)
    tot = {"receivers": np.zeros(len(deltas)), "receivers + ApRES": np.zeros(len(deltas))}
    for i, line in enumerate(np.atleast_1d(D.lines)):
        f = D.fits[c, i]
        n = str(line.name).split("_")[-1]
        Q, _ = gps_quadrature(line)
        xg, dg = site_x(line, "GA04")
        x0s = f.x0 + np.arange(-500, 501, 100.0)
        C = np.full((len(deltas), len(Es), len(x0s), 2), np.inf)
        for a, dl in enumerate(deltas):
            for b, E in enumerate(Es):
                for k, x0 in enumerate(x0s):
                    C[a, b, k] = line_misfit(Q, f, E, x0, dl, ap, xg)[:2]
        ndat = 2 * len(Q)
        print("\n%s (%d complex blocks; GA04 %.0f m off the line)" % (n, len(Q), dg))
        for lab, J in (("receivers", C[..., 0]), ("receivers + ApRES", C.sum(-1))):
            if lab != "receivers" and dg > 100:
                continue
            prof = J.reshape(len(deltas), -1).min(1)
            ia = int(np.argmin(prof))
            b, k = np.unravel_index(np.argmin(J[ia]), J[ia].shape)
            s2 = max(prof[ia] / max(ndat - 4, 1), 1.0) if lab == "receivers" else max(C[ia, b, k, 0] / max(ndat - 4, 1), 1.0)
            inside = deltas[(prof - prof[ia]) / s2 <= 1.0]
            b0, k0 = np.unravel_index(np.argmin(J[0]), J[0].shape)
            print("  %-18s best delta %.1f rad (within one sigma: %.1f to %.1f), |E| %.2f GPa, clamp %+.0f m, chi2/dof %.2f; elastic: |E| %.2f GPa, delta-chi2 %+.1f" % (
                lab, deltas[ia], inside.min(), inside.max(), Es[b] / 1e9, x0s[k], prof[ia] / max(ndat - 4, 1), Es[b0] / 1e9, (prof[0] - prof[ia]) / s2))
            print("    profile (delta-chi2 in units of s2): " + " ".join("%.1f:%.1f" % (d_, v) for d_, v in zip(deltas, (prof - prof[ia]) / s2)))
            if lab == "receivers":
                tot[lab] += (prof - prof[ia]) / s2
            if lab == "receivers + ApRES":
                tot[lab] += (prof - prof[ia]) / s2
        if dg > 100:
            prof = C[..., 0].reshape(len(deltas), -1).min(1)
            tot["receivers + ApRES"] += (prof - prof.min()) / max(prof.min() / max(ndat - 4, 1), 1.0)
    for lab, t in tot.items():
        t = t - t.min()
        inside = deltas[t <= 1.0]
        print("\nall four lines, %s: best delta %.1f rad, one sigma %.1f to %.1f, elastic at delta-chi2 %.1f\n  profile: %s" % (
            lab, deltas[np.argmin(t)], inside.min(), inside.max(), t[0], " ".join("%.1f:%.1f" % (d_, v) for d_, v in zip(deltas, t))))


E_U = 9.332e9      # unrelaxed Young's modulus of polycrystalline ice at -16 C used by Yamauchi et al. (2024) [Pa]


def compliance():
    """The ice shelf as a forced-oscillation apparatus (after Yamauchi et al., 2024, Rev. Sci. Instrum. 95,
    075108): no constitutive law, only the complex modulus the response implies at each forcing frequency.
    There E = stress amplitude / strain amplitude, Q^-1 = tan(delta), J* = J1 + i J2 = exp(i delta) / E.
    Here the load is the tide and the response the complex strain gradient at the ApRES; the beam (clamp and
    thickness of the line the site sits on, lever nu/(1-nu), amplitude 1) is the apparatus function that
    turns one complex number into the other. One complex datum per band, two unknowns (|E|, delta): solved
    exactly, and again for every jackknife replicate of the datum."""
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c = list(D.cases).index(CASE)
    Es = np.logspace(np.log10(0.2e9), np.log10(40e9), 90)
    dls = np.linspace(-0.3, 1.45, 71)
    print("unrelaxed reference E_U = %.3f GPa; J normalised by J_U = 1 / E_U" % (E_U / 1e9))
    for i, line in enumerate(np.atleast_1d(D.lines)):
        f = D.fits[c, i]
        n = str(line.name).split("_")[-1]
        xg, dg = site_x(line, "GA04")
        if dg > 100:
            continue
        for dx0 in (0.0, -150.0, 150.0):
            x0 = f.x0 + dx0
            G = np.empty((len(Es), len(dls)), complex)
            for a, E in enumerate(Es):
                for b, dl in enumerate(dls):
                    x, W, W2 = beam(x0, E, f.h_spec, dl, n=600)
                    G[a, b] = -LEVER * np.interp(xg, x, W2)      # complex gradient: in phase = Re, quadrature = -Im
            print("\n%s geometry, clamp %+.0f m (%s), GA04 %.0f m seaward of it:" % (n, x0, "receivers' fit" if dx0 == 0 else "shifted %+.0f m" % dx0, xg - x0))
            for band, per in (("diurnal", 24.84), ("semidiurnal", 12.42)):
                ap = apres_gradient("GA04", band)

                def solve(a_, b_):
                    mis = np.abs(G - (a_ - 1j * b_))
                    ia, ib = np.unravel_index(np.argmin(mis), mis.shape)
                    return Es[ia], dls[ib], mis[ia, ib] / abs(a_ - 1j * b_), (mis < 1.5 * mis[ia, ib] + 0.02 * abs(a_ - 1j * b_)).sum()
                E0, d0, rel, nn = solve(ap["a"], ap["b"])
                JK = np.array([solve(a_, b_)[:2] for a_, b_ in zip(ap["Ja"], ap["Jb"])])
                m = ap["n"]
                jk = lambda v: np.sqrt((m - 1) / m * np.sum((v - v.mean()) ** 2))      # noqa: E731
                lE = jk(np.log(JK[:, 0])); sd = jk(JK[:, 1])
                J1, J2 = np.cos(d0) / E0 * E_U, np.sin(d0) / E0 * E_U
                edge = E0 in (Es[0], Es[-1]) or d0 in (dls[0], dls[-1])
                print("  %-11s f = %.2e Hz, tide %.2f m: gradient %+.2f %+.2fi e-7 -> |E| = %.2f GPa (x/ %.2f), delta = %+.2f +/- %.2f rad, Q^-1 = %.2f | E' %.2f, E'' %.2f GPa | J1/J_U %.2f, J2/J_U %.2f%s" % (
                    band, 1 / (per * 3600), ap["tide_amp"], ap["a"] * 1e7, -ap["b"] * 1e7, E0 / 1e9, np.exp(lE), d0, sd, np.tan(d0),
                    E0 * np.cos(d0) / 1e9, E0 * np.sin(d0) / 1e9, J1, J2, "  [solution on the search edge]" if edge else ""))


# Yamauchi et al. (2024), Fig. 11: Young's modulus (final sample area) and attenuation of their polycrystalline
# ice sample against frequency, READ OFF THE FIGURE BY EYE (about 5% in E, 10% in Q^-1); the paper's
# supplementary data should replace these. Initial-area moduli are AREA_RATIO times these.
LAB_F = np.array([1e-4, 2.2e-4, 4.6e-4, 1e-3, 2.2e-3, 4.6e-3, 1e-2, 2.2e-2, 4.6e-2, 0.1, 0.22, 0.46, 1, 2.2, 4.6, 10])
LAB_E = np.array([2.0, 3.1, 3.8, 4.3, 4.9, 5.2, 5.6, 6.0, 6.5, 6.7, 7.0, 7.1, 7.4, 7.6, 7.8, 8.2]) * 1e9
LAB_Q = np.array([0.60, 0.45, 0.37, 0.29, 0.24, 0.20, 0.18, 0.14, 0.11, 0.09, 0.08, 0.08, 0.08, 0.075, 0.063, 0.07])
AREA_RATIO = (22.02 / 25.73) ** 2
LAB_FM = E_U / 1.22e13          # their Maxwell frequency E_U / eta_diff at -10 C [Hz]


def master(u, area=1.0):
    """|E| [Pa] and loss angle at normalised frequency f / f_M = 10^u, from the lab spectrum. Below the lab's
    lowest point the last decade's log-log slopes are continued (flagged by the caller)."""
    lu = np.log10(LAB_F / LAB_FM)
    lE, lQ = np.log10(LAB_E * area), np.log10(LAB_Q)
    if u >= lu[0]:
        return 10 ** np.interp(u, lu, lE), np.arctan(10 ** np.interp(u, lu, lQ))
    sE = (lE[3] - lE[0]) / (lu[3] - lu[0]); sQ = (lQ[3] - lQ[0]) / (lu[3] - lu[0])
    return 10 ** (lE[0] + sE * (u - lu[0])), np.arctan(10 ** (lQ[0] + sQ * (u - lu[0])))


def master_fit():
    """One-parameter rheology: the ice follows the lab's Maxwell-frequency-scaled spectrum, and the only
    unknown is where the tidal frequency sits on it, u = log10(f / f_M) - that is, the viscosity
    eta = E_U / f_M. |E| and the loss angle are then tied together by measurement, not by a law. Per
    line the clamp and the amplitude are refitted at every u; data are the receivers' complex surface
    admittance and (on the two lines GA04 sits on) the ApRES complex strain gradient."""
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c = list(D.cases).index(CASE)
    ap = apres_gradient("GA04", "diurnal")
    f_tide = 1 / (PERIOD_H * 3600)
    us = np.arange(-2.0, 1.01, 0.1)
    u_lab = np.log10(LAB_F[0] / LAB_FM)
    print("lab spectrum: f_M = %.2e Hz at -10 C; covers f/f_M from %.2f (u = %.2f) upward; lower u is extrapolated" % (LAB_FM, 10 ** u_lab, u_lab))
    for area, alab in ((1.0, "final-area moduli"), (AREA_RATIO, "initial-area moduli")):
        tot = {"receivers": np.zeros(len(us)), "ApRES": np.zeros(len(us)), "both": np.zeros(len(us))}
        print("\n=== %s ===" % alab)
        for i, line in enumerate(np.atleast_1d(D.lines)):
            f = D.fits[c, i]
            n = str(line.name).split("_")[-1]
            Q, _ = gps_quadrature(line)
            xg, dg = site_x(line, "GA04")
            x0s = f.x0 + np.arange(-600, 601, 50.0)
            C = np.full((len(us), len(x0s), 2), np.inf)
            for a, u in enumerate(us):
                E, dl = master(u, area)
                for k, x0 in enumerate(x0s):
                    C[a, k] = line_misfit(Q, f, E, x0, dl, ap, xg)[:2]
            ndat = 2 * len(Q)
            pg = C[..., 0].min(1)
            s2 = max(pg.min() / max(ndat - 3, 1), 1.0)
            ia = int(np.argmin(pg)); k = int(np.argmin(C[ia, :, 0]))
            E, dl = master(us[ia], area)
            ins = us[(pg - pg.min()) / s2 <= 1]
            print("%s receivers: u = %+.1f (%+.1f to %+.1f), |E| %.2f GPa, delta %.2f rad, clamp %+.0f m, chi2/dof %.2f" % (
                n, us[ia], ins.min(), ins.max(), E / 1e9, dl, x0s[k], pg.min() / max(ndat - 3, 1)))
            tot["receivers"] += (pg - pg.min()) / s2
            if dg <= 100:
                pb = (C[..., 0] / s2 + C[..., 1]).min(1)
                ib = int(np.argmin(pb)); kb = int(np.argmin(C[ib, :, 0] / s2 + C[ib, :, 1]))
                E, dl = master(us[ib], area)
                ins = us[pb - pb.min() <= 1]
                print("%s receivers + ApRES: u = %+.1f (%+.1f to %+.1f), |E| %.2f GPa, delta %.2f rad, clamp %+.0f m; ApRES chi2 %.1f (2 numbers), receivers chi2/dof %.2f" % (
                    n, us[ib], ins.min(), ins.max(), E / 1e9, dl, x0s[kb], C[ib, kb, 1], C[ib, kb, 0] / max(ndat - 3, 1)))
                tot["both"] += pb - pb.min()
                pa = C[..., 1].min(1)
                tot["ApRES"] = np.minimum(tot["ApRES"] if tot["ApRES"].any() else np.inf, pa)
            else:
                tot["both"] += (pg - pg.min()) / s2
        for lab, t in tot.items():
            t = t - t.min()
            ib = int(np.argmin(t)); ins = us[t <= 1]
            E, dl = master(us[ib], area)
            fm = f_tide / 10 ** us[ib]
            print("ALL, %-9s: u = %+.1f (%+.1f to %+.1f)%s -> f/f_M = %.2f, f_M = %.1e Hz, viscosity E_U/f_M = %.1e Pa s (%.1e to %.1e); |E| %.2f GPa, delta %.2f rad, Q^-1 %.2f" % (
                lab, us[ib], ins.min(), ins.max(), " [extrapolated below the lab range]" if us[ib] < u_lab else "", 10 ** us[ib], fm, E_U / fm,
                E_U / (f_tide / 10 ** ins.max()), E_U / (f_tide / 10 ** ins.min()), E / 1e9, dl, np.tan(dl)))
            print("     profile: " + " ".join("%+.1f:%.1f" % (u, v) for u, v in zip(us[::2], t[::2])))


Z_TOP, BASE_GAP = 70.0, 30.0     # depth interval of the quadratic, as elastic_modulus_strain.m [m]
RADAR_ES = np.logspace(np.log10(0.1e9), np.log10(20e9), 36)
RADAR_DELTAS = np.arange(-0.4, 1.41, 0.1)


def radar_gradient(name):
    """Complex gradient of strain with depth from the sled radar alone, per block of the tidal stack
    referenced at 60 m (no receivers' heights enter): the curvature of a quadratic fitted over depth to the
    stack's in-phase (a_q) and quadrature (b_q) responses. tidalStack's quadrature tide is the tide rate
    times T/(2 pi), minus the Hilbert quadrature used here, hence the sign of b. Sigma of the in-phase
    curvature: pass jackknife (a_t_jk); of the quadrature: that, times the block's median b_q_sd / a_q_sd.
    Returns rows of x [m], a, a_sd, b, b_sd."""
    S = loadmat(os.path.join(FIGS, "tidal_stack_nozc_ref60.mat"), squeeze_me=True, struct_as_record=False)["OUT"]
    O = [o for o in np.atleast_1d(S) if str(o.name) == name][0]
    z = np.asarray(O.zsel, float)
    xs = np.asarray(O.x_sea, float)
    xs = xs * (1e3 if np.nanmax(np.abs(xs)) < 50 else 1.0)
    out = []
    for b in range(len(xs)):
        m = (z >= Z_TOP) & (z <= O.base[b] - BASE_GAP) & np.isfinite(O.a_q[:, b]) & np.isfinite(O.b_q[:, b])
        if m.sum() < 6:
            continue
        cur = lambda v: 2 * np.polyfit(z[m], v, 2)[0]      # noqa: E731
        J = np.array([cur(O.a_t_jk[m, b, k]) for k in range(O.a_t_jk.shape[2]) if np.all(np.isfinite(O.a_t_jk[m, b, k]))])
        n = len(J)
        sa = np.sqrt((n - 1) / n * np.sum((J - J.mean()) ** 2))
        sb = sa * np.nanmedian(O.b_q_sd[m, b] / O.a_q_sd[m, b])
        out.append((xs[b], cur(O.a_q[m, b]), sa, -cur(O.b_q[m, b]), sb))
    return np.array(out)


def radar_misfit(R, f, E, x0, delta):
    x, W, W2 = beam(x0, E, f.h_spec, delta, n=600)
    g = -LEVER * np.interp(R[:, 0], x, W2, left=0)
    return np.sum(((R[:, 1] - g.real) / R[:, 2]) ** 2) + np.sum(((R[:, 3] + g.imag) / R[:, 4]) ** 2)


def radar_fit(line, f):
    """Modulus magnitude and loss angle from one line's radar strain gradients (amplitude 1; clamp free
    within 600 m of the receivers' clamp). Returns the grid of chi2 over (E, delta), profiled over the clamp."""
    R = radar_gradient(str(line.name))
    x0s = f.x0 + np.arange(-600, 601, 100.0)
    C = np.array([[min(radar_misfit(R, f, E, x0, dl) for x0 in x0s) for dl in RADAR_DELTAS] for E in RADAR_ES])
    return R, C


def radar_report():
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c = list(D.cases).index(CASE)
    tot = 0
    for i, line in enumerate(np.atleast_1d(D.lines)):
        R, C = radar_fit(line, D.fits[c, i])
        n = str(line.name).split("_")[-1]
        dof = max(2 * len(R) - 3, 1)
        s2 = max(C.min() / dof, 1.0)
        iE, idl = np.unravel_index(np.argmin(C), C.shape)
        Ein = RADAR_ES[(C.min(1) - C.min()) / s2 <= 1]; din = RADAR_DELTAS[(C.min(0) - C.min()) / s2 <= 1]
        print("%s radar (%d blocks): in phase %s | quadrature %s e-7" % (n, len(R), " ".join("%+.1f" % (v * 1e7) for v in R[:, 1]), " ".join("%+.1f" % (v * 1e7) for v in R[:, 3])))
        print("   sd in phase %s | quadrature %s" % (" ".join("%.1f" % (v * 1e7) for v in R[:, 2]), " ".join("%.1f" % (v * 1e7) for v in R[:, 4])))
        print("   |E| %.2f GPa (%.2f to %.2f), loss angle %+.1f rad (%+.1f to %+.1f), chi2/dof %.2f; chi2 of zero response %.1f for %d numbers; elastic (delta 0) costs %.1f" % (
            RADAR_ES[iE] / 1e9, Ein.min() / 1e9, Ein.max() / 1e9, RADAR_DELTAS[idl], din.min(), din.max(), C.min() / dof,
            np.sum((R[:, 1] / R[:, 2]) ** 2) + np.sum((R[:, 3] / R[:, 4]) ** 2), 2 * len(R), (C[:, np.argmin(np.abs(RADAR_DELTAS))].min() - C.min()) / s2))
        tot = tot + (C - C.min()) / s2
    tot -= tot.min()
    iE, idl = np.unravel_index(np.argmin(tot), tot.shape)
    Ein = RADAR_ES[tot.min(1) <= 1]; din = RADAR_DELTAS[tot.min(0) <= 1]
    print("ALL lines, radar only: |E| %.2f GPa (%.2f to %.2f), loss angle %+.1f rad (%+.1f to %+.1f), Q^-1 %.2f; elastic costs delta-chi2 %.1f" % (
        RADAR_ES[iE] / 1e9, Ein.min() / 1e9, Ein.max() / 1e9, RADAR_DELTAS[idl], din.min(), din.max(), np.tan(RADAR_DELTAS[idl]), tot[:, np.argmin(np.abs(RADAR_DELTAS))].min()))
    return tot


if __name__ == "__main__":
    if "--radar" in sys.argv[1:]:
        radar_report()
    elif "--master" in sys.argv[1:]:
        master_fit()
    elif "--spectrum" in sys.argv[1:]:
        compliance()
    elif "--fit" in sys.argv[1:]:
        joint_fit()
    else:
        main()
