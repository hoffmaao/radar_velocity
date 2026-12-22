"""Hierarchical Bayesian fit of the beam to the receivers' heights, evaluated directly instead of sampled.

    Z(b,k) = c_b + A * [Re W_b * T_k - Im W_b * Q_k] + u_k + e(b,k)

Z the block-mean height of block b on pass k, T the CATS2008 tide and Q its quadrature, W(E, x0, delta) the
deflection of a beam of complex modulus E exp(i delta) (viscoelastic_flexure.beam; delta = 0 is the elastic
beam), u_k ~ N(0, su^2) a height offset shared by every block of a pass, e ~ N(0, sg^2). The offset is what
least squares leaves out: it correlates the blocks, so a fit that treats them as independent quotes intervals
that are too narrow. This is the 'gps' likelihood and the priors of flexure_hmc.m. c_b, A and u_k are linear
and Gaussian and are integrated out in closed form, which leaves (E, x0, delta, su, sg): few enough to sum
over a grid, so no sampler, no convergence gate, and the same answer every run.

    python flexure_bayes.py               elastic and complex posteriors of the four lines (cached for figures)
    python flexure_bayes.py --coverage N  N simulated surveys per line and truth: this fit against least squares
Writes figs/flexure_bayes.npz. Run with the figure env.
"""
import os
import sys

import numpy as np
from scipy.io import loadmat
from scipy.signal import hilbert

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import viscoelastic_flexure as vf  # noqa: E402

NU2 = 1 - vf.NU ** 2
LE = np.linspace(-0.7, 1.5, 45)                        # log10 E' [GPa], E' = E / (1 - nu^2)
X0 = np.arange(-2950.0, 751.0, 100.0)                  # clamp [m]
DL = np.arange(0.0, 1.41, 0.1)                         # loss angle [rad]: uniform prior
SU = np.exp(np.log(0.08) + np.linspace(-1.0, 2.5, 12))
SG = np.exp(np.log(0.05) + np.linspace(-2.0, 1.5, 22))
Q5 = (0.025, 0.16, 0.5, 0.84, 0.975)
OUT = os.path.join(vf.FIGS, "flexure_bayes.npz")


def quant(g, p):
    return np.interp(Q5, np.cumsum(p) - p / 2, g)


def table(f, xb, x0s, dls):
    W = np.zeros((len(LE), len(x0s), len(dls), len(xb)), complex)
    xs = xb[:, None] + np.linspace(-250, 250, 21)
    for i, e in enumerate(LE):
        for j, x0 in enumerate(x0s):
            for d, dl in enumerate(dls):
                x, w, _ = vf.beam(x0, 10 ** e * 1e9 * NU2, f.h_spec, dl, n=600)
                W[i, j, d] = np.interp(xs, x, w, left=0, right=1).mean(1)
    return W


def posterior(Z, T, Q, W, x0s, flat=False):
    """Posterior over (E', x0, delta, su, sg), normalised. flat: no prior on E', x0."""
    nb, K = Z.shape
    t, q = T - T.mean(), Q - Q.mean()
    y = Z - Z.mean(1, keepdims=True)                   # c_b integrated out
    R, I = W.real, -W.imag
    Stt, Sqq, Stq = t @ t, q @ q, t @ q
    pt, pq, ys = y @ t, y @ q, y.sum(0)
    mm = (R ** 2).sum(-1) * Stt + (I ** 2).sum(-1) * Sqq + 2 * (R * I).sum(-1) * Stq
    r1, i1 = R.sum(-1), I.sum(-1)
    m1 = r1 ** 2 * Stt + i1 ** 2 * Sqq + 2 * r1 * i1 * Stq
    my = R @ pt + I @ pq
    m1y = r1 * pt.sum() + i1 * pq.sum()
    lp = np.zeros(W.shape[:3] + (len(SU), len(SG)))
    for a, su in enumerate(SU):
        for b, sg in enumerate(SG):
            k = su ** 2 / (sg ** 2 + nb * su ** 2)
            yy = ((y ** 2).sum() - k * (ys @ ys)) / sg ** 2
            P = (mm - k * m1) / sg ** 2 + 1 / 0.09     # A ~ N(1, 0.3^2)
            m = ((my - k * m1y) / sg ** 2 + 1 / 0.09) / P
            ld = (K - 1) * ((nb - 1) * np.log(sg ** 2) + np.log(sg ** 2 + nb * su ** 2))
            lp[..., a, b] = -0.5 * (yy - m * m * P + np.log(P) + ld + np.log(su / 0.08) ** 2 + np.log(sg / 0.05) ** 2)
    if not flat:
        lp += (-0.5 * ((LE - np.log10(3.5)) / 0.5) ** 2)[:, None, None, None, None]
        lp += (-0.5 * (x0s / 1e3 + 0.5) ** 2)[None, :, None, None, None]
    p = np.exp(lp - lp.max())
    return p / p.sum()


def lines():
    D = loadmat(os.path.join(vf.FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c = list(D.cases).index(vf.CASE)
    tt, h = vf.tide_series("GA04")
    out = []
    for i, l in enumerate(np.atleast_1d(D.lines)):
        T = np.asarray(l.tide, float)
        Q = np.interp(np.asarray(l.tmid, float), tt, np.imag(hilbert(h)))
        xs = l.x_flip_sign * (np.asarray(l.along_full, float) - l.x_flip_ref)
        xb = np.arange(np.ceil((xs.min() + 125) / 500) * 500, xs.max() - 124, 500.0)
        Z = np.array([np.nanmean(np.asarray(l.Z, float)[np.abs(xs - x) <= 250], 0) for x in xb])
        ok = np.asarray(l.pass_ok).astype(bool) & np.isfinite(T) & np.isfinite(Q) & np.isfinite(Z).all(0)
        out.append(dict(name=str(l.name).split("_")[-1], Z=Z[:, ok], T=T[ok], Q=Q[ok], xb=xb, f=D.fits[c, i], x0s=X0[X0 < xb.min() + 600]))
    return out


def least_squares(L, Z, W):
    """The published least-squares fit: slope of height on tide per block, then a weighted shape fit."""
    T = L["T"]
    t = T - T.mean()
    y = Z - Z.mean(1, keepdims=True)
    a = y @ t / (t @ t)
    r = y - a[:, None] * t
    cm = r.mean(0)
    r = r - (r @ cm / (cm @ cm))[:, None] * cm
    w = (t @ t) * (len(T) - 3) / (r ** 2).sum(1)
    A = (W * a * w).sum(-1) / np.maximum((W ** 2 * w).sum(-1), 1e-30)
    pr = ((a - A[..., None] * W) ** 2 * w).sum(-1).min(1)
    k = pr <= pr.min() + max(pr.min() / max(len(w) - 3, 1), 1)
    return LE[pr.argmin()], LE[k].min(), LE[k].max()


def main():
    save = {}
    joint = 0
    for L in lines():
        n = L["name"]
        W = table(L["f"], L["xb"], L["x0s"], DL)
        for lab, WW in (("elastic", W[:, :, :1]), ("complex", W)):
            for flat in (False, True):
                p = posterior(L["Z"], L["T"], L["Q"], WW, L["x0s"], flat)
                E = 10 ** quant(LE, p.sum((1, 2, 3, 4))) * NU2
                msg = "%s %-7s%s: E %.2f [%.2f %.2f | %.2f %.2f] GPa, clamp %+.0f m, pass offset %.3f m, noise %.3f m" % (
                    n, lab, " flat priors" if flat else "", E[2], E[1], E[3], E[0], E[4], p.sum((0, 2, 3, 4)) @ L["x0s"], p.sum((0, 1, 2, 4)) @ SU, p.sum((0, 1, 2, 3)) @ SG)
                if lab == "complex":
                    pd = p.sum((0, 1, 3, 4))
                    d = quant(DL, pd)
                    msg += " | delta %.2f [%.2f %.2f | %.2f %.2f], Q^-1 %.2f [%.2f %.2f]; density at 0 over peak %.3f" % (
                        d[2], d[1], d[3], d[0], d[4], *np.tan(d[[2, 1, 3]]), pd[0] / pd.max())
                    if not flat:
                        save[n + "_E"], save[n + "_delta"] = E, d
                        joint = joint + np.log(np.maximum(p.sum((1, 3, 4)), 1e-300))
                elif not flat:
                    save[n + "_E_elastic"] = E
                print(msg, flush=True)
    prior = 0.5 * ((LE - np.log10(3.5)) / 0.5) ** 2
    j = joint + 3 * prior[:, None]                     # the prior on E' counted once
    j = np.exp(j - j.max()); j /= j.sum()
    E, d = 10 ** quant(LE, j.sum(1)) * NU2, quant(DL, j.sum(0))
    print("ALL lines, one modulus and loss angle: |E| %.2f [%.2f %.2f], delta %.2f [%.2f %.2f], Q^-1 %.2f [%.2f %.2f]; density at 0 over peak %.1e" % (
        E[2], E[1], E[3], d[2], d[1], d[3], *np.tan(d[[2, 1, 3]]), j.sum(0)[0] / j.sum(0).max()))
    save["ALL_E"], save["ALL_delta"] = E, d
    np.savez(OUT, **save)


def coverage(N):
    rng = np.random.default_rng(3)
    o, oc = [], []
    for L in lines():
        W = table(L["f"], L["xb"], L["x0s"], DL[::2])
        j = int(np.argmin(np.abs(L["x0s"] - L["f"].x0)))
        nb, K = L["Z"].shape
        p = posterior(L["Z"], L["T"], L["Q"], W, L["x0s"])
        su, sg = p.sum((0, 1, 2, 4)) @ SU, p.sum((0, 1, 2, 3)) @ SG
        for et in (2.5, 4.0, 6.0):
            t = np.log10(et)
            for dt in (0, 2):                          # loss angle 0 and 0.4 rad
                w = np.array([np.interp(t, LE, W[:, j, dt, b].real) + 1j * np.interp(t, LE, W[:, j, dt, b].imag) for b in range(nb)])
                for _ in range(N):
                    z = w.real[:, None] * L["T"] - w.imag[:, None] * L["Q"] + su * rng.standard_normal(K) + sg * rng.standard_normal((nb, K))
                    if dt == 0:
                        b = quant(LE, posterior(z, L["T"], L["Q"], W[:, :, :1], L["x0s"]).sum((1, 2, 3, 4)))
                        e = least_squares(L, z, W[:, :, 0].real)
                        o.append((b[2] - t, b[1] <= t <= b[3], b[0] <= t <= b[4], e[0] - t, e[1] <= t <= e[2]))
                    p = posterior(z, L["T"], L["Q"], W, L["x0s"])
                    d = np.interp(Q5, np.cumsum(p.sum((0, 1, 3, 4))) - p.sum((0, 1, 3, 4)) / 2, DL[::2])
                    oc.append((dt, d[2] - DL[::2][dt], d[1] <= DL[::2][dt] <= d[3], d[0] <= DL[::2][dt] <= d[4]))
    o, oc = np.array(o, float), np.array(oc, float)
    print("elastic, %d surveys: Bayes rms %.3f decades, 68%% covers %.0f%%, 95%% covers %.0f%% | least squares rms %.3f, formal 68%% covers %.0f%%" % (
        len(o), np.sqrt((o[:, 0] ** 2).mean()), 100 * o[:, 1].mean(), 100 * o[:, 2].mean(), np.sqrt((o[:, 3] ** 2).mean()), 100 * o[:, 4].mean()))
    for dt in (0, 2):
        k = oc[oc[:, 0] == dt]
        print("complex, truth delta %.1f, %d surveys: median error %+.2f rad, rms %.2f, 68%% covers %.0f%%, 95%% covers %.0f%%" % (
            DL[::2][dt], len(k), np.median(k[:, 1]), np.sqrt((k[:, 1] ** 2).mean()), 100 * k[:, 2].mean(), 100 * k[:, 3].mean()))


if __name__ == "__main__":
    if "--coverage" in sys.argv[1:]:
        coverage(int(sys.argv[sys.argv.index("--coverage") + 1]))
    else:
        main()
