"""Modulus and attenuation of the floating ice from strain inside it alone: the profiling radar and the ApRES.

No GNSS height enters. The data are the tidal gradient of strain with depth, in phase and in quadrature: from the
profiling radar in blocks along each line (viscoelastic_flexure.radar_gradient, the depth average of the curvature
from 70 m to 30 m above the ice base) and from the ApRES at GA04 (apres_gradient). The model is the viscoelastic
beam of viscoelastic_flexure.beam: modulus |E|, loss angle and clamp, the clamp integrated out, positions measured
from the mapped grounding line. The radar's errors may be too small by a factor of 1 to 3, also integrated out.
Integrating over the clamp and the errors is what viscoelastic_flexure.radar_fit does not do, and why its modulus
reads low; this one is unbiased (--check).

Priors: log-normal in |E| about 3.5 GPa, half a decade wide; uniform in loss angle, 0 to 1.4; clamp 0.5 +/- 1 km
landward of the grounding line. An interval as wide as the prior's says the data do not measure that number: this
is so for the attenuation of every radar line alone.

    ~/micromamba/envs/figure-tutorials/bin/python scripts/diagnostics/flexure_englacial.py [--check N]
Writes figs/flexure_englacial.npz: E and Q quantiles (2.5, 16, 50, 84, 97.5%) per estimate, and the prior's.
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), "figures")]
import flexure_bayes as fb  # noqa: E402
import grounding_line as gl  # noqa: E402
import rheology_laws as rl  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402

LE, DL = fb.LE, fb.DL
X0 = np.arange(-2500.0, 1001.0, 100.0)                    # clamp from the mapped grounding line [m]
SITE = -240.0                                             # GA04, from the same line
SCALE = np.array([1.0, 1.5, 2.0, 3.0])                    # of the radar's errors
PRIOR_E = -0.5 * ((LE - np.log10(3.5)) / 0.5) ** 2
PRIOR_X = -0.5 * (X0 / 1e3 + 0.5) ** 2
OUT = os.path.join(vf.FIGS, "flexure_englacial.npz")


def load():
    """Per line: radar gradients (x, a, sd, b, sd) and the beam's gradient on the grid at each block and the site."""
    D = vf.loadmat(os.path.join(vf.FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    c, R, T = list(D.cases).index(vf.CASE), {}, {}
    for i, l in enumerate(np.atleast_1d(D.lines)):
        n = str(l.name)[-3:]
        R[n] = vf.radar_gradient(str(l.name))
        h = np.array(D.fits[c, i].h_spec, float)          # the radar's ice thickness
        h[:, 0] -= gl.crossing(n)
        xq = np.r_[R[n][:, 0] - gl.crossing(n), SITE]
        T[n] = np.zeros((len(LE), len(X0), len(DL), len(xq)), complex)
        for a, e in enumerate(LE):
            for b, x0 in enumerate(X0):
                for d, dl in enumerate(DL):
                    x, _, w2 = vf.beam(x0, 10 ** e * 1e9 * fb.NU2, h, dl, n=500)
                    T[n][a, b, d] = -vf.LEVER * np.interp(xq, x, w2, left=0)
    return R, T


def lsum(L, axis):
    k = L.max()
    return np.log(np.exp(L - k).sum(axis) + 1e-300) + k


def radar_loglike(r, T):
    g = T[..., :-1]
    c2 = (((r[:, 1] - g.real) / r[:, 2]) ** 2 + ((r[:, 3] + g.imag) / r[:, 4]) ** 2).sum(-1)
    return lsum(np.array([-0.5 * c2 / s ** 2 - 2 * len(r) * np.log(s) - 0.5 * (np.log(s) / 0.5) ** 2 for s in SCALE]), 0)


def apres_loglike(ap, W, T):
    r = T[..., -1] / W
    return -0.5 * ((r.real - 1) / np.hypot(ap["a_sd"] / abs(W), rl.AMP_ERR)) ** 2 - 0.5 * (r.imag / np.hypot(ap["b_sd"] / abs(W), rl.PHASE_ERR)) ** 2


def estimates(R, T, ap, W):
    """Log likelihood over (E', delta) of each estimate, clamps integrated out."""
    clamp = lambda L: lsum(L + PRIOR_X[None, :, None], 1)                         # noqa: E731
    rad = {n: radar_loglike(R[n], T[n]) for n in R}
    out = {n: clamp(L) for n, L in rad.items()}
    out["radar"] = sum(out[n] for n in R)
    ap_ = {n: apres_loglike(ap, W, T[n]) for n in ("GL1", "GL2")}                 # the lines the site is on
    out["ApRES"] = np.logaddexp(*[clamp(L) for L in ap_.values()])
    both = {n: clamp(rad[n] + ap_[n]) for n in ap_}
    out["GL2_ApRES"] = both["GL2"]
    out["radar_ApRES"] = np.logaddexp(both["GL1"] + out["GL2"], both["GL2"] + out["GL1"]) + out["GL3"] + out["GL4"]
    return out


def summary(M):
    p = np.exp(M + PRIOR_E[:, None] - (M + PRIOR_E[:, None]).max())
    p /= p.sum()
    pd = p.sum(0)
    return 10 ** fb.quant(LE, p.sum(1)) * fb.NU2, np.tan(fb.quant(DL, pd)), pd[0] / pd.max()


def check(R, T, ap, obs, N):
    rng = np.random.default_rng(2)
    b = int(np.argmin(np.abs(X0 + 400)))
    for E, dl in ((3.2, 0.6), (3.2, 0.0)):
        a, d = int(np.argmin(np.abs(LE - np.log10(E / fb.NU2)))), int(np.argmin(np.abs(DL - dl)))
        E, q0, res = 10 ** LE[a] * fb.NU2, np.tan(DL[d]), {}
        for _ in range(N):
            S = {}
            for n, r in R.items():
                g, S[n] = T[n][a, b, d, :-1], r.copy()
                S[n][:, 1] = g.real + r[:, 2] * rng.standard_normal(len(r))
                S[n][:, 3] = -g.imag + r[:, 4] * rng.standard_normal(len(r))
            W = T["GL2"][a, b, d, -1] + ap["a_sd"] * rng.standard_normal() + 1j * ap["b_sd"] * rng.standard_normal()
            for k, M in estimates(S, T, ap, W).items():
                e, q, _ = summary(M)
                res.setdefault(k, []).append((e[2], e[1] <= E <= e[3], q[2], q[1] <= q0 <= q[3]))
        print("%d simulated surveys, |E| %.2f GPa, Q^-1 %.2f" % (N, E, q0))
        for k, v in res.items():
            v = np.array(v, float)
            print("  %-12s |E| median %.2f, 68%% covers %.0f%%, as soft as observed %.0f%% | Q^-1 median %.2f, covers %.0f%%, as high as observed %.0f%%" % (
                k, np.median(v[:, 0]), 100 * v[:, 1].mean(), 100 * np.mean(v[:, 0] <= obs[k][0]), np.median(v[:, 2]), 100 * v[:, 3].mean(), 100 * np.mean(v[:, 2] >= obs[k][1])))


def main():
    R, T = load()
    ap = vf.apres_gradient("GA04", "diurnal")
    save, obs = {}, {}
    for k, M in list(estimates(R, T, ap, ap["W"]).items()) + [("prior", np.zeros((len(LE), len(DL))))]:
        E, q, z = summary(M)
        save[k + "_E"], save[k + "_Q"], obs[k] = E, q, (E[2], q[2])
        print("%-12s |E| %.2f [%.2f %.2f] GPa, Q^-1 %.2f [%.2f %.2f | 95%%: %.2f %.2f], density at no attenuation over peak %.2g" % (k, E[2], E[1], E[3], q[2], q[1], q[3], q[0], q[4], z))
    np.savez(OUT, **save)
    if "--check" in sys.argv[1:]:
        check(R, T, ap, obs, int(sys.argv[sys.argv.index("--check") + 1]))


if __name__ == "__main__":
    main()
