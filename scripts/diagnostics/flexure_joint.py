"""One viscoelastic beam for the receivers' heights on GL2 and the ApRES at GA04, its clamp fitted with its modulus.

viscoelastic_flexure.py solves the ApRES gradient for a complex modulus at the clamp of an ELASTIC fit to the
receivers. Here nothing elastic enters: the beam's modulus |E|, loss angle delta and clamp x0 are shared by both
instruments, whose likelihoods multiply (flexure_bayes.posterior for the heights; the complex strain gradient of
viscoelastic_flexure.apres_gradient for the ApRES, with 10% in the beam's gradient at the site and 12 minutes in
the tide model's phase added to its own errors, as in rheology_laws.py). x0 is integrated out.

Why GL2: its heights have the smallest pass offsets and block noise and reach furthest landward, 280 m past the
mapped grounding line (GL1 180 m; GL3 and GL4 start seaward of it), and it passes closest to the site. These do
not involve its attenuation. That it agrees with the ApRES while GL1, the other line within 100 m, does not is
printed too, but is a result, not a reason.

    ~/micromamba/envs/figure-tutorials/bin/python scripts/diagnostics/flexure_joint.py
Writes figs/flexure_joint.npz: per estimate (E, Q quantiles 2.5, 16, 50, 84, 97.5%).
"""
import os
import sys

import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flexure_bayes as fb  # noqa: E402
import rheology_laws as rl  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402

OUT = os.path.join(vf.FIGS, "flexure_joint.npz")


def apres_likelihood(L, line, ap):
    """Likelihood of the ApRES gradient over (E', x0, delta); None if the site is more than 100 m off the line."""
    xg, off = vf.site_x(line, "GA04")
    if off > 100:
        return None
    g = np.array([[[-vf.LEVER * np.interp(xg, *vf.beam(x0, 10 ** e * 1e9 * fb.NU2, L["f"].h_spec, dl, n=600)[::2], left=0)
                    for dl in fb.DL] for x0 in L["x0s"]] for e in fb.LE])
    r, W = g / ap["W"], abs(ap["W"])
    return np.exp(-0.5 * ((r.real - 1) / np.hypot(ap["a_sd"] / W, rl.AMP_ERR)) ** 2 - 0.5 * (r.imag / np.hypot(ap["b_sd"] / W, rl.PHASE_ERR)) ** 2)


def summary(p, x0s):
    p = p / p.sum()
    pd = p.sum((0, 1))
    return 10 ** fb.quant(fb.LE, p.sum((1, 2))) * fb.NU2, np.tan(fb.quant(fb.DL, pd)), p.sum((0, 2)) @ x0s, pd[0] / pd.max()


def main():
    ap = vf.apres_gradient("GA04", "diurnal")
    D = vf.loadmat(os.path.join(vf.FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    save = {}
    for L, line in zip(fb.lines(), np.atleast_1d(D.lines)):
        n, x0s = L["name"], L["x0s"]
        p = fb.posterior(L["Z"], L["T"], L["Q"], fb.table(L["f"], L["xb"], x0s, fb.DL), x0s)
        print("%s: %d passes, pass offset %.3f m, block noise %.3f m, first block %+.0f m from the hinge" % (
            n, len(L["T"]), p.sum((0, 1, 2, 4)) @ fb.SU, p.sum((0, 1, 2, 3)) @ fb.SG, L["xb"].min()))
        p = p.sum((3, 4))
        est = {n: p}
        a = apres_likelihood(L, line, ap)
        if a is not None:
            prior = np.exp(-0.5 * ((fb.LE - np.log10(3.5)) / 0.5) ** 2)[:, None, None] * np.exp(-0.5 * (x0s / 1e3 + 0.5) ** 2)[None, :, None]
            est["ApRES_" + n], est["joint_" + n] = a * prior, a * p
            print("    best shared beam over the best separate ones: likelihood ratio %.2f" % ((a * p).max() / (a.max() * p.max())))
        for k, q in est.items():
            E, Q, x0, z = summary(q, x0s)
            save[k + "_E"], save[k + "_Q"] = E, Q
            print("    %-10s |E| %.2f [%.2f %.2f] GPa, Q^-1 %.2f [%.2f %.2f | 95%%: %.2f %.2f], clamp %+.0f m, density at no attenuation over peak %.1e" % (
                k, E[2], E[1], E[3], Q[2], Q[1], Q[3], Q[0], Q[4], x0, z), flush=True)
    np.savez(OUT, **save)


if __name__ == "__main__":
    main()
