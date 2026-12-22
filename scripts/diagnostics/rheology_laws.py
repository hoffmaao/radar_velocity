"""Which rheological law do the tidal data support, and which of its parameters do they constrain?

The hierarchical model of flexure_bayes.py (receivers' heights on the four lines, per-pass offsets, clamp and
amplitude marginalised) plus the ApRES complex strain gradient at GA04, as one likelihood of the ice's complex
modulus at the diurnal tide. The ApRES shares the clamp and modulus of a line it sits on (GL1 or GL2, equal
odds). Lines may differ from the common modulus by a scatter in log modulus and in loss angle that is itself
fitted, so one odd line cannot set the answer. Every law is then a curve or surface in the plane of modulus and
loss angle, and its evidence is the likelihood averaged over its prior.

Compliance J* (E* = 1 / J*), J_U = 1 / 9.33 GPa the unrelaxed ice of Yamauchi et al. (2024), w the tide:
  elastic          1 / E                              E free
  maxwell          J_U + 1 / (i w eta)                eta
  andrade          maxwell + b G(1+a) (i w)^-a        eta, b, a
  burgers          maxwell + J_K / (1 + i w t_K)      eta, J_K, t_K
  soft + maxwell   maxwell / s                        eta, s: a beam less stiff than solid ice (firn, crevasses)
  soft elastic     1 / (s E_U) is 'elastic'
Priors: log-uniform, eta 1e12-1e18 Pa s, transient compliance at the tide 0.01-100 J_U, t_K 0.1 h-100 d,
a uniform 0.2-0.5, s 0.2-1, elastic E 0.5-10 GPa. Run with the figure env. Writes figs/rheology_laws.npz.
"""
import os
import sys

import numpy as np
from scipy.ndimage import map_coordinates
from scipy.special import gamma

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import flexure_bayes as fb  # noqa: E402
import viscoelastic_flexure as vf  # noqa: E402

W = 2 * np.pi / (vf.PERIOD_H * 3600)
JU = 1 / vf.E_U
N = 60000
AMP_ERR = 0.10                      # fractional error of the beam's strain gradient at the site
PHASE_ERR = 0.05                    # rad (12 min of the diurnal tide): the tide model's phase at the site


def likelihoods():
    """Per line: marginal likelihood over (log10 E', delta), without and with the ApRES at that line's clamp."""
    ap = vf.apres_gradient("GA04", "diurnal")
    D = vf.loadmat(os.path.join(vf.FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    out = []
    for L, line in zip(fb.lines(), np.atleast_1d(D.lines)):
        x0s = L["x0s"]
        p = fb.posterior(L["Z"], L["T"], L["Q"], fb.table(L["f"], L["xb"], x0s, fb.DL), x0s, flat=True).sum((3, 4))
        p = p * np.exp(-0.5 * (x0s / 1e3 + 0.5) ** 2)[None, :, None]
        a = p.sum(1)
        xg, d = vf.site_x(line, "GA04")
        both = None
        if d <= 100:
            g = np.zeros(p.shape, complex)
            for i, e in enumerate(fb.LE):
                for j, x0 in enumerate(x0s):
                    for k, dl in enumerate(fb.DL):
                        x, w, w2 = vf.beam(x0, 10 ** e * 1e9 * fb.NU2, L["f"].h_spec, dl, n=600)
                        g[i, j, k] = -vf.LEVER * np.interp(xg, x, w2, left=0)
            W0 = ap["W"]
            r = (g / W0)                                  # along the measured phasor (amplitude) and across it (phase)
            sr = np.hypot(ap["a_sd"] / abs(W0), AMP_ERR)
            si = np.hypot(ap["b_sd"] / abs(W0), PHASE_ERR)
            both = (p * np.exp(-0.5 * ((r.real - 1) / sr) ** 2 - 0.5 * (r.imag / si) ** 2)).sum(1)
        out.append((L["name"], a / a.sum(), both / a.sum() if both is not None else None))
    return out


def surface(LK):
    """Likelihood of the common (log10 E', delta), the lines' scatter about it integrated out."""
    e, d = fb.LE, fb.DL
    tot = 0
    for te in (0.03, 0.08, 0.15, 0.25):
        for td in (0.03, 0.1, 0.2, 0.35):
            pr = np.exp(-0.5 * (te / 0.15) ** 2 - 0.5 * (td / 0.2) ** 2)
            Ke = np.exp(-0.5 * ((e[:, None] - e[None]) / te) ** 2); Ke /= Ke.sum(1, keepdims=True)
            Kd = np.exp(-0.5 * ((d[:, None] - d[None]) / td) ** 2); Kd /= Kd.sum(1, keepdims=True)
            s = lambda q: Ke @ q @ Kd.T                                       # noqa: E731
            plain = [s(a) for _, a, _ in LK]
            for i, (_, _, b) in enumerate(LK):
                if b is not None:
                    tot = tot + 0.5 * pr * s(b) * np.prod([q for j, q in enumerate(plain) if j != i], axis=0)
    return tot / tot.max()


def laws(rng):
    lu = lambda a, b: 10 ** rng.uniform(np.log10(a), np.log10(b), N)         # noqa: E731
    eta, r = lu(1e12, 1e18), lu(1e-2, 1e2)
    a, tk, s, E = rng.uniform(0.2, 0.5, N), lu(360, 8.64e6), lu(0.2, 1), lu(0.5e9, 10e9)
    mx = JU + 1 / (1j * W * eta)
    return {"elastic": (1 / E + 0j, {"E [GPa]": E / 1e9}),
            "maxwell": (mx, {"eta": eta}),
            "soft + maxwell": (mx / s, {"eta": eta, "s": s}),
            "andrade": (mx + r * JU * (1j) ** (-a), {"eta": eta, "transient J/J_U": r, "alpha": a, "beta [Pa^-1 s^-a]": r * JU * W ** a / gamma(1 + a)}),
            "burgers": (mx + r * JU / (1 + 1j * W * tk), {"eta": eta, "J_K/J_U": r, "t_K [h]": tk / 3600})}


def wq(v, w, q):
    o = np.argsort(v); c = np.cumsum(w[o]); return np.interp(q, c / c[-1], v[o])


def main():
    LK = likelihoods()
    out = {}
    sets = {"receivers + ApRES": surface(LK),
            "ApRES with GL2": LK[1][2] / LK[1][2].max(), "ApRES with GL1": LK[0][2] / LK[0][2].max()}
    for lab, S in sets.items():
        i, j = np.unravel_index(S.argmax(), S.shape)
        print("\n%s: best |E| %.2f GPa, loss angle %.2f" % (lab, 10 ** fb.LE[i] * fb.NU2, fb.DL[j]))
        ev = {}
        for name, (J, par) in laws(np.random.default_rng(0)).items():
            Es, dl = 1 / np.abs(J), -np.angle(J)
            c = [(np.log10(Es / 1e9 / fb.NU2) - fb.LE[0]) / (fb.LE[1] - fb.LE[0]), dl / (fb.DL[1] - fb.DL[0])]
            w = map_coordinates(S, c, order=1, cval=0.0)
            ev[name] = w.mean()
            msg = "  %-15s evidence %.2e, best likelihood %.3f" % (name, w.mean(), w.max())
            if w.sum() > 0:
                for k, v in par.items():
                    lg = k not in ("alpha", "s")
                    t = np.log10(v) if lg else v
                    q, p0 = wq(t, w, [0.025, 0.16, 0.5, 0.84, 0.975]), np.percentile(t, [16, 84])
                    f = (lambda x: 10 ** x) if lg else (lambda x: x)
                    msg += "\n      %-20s %.3g [%.3g, %.3g | 95%%: %.3g, %.3g], width %.2f of the prior's" % ((k,) + tuple(f(q[[2, 1, 3, 0, 4]])) + ((q[3] - q[1]) / (p0[1] - p0[0]),))
            print(msg)
        b = max(ev.values())
        print("  Bayes factors against the best: " + ", ".join("%s %.3g" % (k, v / b) for k, v in ev.items()))
        out[lab.replace(" ", "_")] = S
    np.savez(os.path.join(vf.FIGS, "rheology_laws.npz"), LE=fb.LE, DL=fb.DL, **out)


if __name__ == "__main__":
    main()
