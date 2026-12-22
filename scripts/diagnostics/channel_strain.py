"""Tidal strain from every recorded channel of the profiling radar: does it repeat, and what do they give together?

The accumulation radar records four transmit-receive channels on every pass; the repeat-pass products use one (wf 1,
adc 1). The others see the same ice at the same moment through another antenna or receiver, with their own noise, so a
strain of the ice must repeat between them and an artefact of one channel need not.

Each channel's interferograms (export_fine_igrams.m, passes registered to the moving ice) are fitted with the model of
site_comparison.py. Together, the channels share the four parameters and keep their own offset in every pair; the
delete-one-pass jackknife drops a pass from all channels at once, so what the channels share is not counted twice.
far=True first removes each pair's own profile 2.3-4.3 km seaward, depth by depth, where flexure is negligible: any
error common to a pass, whatever its cause, cancels.

    ~/micromamba/envs/figure-tutorials/bin/python scripts/diagnostics/channel_strain.py
"""
import os
import sys

import numpy as np

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path[:0] = [HERE, os.path.join(os.path.dirname(HERE), "figures")]
import grounding_line as gl  # noqa: E402
import site_comparison as sc  # noqa: E402

FILES = {"(1,1)": "fine_igrams_ice.mat", "(2,2)": "fine_igrams_ice_w2a2.mat", "(1,2)": "fine_igrams_ice_w1a2.mat"}
WINDOWS = (sc.SITE_KM, 0.10, 0.35, 0.60, 1.10, 1.60)
FAR = (2.3, 4.3)


def channels():
    return {k: sc.load(f, "X") for k, f in FILES.items() if os.path.exists(os.path.join(gl.FIGS, f))}


def half(c):
    return 0.31 if c == sc.SITE_KM else 0.25


def far_profile(L, ref="5"):
    d = gl.distance(str(L.name)[-3:], L.lat, L.lon)
    k = (d >= FAR[0]) & (d <= FAR[1])
    f = (getattr(L, "I" + ref)[:, k].astype(complex) * getattr(L, "W" + ref)[:, k]).sum(1)
    return f / np.maximum(np.abs(f), 1e-12)


def system(lines, centre, far=False):
    """One line's fit input from one or more channels, stacked as extra pairs."""
    S = []
    for L in lines:
        d = gl.distance(str(L.name)[-3:], L.lat, L.lon)
        sel = np.where(np.abs(d - centre) <= half(centre))[0]
        s = sc.setup(L, sel, "5")
        if far:
            m = (L.z >= sc.ZLO) & (L.z <= min(sc.ZHI, np.median(L.base[sel]) - 30))
            s["Y"] = s["Y"] * np.conj(far_profile(L)[m])
        S.append(s)
    n = min(len(s["B"]) for s in S)
    out = {k: np.concatenate([s[k] for s in S]) for k in ("n", "pr", "dT", "dt")}
    return dict(out, B=S[0]["B"][:n], Y=np.concatenate([s["Y"][:n] for s in S], 1))


def fit(lines, centre, far=False):
    """(tidal strain at 130 m, gradient, secular strain, gradient), and the delete-one-pass estimates."""
    S = system(lines, centre, far)
    p = sc.solve(S, np.ones(len(S["pr"]), bool))
    return p, np.array([sc.solve(S, (S["pr"] != k).all(1), p) for k in np.unique(S["pr"])])


def random_effects(v, e):
    """Mean of the lines and its error, the lines' disagreement beyond their own errors included (DerSimonian-Laird,
    then the Hartung-Knapp error for few lines, never below the plain one). v, e: line x depth."""
    w = 1 / e ** 2
    m = (w * v).sum(0) / w.sum(0)
    q = (w * (v - m) ** 2).sum(0)
    t2 = np.maximum(0, (q - len(v) + 1) / (w.sum(0) - (w ** 2).sum(0) / w.sum(0)))
    w = 1 / (e ** 2 + t2)
    m = (w * v).sum(0) / w.sum(0)
    hk = np.sqrt((w * (v - m) ** 2).sum(0) / (len(v) - 1) / w.sum(0))
    return m, np.maximum(w.sum(0) ** -0.5, hk), np.sqrt(t2)


def pooled(X, names, centre, far=False, z=np.array([sc.ZC])):
    """Tidal strain at depths z, the four lines combined, its error and the lines' own scatter."""
    v, e = [], []
    for i in range(len(next(iter(X.values())))):
        p, J = fit([X[n][i] for n in names], centre, far)
        f = lambda q: q[..., :1] + q[..., 1:2] * 1e-2 * (z - sc.ZC)            # noqa: E731
        v.append(f(p)); e.append(sc.jackknife(f(J)))
    return random_effects(np.array(v), np.array(e))


def main():
    X = channels()
    names = list(X)
    sets = [[n] for n in names] + ([names] if len(names) > 1 else [])
    for far in (False, True):
        print("\ntidal strain at 130 m [1e-5 per m], four lines pooled%s" % (", far field removed" if far else ""))
        for c in WINDOWS:
            print("  %+.2f km  " % c + "   ".join("%s %+.2f +/- %.2f" % (("+".join(s),) + tuple(float(q[0]) for q in pooled(X, s, c, far)[:2])) for s in sets))
    print("\nGA04 window, line by line (tidal | gradient | secular):")
    for i, L in enumerate(X[names[0]]):
        for s in sets:
            p, J = fit([X[n][i] for n in s], sc.SITE_KM)
            e = sc.jackknife(J)
            print("  %s %-18s %+.2f +/- %.2f | %+.1f +/- %.1f | %+.1f +/- %.1f" % (str(L.name)[-3:], "+".join(s), p[0], e[0], p[1], e[1], p[2], e[2]))


if __name__ == "__main__":
    main()
