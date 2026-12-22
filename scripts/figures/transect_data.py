"""Loader for figs/transect_strain.mat (scripts/diagnostics/transect_strain.m),
shared by the transect figures: the sections concatenated along the
transect, in order of distance from the camp."""
import os

import numpy as np
from scipy.io import loadmat

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))


def _f(a):
    return np.atleast_1d(a).astype(float)


def load(path=None):
    """dict: x [km] (nb), z [m] (nw, common to the sections after cropping to
    the shortest), z_base (nb), dt_yr, z_firn, and for stage in ('coarse',
    'fine'): eps_v, eps_v_sd, C, C_sd (nb), null_eps_v, null_C (2, nb), dh
    (nw, nb), null_dh (nw, 2, nb); coh, coh0, r (nw, np, nb); null_coh,
    null_r (nw, 2, nb); B (np, nb), null_B (2, nb)."""
    M = loadmat(path or os.path.join(FIGS, "transect_strain.mat"), squeeze_me=True, struct_as_record=False)
    OUT = np.atleast_1d(M["OUT"])
    nw = min(len(_f(o.z)) for o in OUT)
    D = dict(z=_f(OUT[0].z)[:nw], z_firn=float(M["opts"].z_firn), dt_yr=float(np.mean([o.dt_yr for o in OUT])),
             fc=float(OUT[0].fc), dt_bin=float(OUT[0].dt_bin))
    D["x"] = np.concatenate([_f(o.x_km) for o in OUT])
    D["z_base"] = np.concatenate([_f(o.z_base) for o in OUT])
    nb = lambda o: len(_f(o.x_km))  # noqa: E731

    def cat3(get, n2):
        return np.concatenate([np.asarray(get(o), float).reshape(-1, n2, nb(o))[:nw] for o in OUT], axis=2)

    def cat2(get, n1):
        return np.concatenate([np.asarray(get(o), float).reshape(n1, nb(o)) for o in OUT], axis=1)
    npair = np.atleast_2d(OUT[0].pairs).shape[0]
    for st in ("coarse", "fine"):
        g = lambda o, f: getattr(getattr(o, st), f)  # noqa: E731
        S = {f: np.concatenate([_f(g(o, f)) for o in OUT]) for f in ("eps_v", "eps_v_sd", "C", "C_sd")}
        S["null_eps_v"] = cat2(lambda o: g(o, "null_eps_v"), 2)
        S["null_C"] = cat2(lambda o: g(o, "null_C"), 2)
        S["dh"] = np.concatenate([np.asarray(g(o, "dh"), float).reshape(-1, nb(o))[:nw] for o in OUT], axis=1)
        S["null_dh"] = cat3(lambda o: g(o, "null_dh"), 2)
        D[st] = S
    for f in ("coh", "coh0", "r"):
        D[f] = cat3(lambda o: getattr(o, f), npair)
    for f in ("null_coh", "null_r"):
        D[f] = cat3(lambda o: getattr(o, f), 2)
    D["B"] = cat2(lambda o: o.B, npair)
    D["null_B"] = cat2(lambda o: o.null_B, 2)
    order = np.argsort(D["x"])

    def take(v):
        return v[..., order] if isinstance(v, np.ndarray) and v.ndim and v.shape[-1] == len(order) else v
    for k in list(D):
        D[k] = {kk: take(vv) for kk, vv in D[k].items()} if isinstance(D[k], dict) else take(D[k])
    return D


def running_median(x, y, half_km=1.0, nmin=3):
    out = np.full(len(x), np.nan)
    for i, xi in enumerate(x):
        m = (np.abs(x - xi) <= half_km) & np.isfinite(y)
        if m.sum() >= nmin:
            out[i] = np.median(y[m])
    return out


def edges(c):
    c = np.asarray(c, float)
    d = np.diff(c)
    return np.r_[c[0] - d[0] / 2, c[:-1] + d / 2, c[-1] + d[-1] / 2]
