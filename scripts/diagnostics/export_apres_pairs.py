#!/usr/bin/env python3
"""Export the ApRES pair archive for the joint flexure sampler (flexure_hmc.m).

For each ApRES site, every pair's column change dh(z) relative to the
surface (fine_dh_m) and its error (fine_dhe_m), interpolated onto one
TRUE-depth grid, with the pair's CATS2008 tide difference at the site and
its interval:

    t1, t2   UTC seconds since 1970
    dt       pair interval [days]
    dT       CATS2008 tide at t2 minus at t1, at the site [m]
    z        true depth grid [m] (ApRES ranges mapped through the radar's
             firn column, scripts/figures/apres_radar_depth.firn_to_true,
             so ApRES and radar share one depth axis)
    DH, DHE  npair x nz column change and its error [m]
    x, y     site position, EPSG:3031 [m]

The pair archive (~/projects/EAGER_ApRES/results/<site>/pairs/*.npz) is
local-only, which is why this is a Python export rather than a step in the
MATLAB driver. Writes figs/apres_pairs.mat.

Run from the repo root:  python3 scripts/diagnostics/export_apres_pairs.py
"""
import csv
import glob
import os
import sys
from datetime import datetime, timezone

import numpy as np
from scipy.io import savemat

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
sys.path.insert(0, os.path.join(ROOT, "scripts", "figures"))
from apres_radar_depth import firn_to_true, APRES, TIDE_CSV   # noqa: E402

SITES = ["GA01", "GA04", "GA05", "GA10"]
Z = np.arange(40.0, 230.0 + 1e-9, 10.0)          # true depth [m]
XY = os.path.join(ROOT, "data", "gis", "eastwind_2022_2023_apres_xy.txt")


def utc_seconds(s):
    t = datetime.fromisoformat(str(s).replace(" ", "T"))
    if t.tzinfo is None:
        t = t.replace(tzinfo=timezone.utc)
    return t.timestamp()


def site_tide(site):
    rows = [l for l in open(TIDE_CSV) if not l.startswith("#")]
    rec = list(csv.DictReader(rows))                  # carries an ISO time column too
    dn = np.array([float(r["datenum"]) for r in rec])
    h = np.array([float(r[site]) for r in rec])
    sec = (dn - 719529.0) * 86400.0                  # MATLAB datenum -> UTC s
    return lambda t: np.interp(t, sec, h, left=np.nan, right=np.nan)


def main():
    xy = {}
    for line in open(XY):
        p = line.split()
        if len(p) >= 3:
            xy[p[2]] = (float(p[0]), float(p[1]))
    to_true = firn_to_true()
    out = {}
    for s in SITES:
        fs = sorted(glob.glob(os.path.join(APRES, s, "pairs", "*.npz")))
        if not fs or s not in xy:
            print(f"{s}: no pairs or no position, skipped")
            continue
        tide = site_tide(s)
        T1, T2, DT, DTT, DH, DHE = [], [], [], [], [], []
        for f in fs:
            d = np.load(f)
            t1, t2 = utc_seconds(d["t1"]), utc_seconds(d["t2"])
            dT = tide(t2) - tide(t1)
            z = to_true(np.asarray(d["fine_range_m"], float))
            y = np.asarray(d["fine_dh_m"], float)
            e = np.asarray(d["fine_dhe_m"], float)
            ok = np.isfinite(z) & np.isfinite(y) & np.isfinite(e) & (e > 0)
            if ok.sum() < 20 or not np.isfinite(dT):
                continue
            o = np.argsort(z[ok])
            DH.append(np.interp(Z, z[ok][o], y[ok][o], left=np.nan, right=np.nan))
            DHE.append(np.interp(Z, z[ok][o], e[ok][o], left=np.nan, right=np.nan))
            T1.append(t1); T2.append(t2); DT.append(float(d["dt_days"])); DTT.append(dT)
        if not DH:
            print(f"{s}: no usable pairs")
            continue
        out[s] = {"t1": np.array(T1), "t2": np.array(T2), "dt": np.array(DT), "dT": np.array(DTT),
                  "z": Z, "DH": np.array(DH), "DHE": np.array(DHE), "x": xy[s][0], "y": xy[s][1]}
        print(f"{s}: {len(DH)} pairs, intervals {min(DT):.3f}-{max(DT):.2f} d, "
              f"tide differences {np.nanmin(DTT):+.3f} to {np.nanmax(DTT):+.3f} m")
    fn = os.path.join(ROOT, "figs", "apres_pairs.mat")
    savemat(fn, {"A": out}, do_compression=True)
    print(f"wrote {fn}")


if __name__ == "__main__":
    main()
