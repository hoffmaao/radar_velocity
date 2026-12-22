"""Distance along a 2022 survey line from where it crosses the mapped grounding line.

The along-line axis of every profile figure. crossing(line) is the crossing
of the MEaSUREs grounding line (data/EAGER_2022_grounding_line.csv, which
also holds the InSAR one, 110-170 m further landward) on the line's x_sea
axis, the axis of the stacks and fits; distance(line, lat, lon) is the
distance in km of any position on the line, seaward positive.
"""
import csv
import os
from functools import lru_cache

import numpy as np
from pyproj import Transformer
from scipy.io import loadmat

ROOT = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
FIGS = os.environ.get("RADAR_VELOCITY_FIGS", os.path.join(ROOT, "figs"))
AXIS_LABEL = "Distance from the grounding line [km]"
_TO_PS = Transformer.from_crs(4326, 3031, always_xy=True)


@lru_cache(None)
def _crossings():
    rows = [r for r in open(os.path.join(ROOT, "data", "EAGER_2022_grounding_line.csv")) if not r.startswith("#")]
    return {r["line"]: float(r["measures"]) for r in csv.DictReader(rows)}


def crossing(line):
    """Where the line crosses the grounding line, on its x_sea axis [m]."""
    return _crossings()[line]


@lru_cache(None)
def _track(line):
    D = loadmat(os.path.join(FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    o = next(q for q in np.atleast_1d(D.lines) if str(q.name).endswith(line))
    x, y = _TO_PS.transform(np.asarray(o.lon_full, float), np.asarray(o.lat_full, float))
    s = o.x_flip_sign * (np.asarray(o.along_full, float) - o.x_flip_ref)
    ok = np.isfinite(x + y + s)
    return x[ok], y[ok], s[ok]


def distance(line, lat, lon):
    """Distance [km] from the grounding line, along the line, of positions on (or beside) it."""
    x, y, s = _track(line)
    px, py = _TO_PS.transform(np.atleast_1d(np.asarray(lon, float)), np.atleast_1d(np.asarray(lat, float)))
    i = np.array([np.argmin(np.hypot(x - a, y - b)) for a, b in zip(px, py)])
    return (s[i] - crossing(line)) / 1e3
