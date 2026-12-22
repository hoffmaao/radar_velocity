"""Where the survey is: a true-scale nested zoom from Antarctica to the four 2022 lines.

  (a) Antarctica and (b) the Ross Island region, LIMA; (c) the
  neighbourhood and (d) the survey, REMA 10 m hillshade, with the main
  pass of each line, the MEaSUREs grounding line and the ApRES site used
  in the paper. Each black box is the frame of the next panel, at true
  scale. White dot: line start; black dot: line end, as on the sections.

Rasters: data/gis/locator_rasters.npz, crops of the LIMA mosaic and the
REMA v2 browse tile 17_33 (make them again with --crop LIMA.tif REMA.tif).
Writes figs/EAGER_2022_survey_locator.{png,pdf}. Morrow et al. (2026) style.
    ~/micromamba/envs/figure-tutorials/bin/python scripts/figures/survey_locator.py
"""
import os
import sys

import numpy as np
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import ConnectionPatch, Rectangle
from matplotlib.patheffects import Normal, Stroke
from pyproj import Transformer
from scipy.io import loadmat

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import grounding_line as gl  # noqa: E402
import paperstyle as ps  # noqa: E402

RASTERS = os.path.join(gl.ROOT, "data", "gis", "locator_rasters.npz")
CENTRE = (276.45, -1315.75)                             # km, EPSG:3031
D_EXT = (274.75, 278.15, -1318.75, -1312.75)            # panel d [km]
C_HALF, B_HALF = 15.0, 200.0                            # half widths of c and b [km]
SITES = ("GA04",)


def square(half):
    return (CENTRE[0] - half, CENTRE[0] + half, CENTRE[1] - half, CENTRE[1] + half)


def crop(lima, rema):
    import json
    import geopandas as gpd
    import rasterio
    from rasterio.windows import from_bounds
    out = {}
    with rasterio.open(lima) as r:
        out["a"] = r.read(out_shape=(3, r.height // 20, r.width // 20)).transpose(1, 2, 0)
        out["a_ext"] = np.array([r.bounds.left, r.bounds.right, r.bounds.bottom, r.bounds.top]) / 1e3
        e = square(B_HALF)
        out["b"] = r.read(window=from_bounds(e[0] * 1e3, e[2] * 1e3, e[1] * 1e3, e[3] * 1e3, r.transform), out_shape=(3, 900, 900)).transpose(1, 2, 0)
    with rasterio.open(rema) as r:
        for k, e, step in (("c", square(C_HALF), 3), ("d", D_EXT, 1)):
            w = from_bounds(e[0] * 1e3, e[2] * 1e3, e[1] * 1e3, e[3] * 1e3, r.transform)
            out[k] = r.read(1, window=w, out_shape=(int(w.height / step), int(w.width / step)))
    e = square(C_HALF)
    g = gpd.read_file(os.path.expanduser("~/data/NSIDC-0709_2-20250807_021235/GroundingLine_Antarctica_v02.shp"))
    g = g.to_crs(3031) if g.crs is not None else g
    g = g.clip((e[0] * 1e3 - 5e3, e[2] * 1e3 - 5e3, e[1] * 1e3 + 5e3, e[3] * 1e3 + 5e3)).boundary if g.geom_type.iloc[0].endswith("Polygon") else \
        g.clip((e[0] * 1e3 - 5e3, e[2] * 1e3 - 5e3, e[1] * 1e3 + 5e3, e[3] * 1e3 + 5e3))
    parts = [q for geom in g.geometry for q in getattr(geom, "geoms", [geom])]
    out["gl"] = np.vstack([np.vstack([np.asarray(q.coords)[:, :2] / 1e3, [[np.nan] * 2]]) for q in parts])
    np.savez_compressed(RASTERS, **out)
    print("wrote", RASTERS, json.dumps({k: list(v.shape) for k, v in out.items()}))


def shade(img):
    """Hillshade in light greys, so what is drawn over it stands out."""
    v = img.astype(float)
    v[v == 0] = np.nan
    lo, hi = np.nanpercentile(v, [2, 98])
    return np.nan_to_num(0.55 + 0.42 * np.clip((v - lo) / (hi - lo), 0, 1), nan=1.0)


def main():
    R = np.load(RASTERS)
    D = loadmat(os.path.join(gl.FIGS, "flexure_fit_cats.mat"), squeeze_me=True, struct_as_record=False)["D"]
    tr = Transformer.from_crs(4326, 3031, always_xy=True)
    ps.apply()
    W, H = ps.WIDTH * 0.84, 10.2
    fig = plt.figure(figsize=(W, H))
    hd = 8.35                                             # height of panel d [in]
    wd = hd * (D_EXT[1] - D_EXT[0]) / (D_EXT[3] - D_EXT[2])
    s = 2.45                                              # side of the locators [in]
    y0 = 0.75
    pos = lambda x, y, w, h: [x / W, y / H, w / W, h / H]        # noqa: E731
    gap = (hd - 3 * s) / 2
    axs = [fig.add_axes(pos(0.8, y0 + k * (s + gap), s, s)) for k in (2, 1, 0)] + [fig.add_axes(pos(W - wd - 0.15, y0, wd, hd))]
    half = (R["a_ext"][1] - R["a_ext"][0]) / 2
    mid = (R["a_ext"][2] + R["a_ext"][3]) / 2
    exts = [(R["a_ext"][0], R["a_ext"][1], mid - half, mid + half), square(B_HALF), square(C_HALF), D_EXT]
    axs[0].set_facecolor("black")
    axs[0].imshow(R["a"], extent=R["a_ext"], interpolation="bilinear")
    axs[1].imshow(R["b"], extent=exts[1], interpolation="bilinear")
    for ax, k in zip(axs[2:], "cd"):
        ax.imshow(shade(R[k]), extent=exts["abcd".index(k)], cmap="gray", vmin=0, vmax=1, interpolation="bilinear")
        ax.plot(*R["gl"].T, color=ps.BLACK, lw=2.4 if k == "d" else 1.6, zorder=3)
    for line in np.atleast_1d(D.lines):
        n = str(line.name).split("_")[-1]
        x, y = tr.transform(np.asarray(line.lon_full, float), np.asarray(line.lat_full, float))
        axs[3].plot(x / 1e3, y / 1e3, color=ps.LINE_COLOR[n], lw=ps.LW + 0.6, zorder=4)
        axs[3].plot(x[0] / 1e3, y[0] / 1e3, zorder=6, **ps.LINE_START)
        axs[3].plot(x[-1] / 1e3, y[-1] / 1e3, zorder=6, **ps.LINE_END)
    for row in open(os.path.join(gl.ROOT, "data", "gis", "McM_GNSS_ApRES.txt")):
        p = row.split()
        if p and p[0] in SITES:
            x, y = tr.transform(float(p[2]), float(p[1]))
            axs[3].plot(x / 1e3, y / 1e3, marker="*", ms=19, color="white", ls="none", mec=ps.BLACK, mew=1.2, zorder=7)
    for ax, e, nxt in zip(axs, exts, exts[1:] + [None]):
        ax.set_xlim(e[0], e[1]); ax.set_ylim(e[2], e[3])
        ax.set_aspect("equal")
        if nxt:
            for lw, c in ((4.6, "white"), (2.0, ps.BLACK)):
                ax.add_patch(Rectangle((nxt[0], nxt[2]), nxt[1] - nxt[0], nxt[3] - nxt[2], fill=False, ec=c, lw=lw, zorder=5))
    for a, b, e in ((axs[0], axs[1], exts[1]), (axs[1], axs[2], exts[2])):
        for k in (0, 1):
            fig.add_artist(ConnectionPatch((e[k], e[2]), (k, 1), "data", "axes fraction", axesA=a, axesB=b, color=ps.BLACK, lw=1.1,
                                           path_effects=[Stroke(linewidth=2.8, foreground="white"), Normal()]))    # the white shows it over the ocean
    for ax, km, c, up in zip(axs[:3], (1000, 100, 10), ("white", ps.BLACK, ps.BLACK), (0.07, 0.85, 0.07)):     # b: clear of the connector
        ax.set_xticks([]); ax.set_yticks([])
        e = (ax.get_xlim(), ax.get_ylim())
        x0, yb, w = e[0][0] + 0.07 * np.ptp(e[0]), e[1][0] + up * np.ptp(e[1]), np.ptp(e[1])
        ax.plot([x0, x0 + km], [yb, yb], color=c, lw=3, solid_capstyle="butt", zorder=6)
        ax.text(x0 + km / 2, yb + 0.03 * w, "%d km" % km, color=c, ha="center", va="bottom", fontsize=13, zorder=6)
    axs[3].set_xticks(np.arange(275, 278.1, 1)); axs[3].set_yticks(np.arange(-1318, -1312.9, 1))
    axs[3].set_xlabel("Easting [km]"); axs[3].set_ylabel("Northing [km]")
    ps.grid(axs[3])
    for ax, l in zip(axs, "abcd"):
        ps.letter_above(ax, l, dx=-0.3, dy=-0.12) if l != "d" else ps.letter_above(ax, l)
    h = [Line2D([], [], color=ps.LINE_COLOR[n], lw=ps.LW + 0.6, label="Line " + n) for n in ("GL1", "GL2", "GL3", "GL4")]
    h += [Line2D([], [], label="Line start", **ps.LINE_START), Line2D([], [], label="Line end", **ps.LINE_END),
          Line2D([], [], color=ps.BLACK, lw=2.4, label="Grounding line"),
          Line2D([], [], marker="*", ms=16, color="white", ls="none", mec=ps.BLACK, mew=1.2, label="ApRES at GA04")]
    ps.key(fig, h, ncol=4)
    print(ps.save_checked(fig, os.path.join(gl.FIGS, "EAGER_2022_survey_locator"), pad_inches=0.25))   # room for the letters' circles, which the tight crop ignores


if __name__ == "__main__":
    if "--crop" in sys.argv[1:]:
        crop(*sys.argv[2:4])
    main()
