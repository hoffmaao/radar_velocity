"""Paper figures in the aquipack style (Morrow, Ghelichkhan & Kramer 2026).

The style of that paper's figures (github.com/sghelichkhani/morrow2026),
adapted from multipass-greenland's scripts/figures/paperstyle.py so that
this repo's figures sit in the same manuscript family without importing
another repo's package. New figure scripts use this module; grl_style.py
is the older AGU print-size style that the figures not yet converted
still use.

- Times everywhere, text and math (STIX), at the paper's sizes on its
  ~12 in canvas (printed at ~0.56 of that width): 15 pt text, 17 pt axis
  labels, 13 pt ticks; curves LW wide;
- a closed black frame on all four sides with a light grid behind the
  data (grid); reference lines grey and dashed (REFERENCE);
- panel letters a, b, ... lower case in a light-grey circle above each
  panel's top-left corner (letter_above);
- no text, legend or note inside the axes: one key for the figure in a
  row above the panels (key, or panel_key over a panel whose marks
  differ), and the caption carries the rest;
- filled markers outlined in black (OUTLINE);
- smooth fields in discrete bands of a GMT/crameri colour table
  (discrete, gmt_cmap), with limits not tight around the values;
- the two ends of a line drawn on a map marked with different dots
  (LINE_START white, LINE_END black), and the same dots at the same ends
  of its depth-distance sections;
- output with no timestamps (save), so an unchanged figure regenerates
  byte-identical.

The colour grammar: one meaning per colour in every figure, so that a
reader who has learnt a colour in one figure can read it in the next.
The roles here are what was measured:

- NULL, red: pairs flown within one season (hours to a day apart) pushed
  through the interannual chain, over which the ice does not deform
  measurably, so what they show is the floor of the measurement;
- RADAR, blue: what the radar measures of the ice, in either regime - the
  tidal (elastic) response from the days-apart pairs and the interannual
  (viscous, firn) rates from the pairs a season apart; where one panel
  shows both stages of the interannual measurement the phase-refined
  (fine) one is RADAR and the range-bin (coarse) one is COARSE, cyan;
- INDEPENDENT, orange: what the radar is tested against: the ApRES sites,
  the GNSS, the tide model;
- GEOMETRY, green: where the passes went: cross-track separations;
- FIT, black: fitted and expected lines; OUT, grey: marks left out.

Several series of one kind (the survey lines, pairs, sites) take SERIES in
order. Colour-blind readers cannot tell GEOMETRY green from INDEPENDENT
orange or from NULL red, nor PURPLE from BLUE, so those pairs never
share a panel; SERIES and every other pairing of the roles pass.
"""
import os

import numpy as np

#: Canvas width (in) of the paper's full-width figures.
WIDTH = 12.0
#: Discrete colour bands for smooth fields (the paper's N_LEVELS).
N_LEVELS = 10
#: Series colours of the paper's line plots, in its order.
RED, BLUE, GREEN, BLACK = '#d62728', '#1f77b4', '#2ca02c', '#000000'
#: The rest of the paper's palette (matplotlib's tab10, as its
#: parallel_scaling/plot_results.py uses it) and tab20's light orange.
ORANGE, PURPLE, BROWN, PINK, GREY, OLIVE, CYAN = ('#ff7f0e', '#9467bd', '#8c564b', '#e377c2',
                                                  '#7f7f7f', '#bcbd22', '#17becf')
LIGHT_ORANGE = '#ffbb78'
#: The colour grammar (module docstring): same-season null pairs; the radar's
#: measurement of the ice; its range-bin (coarse) stage where both stages
#: share a panel; the independent measurements; the passes' geometry; fitted
#: lines; left-out marks.
NULL, RADAR, COARSE, INDEPENDENT, GEOMETRY, FIT, OUT = RED, BLUE, CYAN, ORANGE, GREEN, BLACK, '0.5'
#: Shaded bands (an error band about a line).
BAND = '#dcdcdc'
#: Several series of one kind, in this order; any two pass the colour-blind
#: checks (dataviz validate_palette --pairs all). A fifth series is BLACK;
#: beyond that, line style or marker carries the rest.
SERIES = (BLUE, ORANGE, CYAN, RED)
#: The four 2022 Windless Bight lines, wherever a figure shows more than one.
LINE_COLOR = dict(zip(('GL1', 'GL2', 'GL3', 'GL4'), SERIES))
LINE_MARKER = dict(zip(('GL1', 'GL2', 'GL3', 'GL4'), ('o', 'D', '^', 's')))
#: Line width of the paper's curves.
LW = 1.9
#: Outline of a filled marker (plot keywords).
OUTLINE = dict(mec=BLACK, mew=0.6)
#: The two ends of a study line, the same dots on the map (Fig. 1) and on its
#: depth-distance sections (radargrams, layers, strain), so a reader can match
#: them and read the line's direction: its start (0 km) in a white dot, its
#: end in a black one. White against black passes every colour-blind check
#: and stands out on the blue lines, the grey echograms and the strain fields.
LINE_START = dict(marker='o', ms=9, mfc='white', mec=BLACK, mew=1.6, ls='none')
LINE_END = dict(marker='o', ms=9, mfc=BLACK, mec='white', mew=1.6, ls='none')
#: The paper's reference lines.
REFERENCE = dict(ls='--', color='gray', lw=1.1, alpha=0.6)

RC = {
    'font.family': 'serif',
    'font.serif': ['Times New Roman', 'Times', 'DejaVu Serif'],
    'mathtext.fontset': 'stix',
    'font.size': 15, 'axes.titlesize': 17, 'axes.labelsize': 17,
    'legend.fontsize': 15, 'xtick.labelsize': 13, 'ytick.labelsize': 13,
    'pdf.fonttype': 42, 'ps.fonttype': 42,      # editable text in the PDF
}

LETTER_BOX = dict(boxstyle='circle,pad=0.3', facecolor='lightgrey',
                  edgecolor='black')
ROW_BOX = dict(boxstyle='round,pad=0.4', facecolor='lightyellow',
               edgecolor='black')

# PDF and PNG take different metadata keys for the same thing
_PDF_METADATA = {'CreationDate': None, 'Producer': None, 'Creator': None}
_PNG_METADATA = {'Software': ''}

#: Panel letters are lower case throughout the paper (user, 2026-12-05);
#: panel_letter and letter_above lower-case whatever they are given.
LETTERS = 'abcdefghijklmnopqrstuvwxyz'


def apply():
    """Set the paper's rcParams (call before making figures)."""
    import matplotlib
    matplotlib.rcParams.update(RC)


def limits(a, vmin=None, vmax=None, pct=(2.0, 98.0), symmetric=False):
    """Robust colour limits: the pct percentiles of the finite values,
    symmetric about zero for a signed quantity; vmin/vmax win."""
    if vmin is not None and vmax is not None:
        return vmin, vmax
    finite = np.asarray(a, float)
    finite = finite[np.isfinite(finite)]
    if finite.size == 0:
        return (-1.0, 1.0)
    lo, hi = np.percentile(finite, pct)
    if symmetric:
        m = max(abs(lo), abs(hi)) or 1.0
        lo, hi = -m, m
    return (lo if vmin is None else vmin, hi if vmax is None else vmax)


def gmt_share():
    """GMT's share directory: $GMT_SHAREDIR, else the active environment's
    share/gmt (conda-forge's gmt, which PyGMT uses)."""
    d = os.environ.get('GMT_SHAREDIR')
    if d and os.path.isdir(d):
        return d
    import sys
    d = os.path.join(sys.prefix, 'share', 'gmt')
    if os.path.isdir(d):
        return d
    raise FileNotFoundError('No GMT share directory: set GMT_SHAREDIR or run in '
                            'an environment with conda-forge gmt (figure-tutorials).')


def read_cpt(path):
    """The colours of a GMT .cpt (z0 R/G/B z1 R/G/B lines), as an (n, 3)
    array in 0..1 at the segment starts plus the last end."""
    cols = []
    last = None
    for line in open(path):
        s = line.strip()
        if not s or s[0] in '#BFN':
            continue
        p = s.replace('\t', ' ').split()
        if len(p) < 4:
            continue
        c0 = [float(v) for v in p[1].split('/')]
        c1 = [float(v) for v in p[3].split('/')]
        cols.append(c0)
        last = c1
    if last is not None:
        cols.append(last)
    a = np.asarray(cols, float)
    if a.max() > 1.0:
        a = a / 255.0
    return a


def gmt_cmap(name, n=None):
    """GMT's scientific colour table name (vik, vikO, ...) as a matplotlib
    colormap, continuous, or in n bands."""
    from matplotlib.colors import LinearSegmentedColormap, ListedColormap
    share = gmt_share()
    for sub in ('SCM', ''):
        path = os.path.join(share, 'cpt', sub, name + '.cpt')
        if os.path.isfile(path):
            break
    else:
        raise FileNotFoundError('GMT has no colour table %s' % name)
    c = read_cpt(path)
    cmap = LinearSegmentedColormap.from_list(name, c, N=256)
    if n:
        return ListedColormap(cmap(np.linspace(0, 1, n)), name='%s_%d' % (name, n))
    return cmap


def discrete(cmap, n=N_LEVELS):
    """cmap in n bands (the paper's smooth fields); a name is a GMT table."""
    if isinstance(cmap, str):
        return gmt_cmap(cmap, n)
    from matplotlib.colors import ListedColormap
    return ListedColormap(cmap(np.linspace(0, 1, n)))


def grid(ax):
    """The paper's light grid behind the data, on the major ticks and the
    minor ticks of a log axis (minor ticks are off on a linear axis); the
    frame stays closed on all four sides."""
    ax.grid(True, which='both', alpha=0.3)
    ax.set_axisbelow(True)


def panel_letter(ax, letter, x=0.035, y=0.86, fontsize=15):
    """Lower-case panel letter in a light-grey circle, top left, in axes
    fractions. The paper's figures put it above the axes (letter_above)."""
    ax.text(x, y, letter.lower(), transform=ax.transAxes, ha='center', va='center',
            fontsize=fontsize, zorder=7, bbox=LETTER_BOX)


def letter_above(ax, letter, dx=-0.10, dy=0.20, fontsize=15):
    """The paper's panel letter: in a light-grey circle dx, dy inches from
    the axes' top-left corner, above it and off the data. Being in inches
    it sits alike over a short and a tall panel, and it moves with the
    axes through any later change of the layout."""
    from matplotlib.transforms import ScaledTranslation
    tr = ax.transAxes + ScaledTranslation(dx, dy, ax.figure.dpi_scale_trans)
    return ax.text(0, 1, letter.lower(), transform=tr, ha='center', va='center',
                   fontsize=fontsize, zorder=7, bbox=LETTER_BOX)


def _across(handles, labels, ncol):
    """Handles (and labels) in the order that makes matplotlib's column by
    column fill read across the rows; blank entries pad the last row."""
    from matplotlib.lines import Line2D
    n = len(handles)
    nrow = -(-n // ncol)
    h = list(handles) + [Line2D([], [], ls='none', label=' ')] * (nrow * ncol - n)
    order = [r * ncol + c for c in range(ncol) for r in range(nrow)]
    lab = None if labels is None else [(list(labels) + [' '] * (nrow * ncol - n))[k] for k in order]
    return [h[k] for k in order], lab


def _key_kw(handles, labels, ncol, across, fontsize, kw):
    """The keyword arguments of the paper's frameless keys."""
    ncol = ncol or len(handles)
    if across and ncol < len(handles):
        handles, labels = _across(handles, labels, ncol)
    out = dict(dict(handlelength=2.4, columnspacing=1.6, handletextpad=0.5), **kw)
    out.update(handles=list(handles), ncol=ncol, fontsize=fontsize, frameon=False)
    if labels is not None:
        out['labels'] = list(labels)
    return out


def key(fig, handles, y=0.995, ncol=None, fontsize=13, over=None, across=True, labels=None, **kw):
    """The figure's one key: a frameless row above the panels, or ncol
    columns of rows that read across (across=False keeps the handles'
    column by column order, for keys grouped in columns). over= axes
    centres it on those panels rather than on the canvas: call it once the
    layout is final."""
    x = 0.5
    if over is not None:
        boxes = [a.get_position() for a in np.atleast_1d(over)]
        x = 0.5 * (min(b.x0 for b in boxes) + max(b.x1 for b in boxes))
    return fig.legend(loc='upper center', bbox_to_anchor=(x, y),
                      **_key_kw(handles, labels, ncol, across, fontsize, kw))


def panel_key(ax, handles, ncol=None, fontsize=13, across=True, labels=None, **kw):
    """A frameless key just above one panel, outside its axes, for a figure
    whose panels draw different marks; otherwise the figure has one key.
    loc= and bbox_to_anchor= move it, e.g. under the panel ('upper center',
    (0.5, 0.0)) where the figure's layout keeps the room there."""
    kw.setdefault('borderaxespad', 0.2)
    kw.setdefault('loc', 'lower center')
    kw.setdefault('bbox_to_anchor', (0.5, 1.0))
    return ax.legend(**_key_kw(handles, labels, ncol, across, fontsize, kw))


def row_label(ax, text, x=-0.09, fontsize=17):
    """Rotated row label in a light-yellow box outside the left edge."""
    ax.text(x, 0.5, text, transform=ax.transAxes, rotation=90, ha='center',
            va='center', fontsize=fontsize, bbox=ROW_BOX)


def note(ax, text, x, y, fontsize=13, **kw):
    """A note in the paper's light-yellow box, axes coordinates."""
    kw.setdefault('ha', 'center')
    kw.setdefault('va', 'center')
    ax.text(x, y, text, transform=ax.transAxes, fontsize=fontsize,
            bbox=ROW_BOX, zorder=7, **kw)


def row_colorbar(fig, mappable, axes_right, label, frac=0.84, width=0.014,
                 gap=0.012):
    """One vertical colour bar beside the right-most axes of a row,
    slightly shorter than it (the paper's 0.84)."""
    p = axes_right.get_position()
    h = frac * p.height
    cax = fig.add_axes([p.x1 + gap, p.y0 + 0.5 * (p.height - h), width, h])
    cb = fig.colorbar(mappable, cax=cax)
    cb.set_label(label, rotation=90, fontsize=17, labelpad=10)
    cb.ax.tick_params(labelsize=12)
    return cb


def power_of_ten(values):
    """k with the finite |values| below 10^(k+1): the scale an axis label
    names ('[10^{-4} yr^{-1}]') instead of an offset exponent."""
    v = np.abs(np.asarray(values, float))
    v = v[np.isfinite(v) & (v > 0)]
    if v.size == 0:
        return 0
    return int(np.floor(np.log10(np.max(v))))


def save(fig, stem, pad_inches=0.1):
    """stem.pdf and stem.png (150 dpi), tight, with no timestamps;
    returns both paths."""
    out = (stem + '.pdf', stem + '.png')
    fig.savefig(out[0], bbox_inches='tight', pad_inches=pad_inches,
                metadata=dict(_PDF_METADATA))
    fig.savefig(out[1], bbox_inches='tight', pad_inches=pad_inches,
                metadata=dict(_PNG_METADATA), dpi=150)
    return out


def overlaps(fig, shrink=1.0):
    """The pairs of things on the canvas that overlap: any two of the texts
    (axis labels, tick labels, panel letters with their circles), the keys
    and the colour bars, or one of those and a panel's frame. An empty
    list is a clean layout; each entry names the two things. shrink is
    the pixels taken off every box so that touching does not count."""
    from matplotlib.legend import Legend
    from matplotlib.text import Text
    fig.canvas.draw()
    r = fig.canvas.get_renderer()
    legends = fig.findobj(Legend)
    in_legend = {id(t) for lg in legends for t in lg.findobj(Text)}
    # tick labels of ticks outside the view are never drawn
    hidden = set()
    for ax in fig.axes:
        for axis, (lo, hi) in ((ax.xaxis, sorted(ax.get_xlim())), (ax.yaxis, sorted(ax.get_ylim()))):
            pad = 1e-9 * (hi - lo)
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if not lo - pad <= tick.get_loc() <= hi + pad:
                    hidden.update((id(tick.label1), id(tick.label2)))
    items = [('key: ' + ', '.join(t.get_text() for t in lg.get_texts())[:40], lg.get_window_extent(r), None)
             for lg in legends]
    for t in fig.findobj(Text):
        if id(t) in in_legend or id(t) in hidden or not t.get_visible() or not t.get_text().strip():
            continue
        patch = t.get_bbox_patch()
        box = (patch or t).get_window_extent(r)
        if box.width > 0 and box.height > 0:
            items.append(('text: ' + t.get_text().replace('\n', ' ')[:40], box, t.axes))
    frames = [('panel %d' % k, ax.get_window_extent(r), ax) for k, ax in enumerate(fig.axes)]

    def hit(a, b):
        return (min(a.x1, b.x1) - max(a.x0, b.x0) > 2 * shrink and
                min(a.y1, b.y1) - max(a.y0, b.y0) > 2 * shrink)
    out = []
    for i, (na, ba, _) in enumerate(items):
        for nb, bb, _ in items[i + 1:]:
            if hit(ba, bb):
                out.append((na, nb))
        for nf, bf, _ in frames:
            if hit(ba, bf):
                out.append((na, nf))
    for i, (na, ba, _) in enumerate(frames):
        for nb, bb, _ in frames[i + 1:]:
            if hit(ba, bb):
                out.append((na, nb))
    return out


def save_checked(fig, stem, **kw):
    """save, after printing every overlap of the layout (overlaps)."""
    found = overlaps(fig)
    for a, b in found:
        print('OVERLAP: %s  <->  %s' % (a, b))
    if not found:
        print('layout: no overlaps')
    return save(fig, stem, **kw)
