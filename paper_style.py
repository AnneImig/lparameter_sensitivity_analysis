# -*- coding: utf-8 -*-
"""
Shared figure style of the paper, so that all figures print with the same fonts and font sizes.

Every figure is drawn at its printed width (MAIN_CM in the manuscript, SI_CM in the supplement) and saved with
save(), which rescales the figure until the saved image has exactly that width. Font sizes in points are then
the sizes in print. Use in a figure script with

    import sys; sys.path.insert(0, <repository root>)
    import paper_style as ps
"""
import io

import matplotlib as mpl
from PIL import Image

CM = 1 / 2.54
MAIN_CM = 17.0      # full page width, manuscript figures
SI_CM = 16.0        # supplement figures
DPI = 300

PANEL = 11          # panel titles: "(a) Ly1: sandy gravel"
LABEL = 9           # axis labels
TICK = 8            # tick labels
SMALL = 8           # legends, annotations
TINY = 7            # dense annotations (corner-plot correlations, study names)

LY = {'ly1': 'Ly1: sandy gravel', 'ly2': 'Ly2: clayey sandy silt',
      'Ly1': 'Ly1: sandy gravel', 'Ly2': 'Ly2: clayey sandy silt'}

mpl.rcParams.update({
    'font.family': 'sans-serif', 'font.sans-serif': ['DejaVu Sans'], 'mathtext.fontset': 'dejavusans',
    'font.size': SMALL, 'axes.labelsize': LABEL, 'axes.titlesize': PANEL, 'xtick.labelsize': TICK,
    'ytick.labelsize': TICK, 'legend.fontsize': SMALL, 'legend.title_fontsize': SMALL,
    'axes.edgecolor': 'black', 'axes.labelcolor': 'black', 'xtick.color': 'black', 'ytick.color': 'black',
    'axes.linewidth': 0.8, 'figure.dpi': 100, 'savefig.dpi': DPI, 'savefig.facecolor': 'white',
})


def panel_title(ax, text):
    """Panel title at the top left, as "(a) Ly1: sandy gravel"."""
    ax.set_title(text, loc='left', fontsize=PANEL, pad=5)


def save(fig, path, width_cm, **kw):
    """Save fig so that the image is width_cm wide (bbox_inches='tight' crops margins, so rescale and redraw)."""
    kw.setdefault('bbox_inches', 'tight')
    kw.setdefault('dpi', DPI)
    for _ in range(8):
        buf = io.BytesIO()
        fig.savefig(buf, format='png', **kw)
        w = Image.open(buf).size[0] / kw['dpi'] * 2.54
        if abs(w - width_cm) < 0.05:
            break
        sx, sy = fig.get_size_inches()
        f = width_cm / w
        fig.set_size_inches(sx * f, sy * f)
    fig.savefig(path, **kw)
    print(f'wrote {path} ({w:.1f} cm wide)')
