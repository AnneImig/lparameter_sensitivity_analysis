# -*- coding: utf-8 -*-
"""
Fig. S2 (Text S2.3): effective-saturation profiles of the 1 m columns at 100 mm/yr computed with
(a) HYDRUS-1D (data/HYDRUS_profiles/, written by export_hydrus_profiles.py) and
(b) COMSOL Multiphysics (data/Output_tables/*_100_Seff_lambda_*.csv, as in Fig. 3a).

Same style as Fig. 3 (colours keyed to l, line styles to soil). Sand has no HYDRUS-1D runs for l = -0.5,
0.5 and 1, which did not converge.

    python figS2_hydrus_comsol.py      -> ../results/figS2_hydrus_comsol.png
"""
import os

import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import pandas as pd

from fig3_comsol import CM, DATA, FIGS, LABEL, LS, L_VALS, SOILS, TABLES, lcol, ps

HYDRUS = os.path.join(DATA, 'HYDRUS_profiles')


def profiles(model, soil, l):
    """(S_e, depth in m, negative downwards) of one run, or None if there is no run."""
    if model == 'hydrus':
        path = os.path.join(HYDRUS, f'{soil}_100_Seff_HYDRUS_lambda_{l:g}.csv')
        if not os.path.exists(path):
            return None
        d = pd.read_csv(path)
        return d['Se'], d['depth_m']
    d = pd.read_csv(os.path.join(TABLES, f'{soil}_100_Seff_lambda_{l:g}.csv'), skiprows=8, header=None)
    return d.iloc[:, 1], d.iloc[:, 0] - 1


def panel(ax, model, label):
    for soil in SOILS:
        for l in L_VALS:
            p = profiles(model, soil, l)
            if p is not None:
                ax.plot(*p, lw=1.3, ls=LS[soil], color=lcol(l), zorder=3)
    ax.set(xlim=(0, 1), ylim=(-1, 0), xlabel=r'Effective saturation $S_e$ [–]')
    ax.grid(True, lw=0.5); ax.set_axisbelow(True)
    ps.panel_title(ax, label)


def main():
    fig, (a, b) = plt.subplots(1, 2, figsize=(17 * CM, 7.5 * CM), sharey=True, gridspec_kw={'wspace': 0.12})
    panel(a, 'hydrus', '(a) HYDRUS-1D')
    panel(b, 'comsol', '(b) COMSOL Multiphysics')
    a.set_ylabel('Depth [m]')
    l_h = [mlines.Line2D([], [], color=lcol(l), lw=1.5, label=f'{l:g}'.replace('-', '\u2212')) for l in L_VALS]
    b.legend(handles=l_h, title='$l$ [–]', ncols=3, loc='upper center', bbox_to_anchor=(0.56, 0.93),
             framealpha=0.95, columnspacing=0.6, handlelength=1.1, handletextpad=0.4, borderpad=0.4)
    soil_h = [mlines.Line2D([], [], color='black', ls=LS[s], lw=1.3, label=LABEL[s]) for s in SOILS]
    a.legend(handles=soil_h, loc='lower left', framealpha=0.95, handlelength=1.8, handletextpad=0.4,
             borderpad=0.4)
    os.makedirs(FIGS, exist_ok=True)
    ps.save(fig, os.path.join(FIGS, 'figS2_hydrus_comsol.png'), ps.SI_CM)


if __name__ == '__main__':
    main()
