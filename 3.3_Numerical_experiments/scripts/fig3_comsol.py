# -*- coding: utf-8 -*-
"""
Figure 3 of the manuscript (Sect. 3.3) and Fig. S3 (Text S2.4): COMSOL numerical experiments for sand, silt loam
and clay.

Fig. 3:

(a) Effective saturation profiles for l from -4 to 4 at 100 mm/yr (data/Output_tables/*_100_Seff_lambda_*.csv).
(b) Hydraulic gradient against l at 100 and 500 mm/yr (data/lambda-gradH.xlsx),
    shown for l from -4 to 4.
Fig. S3:
(a) Unsaturated hydraulic conductivity K against effective saturation and
(b) K against pressure head, both from the van Genuchten-Mualem functions with the
    parameters of the COMSOL runs (data/Soil_params.xlsx), for l = -4, 0.5 and 4.
    At equal S_e the factor S_e^l shifts K by the same amount in every soil; at equal
    pressure head it does not, because S_e(h) differs between the soils.

"""
import os
import sys

import matplotlib as mpl
import matplotlib.lines as mlines
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__)))))
import paper_style as ps  # noqa: E402  shared fonts and sizes of all figures

HERE = os.path.dirname(os.path.abspath(__file__))
DATA = os.path.join(os.path.dirname(HERE), 'data')
TABLES = os.path.join(DATA, 'Output_tables')
FIGS = os.path.join(os.path.dirname(HERE), 'results')
XLSX = os.path.join(DATA, 'lambda-gradH.xlsx')
SOIL_XLSX = os.path.join(DATA, 'Soil_params.xlsx')

SOILS = ['Sand', 'Clay', 'Silt']
LS = {'Sand': '-', 'Clay': ':', 'Silt': '-.'}
# The COMSOL 'Silt' runs use the Rosetta silt loam class (data/Soil_params.xlsx), so label them as such.
SOIL_COL = {'Sand': 'Sand', 'Clay': 'Clay', 'Silt': 'Silt loam'}  # column names in Soil_params.xlsx
LABEL = {'Sand': 'Sand', 'Clay': 'Clay', 'Silt': 'Silt loam'}
L_VALS = [-4, -2, -1, -0.5, 0, 0.5, 1, 2, 4]
L_MAX = 4
K_L_VALS = [-4, 0.5, 4]  # l values shown in the conductivity panels (Fig. S3)
FLUX_COL = {100: '#1f1f1f', 500: '#9a9a9a'}
FLUX_MK = {100: 'o', 500: 's'}
CMAP = LinearSegmentedColormap.from_list('div_blue_red', ['#2a78d6', '#c3c2b7', '#e34948'])
CM = 1 / 2.54

mpl.rcParams.update({'grid.color': '#e1e0d9', 'mathtext.default': 'it'})


def load_blocks():
    """(flux in mm/yr, table of l and hydraulic gradient per soil) for each flux block of lambda-gradH.xlsx.

    The sheet's 'VZ total mass discharge {int1}' header is a mislabel from the COMSOL export: the values
    are (top(dl.H) - bot(dl.H)) / L, the hydraulic gradient, as in Output_tables/*_Q_gradH_lambda_*.csv.
    """
    raw = pd.read_excel(XLSX, sheet_name='Sheet1', header=None)
    rows = list(raw.index[raw[0] == 'lambda'])
    blocks = []
    for i, h in enumerate(rows):
        end = rows[i + 1] if i + 1 < len(rows) else len(raw)
        b = raw.loc[h + 1:end - 1]
        b = b[pd.to_numeric(b[0], errors='coerce').notna()]
        if b.empty:
            continue
        blocks.append((pd.to_numeric(b[1]).iloc[0],
                       pd.DataFrame({'lambda': pd.to_numeric(b[0]), 'gradH_sand': pd.to_numeric(b[2]),
                                     'gradH_silt': pd.to_numeric(b[3]), 'gradH_clay': pd.to_numeric(b[4])})))
    return blocks


def panel_label(ax, text):
    """Panel title as in the other figures, e.g. "(a) Effective saturation"."""
    ps.panel_title(ax, text)


def lcol(l):
    return CMAP((l - min(L_VALS)) / (max(L_VALS) - min(L_VALS)))


def panel_a(ax):
    for soil in SOILS:
        for l in L_VALS:
            d = pd.read_csv(os.path.join(TABLES, f'{soil}_100_Seff_lambda_{l:g}.csv'), skiprows=8, header=None)
            ax.plot(d.iloc[:, 1], d.iloc[:, 0] - 1, lw=1.3, ls=LS[soil], color=lcol(l), zorder=3)
    ax.set(xlim=(0, 1), ylim=(-1, 0), xlabel=r'Effective saturation $S_e$ [–]', ylabel='Depth [m]')
    ax.grid(True, lw=0.5); ax.set_axisbelow(True)
    h = [mlines.Line2D([], [], color=lcol(l), lw=1.5, label=f'{l:g}'.replace('-', '\u2212')) for l in L_VALS]
    ax.legend(handles=h, title='$l$ [–]', ncols=3, loc='upper center', bbox_to_anchor=(0.56, 0.93),
              framealpha=0.95, columnspacing=0.6, handlelength=1.1, handletextpad=0.4, borderpad=0.4)
    panel_label(ax, '(a) Effective saturation')


def panel_b(ax):
    for q, df in load_blocks():
        df = df[df['lambda'] <= L_MAX]
        for soil in SOILS:
            ax.plot(df['lambda'], df[f'gradH_{soil.lower()}'], ls=LS[soil], color=FLUX_COL[int(q)],
                    marker=FLUX_MK[int(q)], ms=3, lw=1.3, zorder=3)
    ax.axvline(0.5, color='red', ls='--', lw=1)
    ax.text(0.6, 1.25, '$l$ = 0.5', color='red', fontsize=ps.SMALL, va='top')
    ax.set_yscale('log')
    ax.set(xlim=(-4.3, 4.3), ylim=(1e-5, 1.5), xlabel='$l$ [–]', ylabel='Hydraulic gradient [–]')
    ax.set_xticks(range(-4, 5))
    ax.grid(True, which='major', lw=0.5); ax.set_axisbelow(True)
    soil_h = [mlines.Line2D([], [], color='black', ls=LS[s], lw=1.3, label=LABEL[s]) for s in SOILS]
    flux_h = [mlines.Line2D([], [], color=FLUX_COL[q], marker=FLUX_MK[q], ms=3, lw=1.3, label=f'{q} mm yr$^{{-1}}$')
              for q in (100, 500)]
    ax.legend(handles=soil_h + flux_h, ncols=2, loc='lower right', framealpha=0.95, columnspacing=0.8,
              handlelength=1.8, handletextpad=0.4, borderpad=0.4)
    panel_label(ax, '(b) Hydraulic gradient')


def soil_params():
    """theta_r, theta_s, alpha [1/cm], n, Ks [cm/d] per soil, as used in the COMSOL runs (Soil_params.xlsx)."""
    t = pd.read_excel(SOIL_XLSX, index_col=0)
    num = lambda v: float(str(v).split('[')[0])
    return {s: {k: num(t.loc[k, SOIL_COL[s]]) for k in ('theta_r', 'theta_s', 'alpha', 'n', 'Ks')} for s in SOILS}


def k_vgm(se, l, n, ks):
    """van Genuchten-Mualem conductivity K(S_e) = Ks S_e^l [1 - (1 - S_e^(1/m))^m]^2, m = 1 - 1/n."""
    m = 1 - 1 / n
    return ks * se ** l * (1 - (1 - se ** (1 / m)) ** m) ** 2


def se_vg(h, alpha, n):
    """Effective saturation at suction |h| [cm]."""
    m = 1 - 1 / n
    return (1 + (alpha * h) ** n) ** (-m)


def k_axes(ax, xlabel):
    ax.set_yscale('log')
    ax.set(ylim=(1e-10, 1e4), xlabel=xlabel, ylabel=r'Hydraulic conductivity $K$ [cm d$^{-1}$]')
    ax.grid(True, which='major', lw=0.5); ax.set_axisbelow(True)


def panel_c(ax, par, letter='(a) $K$ against $S_e$'):
    se = np.linspace(1e-3, 1, 2000)
    for soil in SOILS:
        p = par[soil]
        for l in K_L_VALS:
            ax.plot(se, k_vgm(se, l, p['n'], p['Ks']), lw=1.3, ls=LS[soil], color=lcol(l), zorder=3)
    ax.set_xlim(0, 1)
    l_h = [mlines.Line2D([], [], color=lcol(l), lw=1.5, label=f'{l:g}'.replace('-', '\u2212')) for l in K_L_VALS]
    soil_h = [mlines.Line2D([], [], color='black', ls=LS[s], lw=1.3, label=LABEL[s]) for s in SOILS]
    ax.legend(handles=l_h + soil_h, ncols=2, loc='lower right', framealpha=0.95, columnspacing=0.8,
              handlelength=1.8, handletextpad=0.4, borderpad=0.4, title='$l$ [–]     Soil')
    k_axes(ax, r'Effective saturation $S_e$ [–]')
    panel_label(ax, letter)


def panel_d(ax, par, letter='(b) $K$ against pressure head'):
    h = np.logspace(-1, 4, 2000)
    ax.axvspan(h[0], 100, color='#efeee9', zorder=0)
    ax.text(1.3, 3e-10, 'range in the\n1 m columns', fontsize=ps.SMALL, color='#555555', va='bottom')
    for soil in SOILS:
        p = par[soil]
        se = se_vg(h, p['alpha'], p['n'])
        for l in K_L_VALS:
            ax.plot(h, k_vgm(se, l, p['n'], p['Ks']), lw=1.3, ls=LS[soil], color=lcol(l), zorder=3)
    ax.set_xscale('log')
    ax.set_xlim(h[0], h[-1])
    k_axes(ax, r'Pressure head $|h|$ [cm]')
    panel_label(ax, letter)


def main():
    os.makedirs(FIGS, exist_ok=True)
    fig, (a, b) = plt.subplots(1, 2, figsize=(17 * CM, 7.5 * CM), gridspec_kw={'wspace': 0.32})
    panel_a(a)
    panel_b(b)
    ps.save(fig, os.path.join(FIGS, 'fig3_Seff_gradH.png'), ps.MAIN_CM)
    fig, (c, d) = plt.subplots(1, 2, figsize=(17 * CM, 7.5 * CM), gridspec_kw={'wspace': 0.32})
    par = soil_params()
    panel_c(c, par)
    panel_d(d, par)
    ps.save(fig, os.path.join(FIGS, 'figS3_K_functions.png'), ps.SI_CM)


if __name__ == '__main__':
    main()
