#!/usr/bin/env python3
"""SI figure: best reachable KGE in the plane of l and each other parameter, for both sweeps.

Same measure as Fig. 6a, b (fig6_fit.py): best KGE of all usable runs per cell, one colour scale per
lysimeter spanning SPAN below its best run. alpha and Ks are binned logarithmically, as they were sampled.
"""
import os
import sys

import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from matplotlib.ticker import FuncFormatter, MaxNLocator

from sweeps import RES
from fig6_fit import LE, SPAN, load_both, ps   # Ly2: final sweep (ly2_1M), non-physical runs removed

PARTNERS = [('thr1', r'$\theta_r$ [–]', False), ('ths1', r'$\theta_s$ [–]', False),
            ('alf1', r'$\alpha$ [cm$^{-1}$]', True), ('vgn1', r'$n$ [–]', False),
            ('ks1', r'$K_s$ [cm d$^{-1}$]', True)]
NBIN = 15


def plane(d, x, log, seed=0):
    v = np.log10(d[x]) if log else d[x]
    xe = np.linspace(v.min(), v.max() + 1e-9, NBIN + 1)
    i = np.clip(np.digitize(v, xe) - 1, 0, NBIN - 1)
    j = np.clip(np.digitize(d.l1, LE) - 1, 0, len(LE) - 2)
    best = np.full((NBIN, len(LE) - 1), np.nan)
    ok = d.ok.to_numpy()
    np.fmax.at(best, (i[ok], j[ok]), d.kge.to_numpy()[ok])
    return (10 ** xe if log else xe), best


def main():
    sweeps = list(zip(('ly1', 'ly2'), load_both()))
    fig = plt.figure(figsize=(ps.SI_CM * ps.CM, 12 * ps.CM))
    rows = fig.subfigures(2, 1, hspace=0.06)
    for r, ((ly, d), sub) in enumerate(zip(sweeps, rows)):
        top = np.nanmax(d.kge)
        axes = sub.subplots(1, 5, sharey=True, gridspec_kw=dict(wspace=0.12))
        sub.subplots_adjust(left=0.07, right=0.88, bottom=0.24, top=0.78)
        sub.text(0.07, 0.98, ps.LY[ly], ha='left', va='top', fontsize=ps.PANEL)
        for c, (x, label, log) in enumerate(PARTNERS):
            ax = axes[c]
            xe, best = plane(d, x, log)
            im = ax.pcolormesh(xe, LE, best.T, cmap='viridis', vmin=top - SPAN, vmax=top, shading='flat')
            if log:
                ax.set_xscale('log')
            else:
                ax.xaxis.set_major_locator(MaxNLocator(3))
                ax.xaxis.set_major_formatter(FuncFormatter(lambda v, _: f'{v:g}'))
            ax.set(xlim=(xe[0], xe[-1]), ylim=(-2, 5), xlabel=label)
            ax.axhline(0.5, color='red', ls='--', lw=0.9)
            ps.panel_title(ax, f'({"abcdefghij"[5 * r + c]})')
        cax = sub.add_axes([0.90, 0.24, 0.015, 0.54])
        cb = sub.colorbar(im, cax=cax, extend='min')
        cb.set_label('best KGE in cell')
        axes[0].set_ylabel('$l$ [–]')
        axes[4].text(0.95, 0.97, f'best\n{top:.3f}', transform=axes[4].transAxes,
                     ha='right', va='top', fontsize=ps.TINY, color='white')
    out = os.path.join(RES, 'figS6_l_planes.png')
    ps.save(fig, out, ps.SI_CM)


if __name__ == '__main__':
    main()
