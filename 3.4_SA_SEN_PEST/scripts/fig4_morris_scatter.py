"""Figure 4 (Sect. 3.4): Morris screening by KGE, sigma against mu* for the six parameters of both lysimeters.

    python fig4_morris_scatter.py

Elementary effects of the KGE of daily outflow at r = 2,000 trajectories, without those that touch a failed or
non-physical run. Error bars: 95 % bootstrap intervals (2,000 resamples of the elementary effects).
Writes ../results/fig4_morris_scatter.png and the plotted values to ../results/fig4_morris_scatter.csv.
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import figS4_morris_convergence as conv
from figS5_morris_outflow import effects

ps = conv.ps  # shared fonts and sizes of all figures of the paper

LIM, N_BOOT = 0.5, 2000
LYS = {ly: ps.LY[ly] for ly in ('ly1', 'ly2')}
# label offsets in points where the default (lower right) would collide
OFFSET = {('ly1', 'thr1'): (14, 5), ('ly1', 'alf1'): (-11, 8), ('ly1', 'ks1'): (-12, 8), ('ly1', 'l1'): (-10, 9),
          ('ly2', 'l1'): (-10, 8), ('ly2', 'thr1'): (-12, 8)}


def main():
    rng, rows = np.random.default_rng(42), []
    fig, axes = plt.subplots(1, 2, figsize=(ps.MAIN_CM * ps.CM, 9 * ps.CM))
    for ax, (ly, title), letter in zip(axes, LYS.items(), 'ab'):
        ee = effects(ly)
        ax.fill_between([0, LIM], [0, LIM], 0, color='#f3f5f4', zorder=0)
        ax.plot([0, LIM], [0, LIM], color=conv.MUTED, lw=0.9, ls=(0, (4, 3)), zorder=1)
        ax.text(0.485, 0.497, r'$\sigma/\mu^* = 1$', rotation=45, rotation_mode='anchor', ha='right', va='bottom',
                color=conv.MUTED, fontsize=ps.SMALL)
        for p in conv.PARAMS:
            x = ee.loc[ee.parameter == p, 'kge'].dropna().to_numpy()
            s = x[rng.integers(0, len(x), (N_BOOT, len(x)))]
            mu, sd = np.abs(x).mean(), x.std(ddof=1)
            mlo, mhi = np.percentile(np.abs(s).mean(1), [2.5, 97.5])
            slo, shi = np.percentile(s.std(1, ddof=1), [2.5, 97.5])
            rows.append(dict(lysimeter=ly, param=p, n_ee=len(x), mu_star=mu, mu_star_lo=mlo, mu_star_hi=mhi,
                             sigma=sd, sigma_lo=slo, sigma_hi=shi, ratio=sd / mu))
            ax.errorbar(mu, sd, xerr=[[mu - mlo], [mhi - mu]], yerr=[[sd - slo], [shi - sd]], color=conv.COLOUR[p],
                        lw=1.0, marker='o', ms=4.5, zorder=3)
            ax.annotate(conv.LABEL[p], (mu, sd), OFFSET.get((ly, p), (12, -10)), textcoords='offset points',
                        ha='center', va='center', color=conv.INK, fontsize=ps.PANEL)
        conv.clean(ax, 'both')
        ax.set(xlim=(0, LIM), ylim=(0, LIM), aspect='equal', xlabel=r'$\mu^*$, KGE  [–]', ylabel=r'$\sigma$, KGE  [–]')
        ps.panel_title(ax, f'({letter}) {title}')
    fig.tight_layout(w_pad=2)
    ps.save(fig, os.path.join(conv.OUT, 'fig4_morris_scatter.png'), ps.MAIN_CM)
    d = pd.DataFrame(rows).round(4)
    d.to_csv(os.path.join(conv.OUT, 'fig4_morris_scatter.csv'), index=False)
    print(d.to_string(index=False))


if __name__ == '__main__':
    main()
