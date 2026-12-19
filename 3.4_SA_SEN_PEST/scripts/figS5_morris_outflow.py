"""Figure S5 (Text S4): Morris screening with the simulated cumulative outflow as model output.

    python figS5_morris_outflow.py

Same runs, exclusions and layout as Fig. S4, but the elementary effects are those of the cumulative outflow over
1,216 days (wb_drain, L, in runs.csv) and not of the KGE. Writes ../results/figS5_morris_outflow.png and
../results/figS5_morris_outflow.csv (mu*, sigma/mu* and rank per parameter for both outputs).
"""
import os

import matplotlib.pyplot as plt
import numpy as np
import pandas as pd

import figS4_morris_convergence as f4


def effects(ly):
    """Elementary effects without failed and non-physical runs, with the column 'drain' added."""
    d = f'{f4.RES}/{ly}_morris_p10/results/model_{ly}/morris_swp/analysis/'
    ee = pd.read_csv(d + 'elementary_effects.csv')
    drain = pd.read_csv(d + 'runs.csv', index_col='run_id').wb_drain
    ee['drain'] = (drain.reindex(ee.run_b).to_numpy() - drain.reindex(ee.run_a).to_numpy()) / ee.delta.to_numpy()
    return ee[~ee.failed & ~ee.nonphysical].sort_values('traj')


def table(ly, obj):
    ee, rows = effects(ly), []
    for p in f4.PARAMS:
        s = ee[ee.parameter == p]
        for r in f4.RS:
            x = s.loc[s.traj < r, obj].to_numpy(float)
            rows.append({'param': p, 'r': r, 'mu': np.abs(x).mean(), 'ratio': x.std(ddof=1) / np.abs(x).mean()})
    return pd.DataFrame(rows)


if __name__ == '__main__':
    f4.table = table
    f4.YLABEL['drain'] = r'$\mu^*$, cumulative outflow  [L]'
    fig = f4.figure(('ly1', 'ly2'), 'drain')
    f4.ps.save(fig, os.path.join(f4.OUT, 'figS5_morris_outflow.png'), f4.ps.SI_CM)
    plt.close(fig)
    out = []
    for ly in ('ly1', 'ly2'):
        for obj in ('drain', 'kge'):
            t = table(ly, obj).query('r == 2000').assign(lysimeter=ly, output=obj)
            t['rank'] = t.mu.rank(ascending=False).astype(int)
            out.append(t)
    out = pd.concat(out)[['lysimeter', 'output', 'param', 'mu', 'ratio', 'rank']].round(4)
    out.to_csv(os.path.join(f4.OUT, 'figS5_morris_outflow.csv'), index=False)
    print(out.to_string(index=False))
