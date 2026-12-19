# -*- coding: utf-8 -*-
"""
Record of how data/HYDRUS_profiles/ was made: effective-saturation profiles of the HYDRUS-1D runs of the
1 m columns (100 mm/yr, t = 10 d), for the comparison with COMSOL in Fig. S2 (Text S2.3).

Needs the HYDRUS-1D output (Nod_Inf.out per soil and l) of the synthetic-soil runs, which is not included:

    python export_hydrus_profiles.py <folder with results/ and run_and_plot_sweep_profiles.py>

S_e is recovered from the printed K (finer than the printed theta) by inverting the van Genuchten-Mualem
Kr(S_e); where that fails, the theta-based S_e is used. Sand has no runs for l = -0.5, 0.5 and 1, which did
not converge in HYDRUS-1D.
"""
import os
import sys

import numpy as np
import pandas as pd

HERE = os.path.dirname(os.path.abspath(__file__))
OUT = os.path.join(os.path.dirname(HERE), 'data', 'HYDRUS_profiles')
TARGET_TIME = 10.0       # d
PROFILE_DEPTH_CM = 100.0
L_VALS = [-4, -2, -1, -0.5, 0, 0.5, 1, 2, 4]
# file prefix (as for the COMSOL tables) -> (HYDRUS results folder, theta_r, theta_s, n, Ks [cm/d])
SOILS = {
    'Sand': ('sand_precip0.1_unitfix', 0.053, 0.375, 3.175, 234586),
    'Clay': ('clay_precip0.1_unitfix', 0.098, 0.459, 1.254, 5394.89),
    'Silt': ('silt_loam_precip0.1_unitfix', 0.065, 0.439, 1.664, 6658.51),   # Rosetta silt loam
}


def main(src):
    sys.path.insert(0, src)
    from run_and_plot_sweep_profiles import parse_nod_inf_at_time, se_from_kr
    os.makedirs(OUT, exist_ok=True)
    for soil, (folder, thr, ths, n, ks) in SOILS.items():
        for l in L_VALS:
            path = os.path.join(src, 'results', folder, f'l_{l:.4f}', 'Nod_Inf.out')
            if not os.path.exists(path):
                print(f'{soil} l = {l:g}: no HYDRUS-1D run')
                continue
            depth, theta, k, _ = parse_nod_inf_at_time(path, TARGET_TIME)
            se_theta = (theta - thr) / (ths - thr)
            try:
                se = se_from_kr(k, ks, l, n, se_theta)
            except ValueError:
                print(f'{soil} l = {l:g}: K inversion failed, theta-based S_e used')
                se = np.clip(se_theta, 0.0, 1.0)
            out = os.path.join(OUT, f'{soil}_100_Seff_HYDRUS_lambda_{l:g}.csv')
            pd.DataFrame({'depth_m': -depth / PROFILE_DEPTH_CM, 'Se': se}).to_csv(out, index=False, float_format='%.6g')
            print('wrote', os.path.relpath(out, os.path.dirname(HERE)))


if __name__ == '__main__':
    main(sys.argv[1])
