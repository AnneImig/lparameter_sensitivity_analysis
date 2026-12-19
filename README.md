# Pore-connectivity parameter *l* of the van Genuchten–Mualem model

Data and scripts to reproduce the figures and numbers of the manuscript. The folders are numbered by
the section of the paper they belong to; each holds `scripts/`, `results/` and, where needed, `data/`.

| Folder | Paper | Content |
|---|---|---|
| `3.1-3.2_Literature_review/` | Sect. 2.1, 3.1–3.2, Figs. 1–2, Fig. S1, Table S1 | Literature database: SA methods, treatment and reported values of *l* |
| `3.3_Numerical_experiments/` | Sect. 2.2, 3.3, Fig. 3, Figs. S2–S3, Text S2 | COMSOL simulations of 1 m columns of sand, silt loam and clay |
| `3.4_SA_SEN_PEST/` | Sect. 3.4, Fig. 4, Figs. S4–S5, Text S4 | Morris screening of both lysimeters |
| `3.5_Interaction/` | Sect. 3.5, Fig. 5, Tables S5–S7, Text S5 | Pairwise 5 × 5 factorial interaction screen |
| `3.6_SWP_PEST/` | Sect. 3.6, Fig. 6, Figs. S6–S11, Table S8, Text S6 | 1,000,000-run Monte Carlo sweeps, with *l* free and with *l* = 0.5 |
| `HYDRUS_models/` | Sect. 2.3, Tables S3–S4, Text S3 | HYDRUS-1D input files and measured outflow of Ly1 and Ly2 |
| `bin/` | | HYDRUS-1D executables (`mac/hydrus`, `windows/H1D_CALC.exe`) |

## Setup
```
conda env create -f environment.yml
conda activate sensitivity_analysis
```
All figure scripts need only Python and read the archived data in the repository. Run them from their
own folder. They share `paper_style.py` (repository root): one font, the font sizes, and the printed
width of the figures (17 cm in the main text, 16 cm in the Supplement), at which every figure is drawn.
Re-running HYDRUS-1D (interaction screen) writes working files to `tmp_copy/` and
`LEVEL_01.dir` at the repository root. The Morris runs and the sweeps were run with `pestpp-swp`
(https://github.com/usgs/pestpp) on an HTCondor pool; their run scripts are kept as a record.

## Reproduce the figures
| Figure | Command | Output |
|---|---|---|
| Fig. 1 | `cd 3.1-3.2_Literature_review/scripts; python plot_sa_methods_and_treatment_pies.py` | `results/fig1_SA_methods_and_l_treatment.png` |
| Fig. 2, S1 | `python plotting.py` (same folder) | `results/fig2_l_by_soil_type.png`, by study `results/figS1_l_ranges_by_study.png` |
| Fig. 3, S3 | `cd 3.3_Numerical_experiments/scripts; python fig3_comsol.py` | `results/fig3_Seff_gradH.png`, `results/figS3_K_functions.png` |
| Fig. S2 | `python figS2_hydrus_comsol.py` (same folder) | `results/figS2_hydrus_comsol.png` |
| Fig. 4 | `cd 3.4_SA_SEN_PEST/scripts; python fig4_morris_scatter.py` | `results/fig4_morris_scatter.png` |
| Fig. 5 | `cd 3.5_Interaction/scripts; python fig5_ddq.py` | `results/fig5_ddq.png` |
| Fig. 6 | `cd 3.6_SWP_PEST/scripts; python fig6_fit.py` | `results/fig6_fit.png` |

## 3.1-3.2_Literature_review
Both scripts read `data/Literature Review_summary.xlsx` (sheet "Sensitivity analysis"; Table S1).
`data/TableS1_treatment_of_l.csv` gives the treatment of *l* in each study as in Table S1 (checked against
the papers), from which Fig. 1b is counted; the five studies that do not consider *l* are not counted.
`results/fig1_counts.log` and `fig2_by_soil.log` give the counts quoted in Sects. 3.1–3.2. Fig. 2 shows
the full reported range (*l* min to *l* max) of every entry, or a diamond for a single value; *n* counts
entries, and a study can have several. Studies that name several textures in one database row get one entry per
texture (`MULTI_TEXTURE` in `plotting.py`, with the source tables). The axis runs from −9 to 11; the one range beyond it (to 24.4) is
drawn as a labelled arrow. `figS1_l_ranges_by_study.png` (Fig. S1) shows the same entries with the study names.

## 3.3_Numerical_experiments
`data/` holds the COMSOL Multiphysics 6.4 exports of the 1 m columns (sand, silt loam, clay; *l* = −4 to 4;
100 and 500 mm yr⁻¹; `Output_tables/<Soil>_<flux>_<quantity>_lambda_<l>.csv` with quantity `Seff`,
`theta` or `Q_gradH`), the hydraulic gradient for *l* up to 8 (`lambda-gradH.xlsx`), the soil
parameters (`Soil_params.xlsx`, Text S2) and the model set-up (`Comsol_setup_unsat_VgLambda_v01.docx`).
Fig. 3a uses the 100 mm yr⁻¹ `Seff` tables, Fig. 3b `lambda-gradH.xlsx`, Fig. S3 (K against Se and against pressure head) `Soil_params.xlsx`. The COMSOL model file itself
is not included. For silt loam (`Silt_*` files) at 500 mm yr⁻¹ only part of the *l* values were exported.
Fig. S2 compares these profiles with HYDRUS-1D runs of the same columns: `data/HYDRUS_profiles/` holds their
effective saturation against depth at 100 mm yr⁻¹ (t = 10 d), exported with `export_hydrus_profiles.py` from the
HYDRUS-1D output, which is not included. Sand has no HYDRUS-1D runs for *l* = −0.5, 0.5 and 1 (not converged).

## 3.4_SA_SEN_PEST: Morris screening
Both lysimeters with the same design: SALib trajectories, r = 2000, p = 10 levels, 14,000 HYDRUS-1D
runs per lysimeter. Bounds (`results/ly*_morris_p10/design/morris_design.json`, Table S4): θr 0.001–0.1,
θs 0.15–0.4, n 1.05–2.3, *l* −2 to 5; α 0.005–0.5 and Ks 4,000–80,000 (Ly1), α 0.001–0.5 and Ks
10–80,000 (Ly2). Elementary effects that touch a failed run or a run taking in more than 1.01 × the
precipitation are removed (Ly1: 560 failed + 799 non-physical of 14,000 runs; Ly2: 553 + 968;
`results/ly*_morris_p10/logs/analysis.log`).

`fig4_morris_scatter.py` writes Fig. 4: σ against μ\* of the KGE at r = 2000, with 95 % bootstrap intervals
(`fig4_morris_scatter.png`, values in `fig4_morris_scatter.csv`).

`figS4_morris_convergence.py` reads `results/ly*_morris_p10/results/model_ly*/morris_swp/analysis/elementary_effects.csv`
and writes Fig. S4 (KGE of daily outflow, the measure of the sweeps) and the same figure for the daily
outflow error (`figS_morris_convergence_q.png`), whose convergence is quoted in Text S4.
`figS5_morris_outflow.py` repeats the screening with the simulated cumulative outflow (`wb_drain` in `runs.csv`) as model
output, from the same runs, and writes Fig. S5 (`figS5_morris_outflow.png`) and its values (`figS5_morris_outflow.csv`).
μ\* and σ of the KGE and of the daily outflow error are in `analysis/morris_kge.csv` and `morris_q.csv`.

Record of the runs (`scripts/morris_ly1/`, `morris_ly2/`): `design.py` (trajectories), `run_morris.py`
(pestpp-swp on HTCondor), `analyze.py` (elementary effects), `run_chain.sh`. They need the `hydrus_sa`
package of the cluster repository and the simulated outflow (`sweep_out.csv`, 95 MB per lysimeter),
neither included. Archived per lysimeter: `design/`, `sweep_in.csv` (parameter sets), `metrics.csv`
(scores and water balance per run), `failed_runs.csv`, `run_manifest.json`, `logs/`.

## 3.5_Interaction: pairwise factorial screen
```
cd 3.5_Interaction/scripts
python fig5_ddq.py              # Fig. 5 -> results/fig5_ddq.png, ddq_table.csv, excluded_runs.csv (Text S5, Tables S6–S7)
python interaction_test_ly1.py  # re-run the Ly1 grid (HYDRUS-1D, 375 runs) -> results/interaction_test_model_ly1/pairwise_grid.csv
python interaction_test_ly2.py
```
Every parameter has 5 levels; for *l* −2, −0.25, 1.5, 3.25, 5. The other four parameters stay at the
calibrated values. `pairwise_grid.csv`: p1, p2, v1, v2, q_sim (cumulative outflow, cm), t_end (d). Runs
that did not finish or whose outflow exceeds the 290.4 cm of precipitation are dropped (1 for Ly1, 6
for Ly2). Where a corner run is missing, ΔΔQ is taken from the widest rectangle of valid levels
(`reduced_range = True`, marked * in Fig. 5). The grid scripts skip points already in
`pairwise_grid.csv`. Both run the HYDRUS-1D executable in `bin/` on the models in `HYDRUS_models/`.

## 3.6_SWP_PEST: Monte Carlo sweeps
```
cd 3.6_SWP_PEST/scripts
python fig6_fit.py              # Fig. 6
python numbers_sec3_6.py        # numbers of Sect. 3.6, Table S8 -> results/numbers_sec3_6.log
python compare_l05.py           # Fig. S7: l free against l = 0.5 (Sect. 3.6) -> results/figS7_l05_paired.png
python figS_l_planes.py         # Fig. S6: best KGE in the planes of l with the other parameters
python figS_corner.py           # Figs. S8, S9: corner plots, all usable vs best 1 % / 0.1 %
python figS_corner_l05.py       # Figs. S10, S11: corner plots, best 1 % with l free vs l = 0.5
```
`sweeps.py` holds the shared paths and helpers. Usable: not flagged by PEST++, all 1,216 days present
and, for Ly2, not non-physical (infiltration > 1.01 × precipitation, checked for the best 2,000 runs).

Archived data:
- `results/ly1_1M/`: Ly1 sweep, *l* −2 to 5. `sweep_in.csv.gz` (1,000,000 parameter sets),
  `sweep_scores_5pct.csv.gz` (per run: `failed_flag`, `n_failed_obs`, `kge`, `r2`), PEST++ control,
  template and instruction files, `run_manifest.json`.
- `results/ly2_1M/`: Ly2 sweep, *l* −2 to 5, α 0.001–0.5, n 1.05–4. `sweep_in.csv.gz`,
  `sweep_scores.csv.gz` (`failed_flag`, `kge`, `nonphysical`), `top2000_water_balance.csv`.
- `results/l05_1M/`: the same parameter sets run with *l* = 0.5; `ly*/paired.csv.gz` holds both KGE
  values per row; `run_chain.sh` and `compare_l.py` record the runs.

`SWP_setup_parallel.py` and `obs_config.py` set up a sweep for local PEST++ workers;
`run_chain_ly1_1M.sh` records how the Ly1 sweep was run on HTCondor (needs the `hydrus_sa` package, not
included). Not included because of size: the simulated outflow of every run (`sweep_out.csv`, several GB).
