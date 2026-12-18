# Shear lag model of the podocyte foot process network

MATLAB code and data for:

M. Bi, H. Jin, P. Puapatanakul, Y. Huang, C. Qu, J. H. Miner, H. Y. Suleiman and G. M. Genin,
"A shear lag model of the podocyte foot process network predicts a mechanical feedback loop
driving progressive effacement", *Journal of the Royal Society Interface* (revised submission,
rsif-2026-0793).

The model treats two major processes coupled by N interdigitating foot processes as a discrete
lap joint. Each connector has a stiffness `ks` transverse to its axis and `ka = rho*ks` along it.
The scripts compute the share of the applied load carried by each foot process and reproduce
every model figure in the paper.

Version 2.0 is the corrected code used for the revised manuscript. See `shearlag_corrected/CHANGELOG.md` for what
changed from the code released with the original submission.

All code and data are in the `shearlag_corrected` folder. Run the scripts from inside that folder.

## Requirements

MATLAB (tested with R2024b). No toolboxes are needed.

## How to run

Open MATLAB in `shearlag_corrected` and run:

1. `test_solver` checks the solver against the exact closed-form solution and prints six checks.
   Run it first.
2. Run each figure script. Each one writes `.fig` and 300 dpi `.png` files to `figs/` and prints
   the values quoted in the paper.

| Figure in the paper | Script | Output in `figs/` |
| --- | --- | --- |
| Fig. 3 | `fig3_convergence.m` | `fig3_convergence` |
| Fig. 4a, 4b | `fig4_stiffness.m` | `fig4a_profiles`, `fig4b_phasemap` |
| Fig. 5a, 5b (rho = 10) | `fig5_angle.m` | `fig5a_angle_rho10`, `fig5b_force_rho10` |
| Fig. 6a (plot; the micrograph insets are not generated here) | `fig6_PAN.m` | `fig6a_PAN_rho1` |
| Fig. 6b | `fig6_PAN.m` | `fig6b_Fmax_vs_N` |
| ESM Fig. S1 (Fig. 6a for rho = 10) | `fig6_PAN.m` | `fig6a_PAN_rho10` |
| ESM Fig. S2 (collapse of Fig. 4b onto kconn/K) | `fig4_stiffness.m` | `fig4_supp_collapse` |
| ESM Fig. S3 (Fig. 5 for rho = 1) | `fig5_angle.m` | `fig5a_angle_rho1`, `fig5b_force_rho1` |
| ESM Table S1 (traced angles) | data file | `data/traced_angles.csv` |
| Not in the paper: relative error of the continuum solution | `fig3_convergence.m` | `fig3_supp_continuum_error` |

## Files

| File | Purpose |
| --- | --- |
| `fp_params.m` | Baseline parameters in SI units, one copy for all figures. Figure scripts change only the parameter being swept, and say so. |
| `fp_kconn.m` | Connector stiffness from keff2 and kGBM (Eqs 2.1, 2.2, 2.8) |
| `fp_solve.m` | Network solver (Newton iteration with an analytic tangent) |
| `fp_closed_form.m` | Exact solution of the linear discrete lap joint |
| `test_solver.m` | Solver checks |
| `fig3_convergence.m` to `fig6_PAN.m` | One script per figure (table above) |
| `data/traced_angles.csv` | Digitized foot process angles used in Fig. 6 |
| `figs/` | Figures as produced by the scripts |

## Baseline parameters

Ratios: keff2/kGBM = 350, K/kGBM = 2.5, kconn/K = 0.79, rho = ka/ks = 1 (rho = 10 is used as a
sensitivity case). Imposed displacement: 0.02 l0 = 60 nm. In dimensional terms: ET = 5 kPa,
h = w = 1 um, Lsec = 2 um, l0 = 3 um, k02 = k12 = 0.7 N/m (assumed), kGBM = 1e-3 N/m (assumed).
Table 2 of the paper lists the resulting dimensional values.

## Data

`shearlag_corrected/data/traced_angles.csv` has one row per foot process:

| Column | Meaning |
| --- | --- |
| `day` | 0 = untreated, 2 and 3 = days after puromycin aminonucleoside injection |
| `tracing` | Independent tracing of the same image (1 to 3) |
| `position` | Order of the foot process along the major process (1 to N) |
| `angle_deg` | Angle between the foot process and the major process axis, in degrees |

The angles were measured on published micrographs from one reconstruction per stage in
Miyaki et al. (2020), *Cell and Tissue Research* 379, 245-254. N = 19, 14 and 8 at day 0, 2 and 3.
The three tracings are technical replicates of one image. Their spread measures digitization
error, not variability between animals. As recovered, untreated tracing 3 had one extra entry
(88.22 deg, 20 values); it was removed so that N = 19 as in the other two tracings.

## Citation and licence

Please cite the paper above and this code release (see `CITATION.cff`). The code is released
under the licence in `LICENSE`.
