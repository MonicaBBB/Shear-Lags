# Changelog

## Version 2.0 (revised manuscript)

The code released with the original submission (fig3.m to fig6.m) contained errors that
affected Figs 3 to 6. Version 2.0 replaces it. We thank Dr Jonathan Haydak (Icahn School of
Medicine at Mount Sinai) for identifying the inconsistency in the imposed displacement.

### Errors in version 1

1. **Imposed displacement.** Displacements are in metres but were set to 0.005 to 0.05 (fig3),
   0.005 (fig4, fig6) and 5e-5 (fig5), not the 0.02 l0 stated in the Methods. In that regime
   Eq. 2.7 gives elongation equal to the slip at any angle, so the network behaved as a linear
   shear spring.
2. **Connector kinematics.** At the stated 2% strain, a pin-jointed connector (Eq. 2.7)
   perpendicular to the major processes has no first-order stiffness and gives no shear lag
   (see check 6 in `test_solver.m`).
3. **Elongation in fig5 and fig6.** These scripts used an elongation expression that differs
   from Eq. 2.7 and, at the applied displacements, equals (1 - cos theta) times the slip. The
   angle dependence in the submitted Figs 5 and 6 came from that factor.
4. **Force direction.** The connector force was applied to the major processes without sign or
   projection. In fig4 the right half of the joint was loaded with the wrong sign.
5. **Consistency.** Figs 3 to 6 used three different boundary conditions and several parameter
   sets; fig5 read its connector law from a spreadsheet.
6. **Continuum comparison (fig3).** The effective shear modulus was coded as
   kconn*Lsec/(w*H)*1.5 rather than kconn*H/(Lsec*w), and each curve was rescaled to its own
   maximum.
7. **Statistic in fig6.** The area under the force profile normalised by the summed force equals
   (1 - (F1 + FN)/2)/(N - 1) identically, so the tests compared the number of foot processes,
   not the force distribution.
8. **Duplicate tracing.** Tracing 3 in fig6 was a copy of tracing 1 at all three stages.
9. **Fig. 4b rendering.** The image was drawn on logarithmic axes with linear coordinates, so it
   was misaligned with the axes.

### Changes in version 2.0

- Each connector has a transverse stiffness `ks = kconn` and an axial stiffness `ka = rho*ks`,
  with the axial part following Eq. 2.7. The linearised stiffness seen by the major processes is
  `ka cos^2(theta) + ks sin^2(theta)`. rho = 1 is the baseline; rho = 10 is a sensitivity case.
- One parameter file (`fp_params.m`), one solver (`fp_solve.m`), an imposed displacement of
  0.02 l0 = 60 nm and lap-joint loading in every figure.
- `fp_closed_form.m` and `test_solver.m` added. The solver reproduces the exact closed-form
  solution to 1e-14.
- The continuum comparison uses the modulus from the Methods and plots both solutions as F/P.
- Statistical tests removed. Fig. 6a shows the mean and range across three distinct tracings,
  with the recovered third tracing. The angles are now in `data/traced_angles.csv`.
- New figures: Fig. 6b (peak force against N at fixed major process length) and ESM Figs S1
  (collapse of the phase map onto kconn/K) and S2 (Fig. 6a for rho = 10).
- Fig. 4b is drawn in log10 coordinates so that the image matches the axes.
- No toolboxes are needed (fsolve, the Statistics Toolbox and the spreadsheet are no longer used).

### Effect on the results

| Result | Version 2.0 |
| --- | --- |
| U-shaped shear lag profile (Fig. 3) | Holds. Discrete and continuum peak forces agree to within 3.5 to 5.1% for N = 3 to 15. The continuum limit is controlled by omega*Lsec, not by N. |
| Saturation with keff2/kGBM (Fig. 4a) | Holds; it is the series limit kconn -> 2 kGBM. |
| Phase map (Fig. 4b) | A function of kconn/K only. Major process and connector stiffness act through this single ratio; neither dominates. |
| Effect of foot process angle (Fig. 5) | For rho = 1 the angle has no first-order effect. For rho = 10 the peak force is 2.8 pN at 90 deg, 6.1 pN at 75 deg and 7.4 pN at 60 deg; perpendicular foot processes carry the lowest peak force. |
| Force rises as foot processes are lost (Fig. 6) | Holds. For rho = 1 the peak force rises 1.11-fold at day 2 and 1.31 to 1.36-fold at day 3; for rho = 10 it is 23, 33 and 40 pN. |

## Version 1.0 (original submission)

fig3.m to fig6.m, released at https://github.com/MonicaBBB/Shear-Lags with the original
submission.
