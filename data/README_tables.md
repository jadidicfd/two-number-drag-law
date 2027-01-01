# Data tables: The origin and growth of inertial drag in porous media

Every file is comma-separated, one row per run or test. Lengths are scaled by L, the edge of the cube of the same volume as the
TPMS unit cell (S1, S2) or the edge of the periodic box (S3, S4); velocities by the superficial velocity U_s.

| file | rows | content |
|---|---|---|
| S1_tpms_creeping.csv | 698 | TPMS creeping-flow solves |
| S2_tpms_inertial.csv | 2266 | TPMS inertial runs |
| S3_media_creeping.csv | 311 | classic and random media, creeping flow |
| S4_media_inertial.csv | 296 | classic and random media, inertial runs |
| S5_family_free_laws.csv | 4 | family-free sparse permeability laws (supplement, section S5) |
| S6_grid_convergence_creeping.csv | 18 | grid convergence of the permeability |
| S6b_inertial_reruns.csv | 93 | flagged inertial runs repeated on finer grids |
| S6c_onset_grid.csv | 35 | grid test of the onset coefficient in cubic cells |
| S6d_onset_finer_stokes.csv | 11 | worst predictions of the onset coefficient solved again on finer grids |
| S6e_onset_grid_pairs.csv | 81 | onset coefficient of Neovius and stretched cells on two grids |
| S7_box_size.csv | 35 | box-size tests of the random media |
| S8_drag_law_cases.csv | 417 | two-number drag law (section 6): one row per geometry and flow direction |
| S8b_blind_predictions.csv | 19 | drag of ten cells predicted from creeping flow before their simulation (section 6.3) |
| S9_exact_relation.csv | 43 | drag balance (section 3.3): terms of the exact relation in the six lattices and 17 comparison media |
| S10_rival_laws.csv | 25 | test of the two-number drag law and its rivals on unseen media (table 2) |
| S11_experiment_iwp.csv | 28 | I-WP pressure drop measured by Kim, Tran & Philip (2026, doi 10.1017/jfm.2025.11097, CC BY 4.0), read from their figure 10(c), with the simulation, the two-number drag law and the Ergun law (figure 14). Pressure drops are divided by the computed Darcy value, column measured_own_K by the Darcy value of the measured permeability |
| S11b_simulations_iwp_axis.csv | 44 | simulated friction factor f = dp L/(rho U^2) of the I-WP along the axis at four porosities, used in figure 14. These runs belong to the companion paper and are not in the count of the other tables |
| S11c_experiment_all_lattices.csv | 279 | all nine lattices of the same experiment (Gyroid sheet G, Primitive sheet P, I-WP network I), read from their figure 6(a) for water at 20 degrees C (figure 14). Columns with measuredK are divided by the Darcy value of the measured permeability. Columns with dp are pressure drops divided by the computed Darcy value, I-WP only. Each side of a sheet is one network with half the porosity |
| S11d_experiment_diamond.csv | 69 | Diamond networks measured in air by Hawken et al. (2023, doi 10.1016/j.ces.2023.119039), read from their figure 10 (figure 15). R: pressure drop over the Darcy value, with the computed (_ours) or the measured (_theirs) permeability K/L^2; law, ergun: the two laws; sim_ours: present simulations interpolated in porosity. The sample at porosity 0.34 had blocked channels and is not used in the paper |

## Columns

- eps: porosity (target); eps_grid: porosity of the lattice geometry; lam: cell stretch along z; flow_axis: direction of the mean flow
- N: lattice nodes per cell length (S1, S2) or per box length (S3, S4); ncell: cells along the flow in the inertial box
- K_over_L2: permeability along the flow, K/L^2; S_L: specific surface S times L (exact surface of the level set); tau_h: hydraulic tortuosity
- kK = K S^2/eps^3 (Kozeny factor); c0 = 1/(kK tau_h^2) (Carman constant); S_L, kK, c0 blank for the grid-resolution solves (set res)
- Re_K and F are blank where no creeping solve of the same geometry exists (Kelvin and Voronoi foam at 0.95, metal foam in the box-size test)
- Re_L = U_s L/nu; Re_K = U_s K^(1/2)/nu; dp_over_darcy: pressure gradient over its Darcy value; F = (dp_over_darcy - 1)/Re_K (Forchheimer coefficient)
- averaging_steps (S2, S4): time steps at the end of an unsteady run over which its velocity is averaged, 100000, or 10000 for the runs that still drift; blank for steady runs
- mode: steady (the mean velocity of the box changes by less than 1e-7 between two checks, weak local oscillations are possible), or stationary (unsteady flow averaged over time); smagorinsky: Smagorinsky constant used (0 = none)
- max_u_over_cs: peak speed over the lattice sound speed; flags: run held with an uncertainty (rescued by the Smagorinsky model,
  peak Mach number 0.18 or more, porosity 0.40 or less at Re_L >= 200, five-cell I-WP below N 128 at porosity 0.51 or less), see appendix B
- S6: largest error of K against the extrapolated grid limit, per wall scheme (cli = interpolated walls of the paper); S6b: change of the inertial
  part (dp_over_darcy - 1) between the original and the finer rerun; S7: k = K S^2/eps^3 (surface of the lattice geometry) over that of
  the largest box, sizes in feature spacings; test rev = first test, rev2 = second test with larger boxes and several realisations
- S6c: A_ReL_1, A_ReL_3 = (dp_over_darcy - 1) / Re_L^2 at Re_L of 1 and 3; diff_from_finest_pct: A_ReL_3 against that on the largest N. The one-cell runs (ncell 1) are not
  among the 4025 runs. S6d: creeping-flow value over the value from the runs, at equal Re_L, for the prediction used in the paper and for 48 and 64 cells per edge
  (empty: not solved). The finer values are used in no other table
- S6e: A_ReL_3 = (dp_over_darcy - 1) / Re_L^2 at Re_L of 3 on the first grid (old) and on the finer grid (new); A_old, A_new: onset coefficient extrapolated to zero Re_L from the runs at Re_L of 1 and 3; change_pct: A_ReL_3 new against old; A_change_pct: A new against old; old_from_new_pct: A_ReL_3 old against new;
  replaces_old: True where the finer runs replace the first runs in S2, False where they serve as a grid test only and are not among the counted runs
- S8: chi: line-of-sight share, the share of the pore volume from which a straight path of length 2L along the flow stays in the fluid;
  A: onset coefficient used in the paper, dp_over_darcy - 1 = A Re_K^2 at weak inertia; A_source: where it comes from (low-Re run = lattice-Boltzmann
  runs at Re_L of 1 to 3, creeping flow = two finite-difference Stokes solves); A_low_Re and A_creeping: both values where they exist, on K_over_L2 of the row
  (multiply A_creeping by K_over_L2/K_over_L2_creeping for the value that code/creeping_onset.py prints); N_creeping: cells per
  edge of the finite-difference grid; K_over_L2_creeping: its permeability; a_left_out, k_left_out: constants of x0 = a exp(-k chi) fitted without that
  family or medium; runs_in_fit: number of runs of the case; Re_L_max: largest Re_L among them. The finite-difference solves are not among the 4025 runs
- S2, S8: series lowRe_* are one-cell runs at Re_L of 1 and 3 for 273 pairs of geometry and flow direction. Their dp_over_darcy keeps nine decimals. A_low_Re is
  extrapolated from the runs at Re_L of 1 and 3 to zero Re_L, as A(Re_L) = A - c Re_L^2. A_creeping was computed before the lowRe_* runs existed
- S8b: K_over_L2_creeping, A_creeping and chi were stored before the runs, with a = 0.45 and k = 1.25; dp_over_darcy_predicted: the law at the Re_L of the run;
  error_pct: predicted over simulated; the Ergun values use the same permeability; flagged: Smagorinsky model used or peak Mach number 0.18 or more
- S9: one row per run of the drag balance, N nodes per cell or box edge, no turbulence model, not among the 4025 runs. cells_per_edge: lattice cells in
  each direction, box for the media. Media with mode "stored field" use the flow fields of the figures, one instant for the fluctuations. mean_part and
  fluctuation_part: the two terms of equation (3.1); set: figure 7 = the runs of figures 7 and 8, comparison = earlier or finer runs that show the influence of
  the box, the grid and the averaging time; flow_through_times_averaged: length of the average; cross_term: the mean product of the Stokes flow and the change of the mean flow, zero in exact
  arithmetic; exact: 1 + mean_part + fluctuation_part; dp_over_darcy: the pressure drop from the body force; exact_over_simulated: their ratio
- S10: errors of the total pressure drop in per cent, every family or medium predicted by constants fitted without it, Re_L of 27 and above
