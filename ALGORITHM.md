# Algorithm of the four codes (Version 1)

This file describes how each code works, step by step, and what each setting does in it. The physics and the output columns are in [README.md](README.md); a worked example is in [EXAMPLE.md](EXAMPLE.md). Setting names are those of the parameter files in `inputs/`. The flowcharts are PNGs in `docs/flowcharts/`.

Contents:

1. [Shared building blocks](#1-shared-building-blocks)
2. [`loop3D_DS_model.py`](#2-loop3d_ds_modelpy)
3. [`loop3D_DS_search.py`](#3-loop3d_ds_searchpy)
4. [`radial1D_DS_model.py`](#4-radial1d_ds_modelpy)
5. [`radial1D_DS_search.py`](#5-radial1d_ds_searchpy)
6. [Defaults chosen in Version 1](#6-defaults-chosen-in-version-1)

Appendix A. [Open-tube strands: frame and mirror symmetry](#appendix-a-open-tube-strands-frame-and-mirror-symmetry)

---

## 1. Shared building blocks

All four codes follow one chain: path → plasma → emitted frequency → progenitor speed → arrival time.

![Model chain shared by all four codes](docs/flowcharts/fig1_shared_chain.png)

**Corona** (`core/stellar_atmos.py`). Two hydrostatic components with total base density `n0` and plane-parallel (AR) fraction `ppf`; the star is set by `Mstar`, `Rstar`, `mu` (mean mass per particle) and `mu_e` (mean mass per electron). `T_profile='isothermal'` uses one T per run (`T_MK`, or each value of `T_grid`); `'user'` integrates hydrostatic equilibrium for your `T_user(h)`, and the sound speed uses the local T.

**Emission** (`relation`, `harmonic`/`harmonics`). The emitted frequency is harmonic × ν_p, ν_B or ν_UH. One relation per run: V1 fixes the emission process and fits the rest self-consistently. With `nup` the emitted frequency depends on n_e only, so the band fixes where on the path the source emits, whatever B is. With `nuB`/`nuUH` the emitting segment moves with B0.

**Progenitor speed** (`mode`/`modes`, `rho_ratio`, `B_ratio`, `eta`). `alfven` V_A = B/√(μ0 ρ) with ρ = `mu_e` m_p n_e; C_s = √(γ k_B T/(`mu` m_p)), γ = 5/3; `fast` √(V_A² + C_s²); `fast_par` max(V_A, C_s); `tube`, `kink` and `sausage` from the external-medium ratios; `constant` a fixed speed (`const_speed` in the model codes, fitted in the searches).

**Observed burst drift** (`obs_nu_start`, `obs_nu_end`, `obs_t_start`, `obs_t_end`, `beta_obs`, `beta_err`, `nu_ref`). t(ν) = C + A (ν/ν_ref)^β through the two end points. The timing uncertainty σ_t(ν) is half the width of the β ± β_err band, floored at `sigma_floor_s`.

**Fitting one path** (`fit_path_grid` in `core/drift_track.py`), used by both searches:

![fit_path_grid: fitting one path](docs/flowcharts/fig2_fit_path_grid.png)

- `score='chi2'` (3D default): χ² = mean(((t_model − t_obs)/σ_t)²) over `n_nu` frequencies. ≤ 1 means the model stays inside the observed timing uncertainty on average.
- `score='drift_beta'` (1D default): √(((drift − drift_obs)/`drift_tol`)² + ((β − β_obs)/β_err)²), comparing the mean drift and the power-law index of the model track.
- **Constant speed.** The speed is fitted, not scanned: t_model = t_obs[0] + k·Δs with k = 1/v from the σ-weighted least squares (with `score='drift_beta'`: the end-point speed, path length over the observed duration). With `nup` the path, and so the score, do not depend on B0. The B0 columns are then left empty, and the figures draw the B-dependent curves as bands over the explored `B0_grid`. The constant speed competes with the MHD modes only through its score.
- `B0_grid` (tuple → log grid) sets which field strengths are scanned. A best B0 on the grid edge is flagged (`B0_at_edge`), and the searches do not plot such fits.
- **Shock check** (`nup`). v_req(ν) is the speed the observed burst drift needs along the path. B0_crit is the largest B0 with fast-mode Mach number v_req/V_fast ≥ 1 everywhere in the band (B0_crit_par with V_fast = max(V_A, C_s)); it is 0 when v_req ≤ C_s somewhere in the band, so that no B0 gives a shock.

**Observability** (`observability` in `core/loop3d.py`, 3D only; `view_lat_deg`, `view_lon_deg`, `beam_direction`, `beam_deg`). A point is unocculted if it is not behind the star for the observer. With `beam_direction='par'` it also needs the angle between the motion and the direction to the observer ≤ `beam_deg`; with `'perp'` it needs |angle − 90°| ≤ `beam_deg`. obs_seg_frac is the fraction of the emitting segment that passes. Observability never changes the fit or the synthetic spectrum.

---

## 2. `loop3D_DS_model.py`

One loop, one corona, one progenitor: the forward model.

![loop3D_DS_model.py flow](docs/flowcharts/fig3_loop3D_model.png)

What each geometry setting does:

| setting | role |
|---|---|
| `lat_deg`, `lon_deg` | AR centre (HGS). With a spherically symmetric corona they change only occultation and beaming, not the track. |
| `tilt_deg` | baseline axis (−90…90°); the code flips it by 180° if needed so the progenitor runs on the near leg (`tilt_baseline_deg` in the JSON). |
| `diam` | footpoint separation, arc in R★ (= angle in rad). |
| `aspect` | strand height / half separation: the shape of the classic strand. Not used by `traced`, `open` or `user`; traced and user lines report their own (from their own footpoints). |
| `strand` | `classic` or `traced` (dipole, VCA3, open); see §3.2 for the patch geometry. |
| `strand_phi_deg`, `strand_rho` | `traced`: the seed in patch 1 (open: in the foot circle; `open_strand` is then not used). Copy them from a search's `best_per_progen-mode.csv` to redraw a searched strand. |
| `patch_frac`, `n_sep_min` | `traced`: patch radius / L_B, and the minimum VCA3 diam / depth (else stop). |
| `B0` | field scale (meaning per model in README, "What B0 means"). |
| `vca_depth`, `vca_twist` | VCA3 source depth d [R★] (None → diam/2) and twist in turns N_twist (None → b = 0.1/d, 0 → potential). |
| `n_loop`, `trace_ds`, `trace_rmax` | points along the strand; tracing step and outer radius. |
| `open_diam_Mm`, `open_q`, `open_strand` | open tube: foot diameter, expansion index, strand offset or footpoint (`classic`). |
| `direction` | `down` (apex → foot, positive drift) or `up`. |
| `nu_start`, `nu_end`, `t_start` | the frequency range and start time of the model track. |
| `show_obs` and the `obs_*` settings | draw the observed burst drift for comparison (no fit). |
| `view_lat_deg`, `view_lon_deg`, `beam_direction`, `beam_deg` | observer and beaming (§1). |
| `cam_view`, `field_lines`, `extra_plots`, `ridge_fwhm_s` | figure options: 3D camera, number of field lines in `_Bfield`, extra profile figures, width of the synthetic burst drift. |

**Outputs** (in basedir/outdir, file names start with `out_tag`):

| file | made when | content |
|---|---|---|
| `_DS.png` | always | t–ν track with its power-law fit, synthetic dynamic spectrum, observed burst drift if `show_obs` |
| `_key.png` | always | (a) h(s), (b) n_e and \|B\|, (c) progenitor speed with V_a, V_fast, C_s, (d) track over the observed burst drift |
| `_emiss-reg_3D.png`, `_emiss-reg_2Dproj.png` | always | loop and emitting segment in 3D and projected for the observer, with beaming |
| `_Bfield.png` | `field_lines` > 0 | field structure around the loop |
| `_profiles.png`, `_radial.png`, `_radial_UH.png` | `extra_plots` | profiles along the path; ν_p, ν_B, ν_UH versus height |
| `_track.csv` | always | tabulated track: t_s, nu_MHz, s_Mm, h_Rstar, ne_cm3, B_G, T_MK, v_Mm_s, visible, obs_par, obs_perp |
| `_summary.json` | always | settings and track summary (tilt_baseline_deg, duration_s, mean_drift_MHz_s, beta, emitting_obs_seg_frac, ...) |

---

## 3. `loop3D_DS_search.py`

The 3D search fits every geometry × corona × B0 for every mode in two layers, emission then observability.

### 3.1 Overview

![loop3D_DS_search.py flow](docs/flowcharts/fig4_loop3D_search.png)

Why two layers: for `dipole`, `VCA3` and `open` the corona is spherically symmetric and the field is placed relative to the footpoints, so B(s), n_e(s) and the fit are the same at every (lat, lon, tilt). The fit is done once per geometry × corona (layer 1), and the placements only decide what reaches the observer (layer 2). A `user` field is fixed on the star, so its traced line changes with (lat, lon): there every placement is its own fit and carries lat, lon, tilt in layer 1.

### 3.2 Traced strands (`strand='traced'`: dipole, VCA3, open)

An active region is a bundle, not one line. Each footpoint gets a circular patch on the surface; the strands are field lines that start in patch 1 and end in patch 2.

![Traced strands](docs/flowcharts/fig5_traced_strands.png)

- **`patch_frac`** sets how far from the patch centre a strand may start. For VCA3, B_r falls as (1 + (ρ/d)²)^−3/2, so 0.5 keeps B_r ≥ 0.72 of the peak (0.77 → 0.5; 1.0 → 0.35).
- **`n_sep_min`** keeps the polarities apart: the other source adds 22–25 % of |B| at a footpoint for diam/d = 2, 11–12 % for 3 and 6–7 % for 4. It also stops sources being buried deeper than an AR allows.
- **`n_strands`** sets the patch grid (`patch_grid`, `grid_cells`): m × m cells over the bounding square of patch 1, m = ceil(√max(`n_strands`, 9)), default 3 × 3; cells outside the patch are left out. x is the baseline direction away from footpoint 2 (φ = 0), y 90° counter-clockwise seen from above. Nothing is random.
- **Tries per cell:** the centre, then the 4 points halfway from the centre to the corners (those inside the patch), all cells traced together per round. The first line that closes inside patch 2 with its aspect in the range is the cell's strand; a cell with none is dropped. At most one strand per cell, so similar lines are not oversampled.
- **`aspect_grid`** is a cut, not a grid, for traced strands: the range (lo, hi) of the line's own aspect, (r_apex − cos(s/2)) / sin(s/2) with s the separation of its own footpoints (`loop_aspect`). `None` = any (the log lists each geometry's aspect range: the heights the field allows); `(3, None)` = tall loops only; a list = its min..max. Aspect is therefore a result of the field, not a target, and geometries are (diam, depth, N_twist) only. A geometry without strands is dropped (logged).
- **Layer 1** fits every strand of the geometry for each corona and keeps the one with the best score (best over modes). Its seed is in `strand_phi_deg`, `strand_rho`.
- **Layer 2**, **`strand_dchi2`**: at each placement and beam pattern, among the strands whose score is within `strand_dchi2` of that best, it takes the one with the largest obs_seg_frac. Score ties within the window are thus settled by what the observer can see. The chosen strand, its score and its footpoints are written per placement.
- The canonical-frame trick is exact because a rigid rotation maps the field and the strand together and the corona is spherically symmetric.

**Open tube (`strand='traced'`, `field_model='open'`).** The foot circle (`open_diam_Mm`) is the patch, gridded the same way; a footpoint is (φ, ρ), φ from the observer direction, ρ per foot radius. The same footpoints serve every q; no aspect cut, and `open_strand` is not used. Open-field strands are symmetric about the plane formed by the line-of-sight vector and the tube axis, so the cells whose strands repeat another's curvature and viewing orientation are removed (6 of 9 traced). See [Appendix A](#appendix-a-open-tube-strands-frame-and-mirror-symmetry) for details.

### 3.3 What each search setting does

| group | settings | role |
|---|---|---|
| paths | `basedir`, `outdir` | outputs go to basedir/outdir (subfolders per field model and per beam study) |
| star | `star_name`, `Mstar`, `Rstar`, `mu`, `mu_e` | gravity and mean molecular weights of the corona and the MHD speeds |
| corona | `T_profile`, `T_grid`, `n0_grid`, `ppf_grid` | the coronae scanned in layer 1 (a user T(h) replaces `T_grid`) |
| field | `field_model`, `B0_grid` | model(s) and B0 scan |
| placement | `lat_grid`, `lon_grid`, `tilt_grid` | layer-2 placements (layer 1 for `user`) |
| geometry | `diam_grid`, `aspect_grid`, `depth_frac`, `depth_max`, `Ntwist_grid` | loop geometries (`depth = min(depth_frac × diam, depth_max)`; N_twist in turns, b = 2N/sin(diam/2)); for `traced`, `aspect_grid` is the aspect cut (§3.2) |
| strands | `strand`, `patch_frac`, `n_sep_min`, `n_strands`, `strand_dchi2` | §3.2 |
| VCA3 classic | `max_misalign` | maximum median strand-to-field angle of an acceptable pick (realistic departures from VCA3) |
| tracing | `n_loop`, `trace_ds`, `trace_rmax` | strand resolution, tracing step and outer radius |
| open tube | `open_diam_Mm`, `open_q_grid`, `open_strand` | foot diameter, expansion indices, strand offset [Mm] (`classic`; `traced` samples the foot circle, §3.2) |
| progenitor | `modes`, `rho_ratio`, `B_ratio`, `eta`, `direction` | modes fitted; kink/sausage medium; path direction |
| emission | `relation`, `harmonics` | one relation per run; harmonics scanned |
| burst drift | `obs_*`, `beta_obs`, `beta_err`, `nu_ref`, `sigma_floor_s`, `n_nu` | observed burst drift, timing uncertainty, number of band frequencies |
| score | `score`, `drift_tol` | `chi2` or `drift_beta` (`drift_tol` is its drift scale [MHz/s]) |
| observer | `view_lat_deg`, `view_lon_deg`, `beam_direction`, `beam_deg`, `min_obs_seg_frac` | layer 2 |
| ranking | `relevant_frac`, `best_mode` | share of band-covering fits saved as relevant; mode restriction of the picks |
| figures | `plot_T_extra`, `field_lines`, `cam_view`, `extra_plots`, `ridge_fwhm_s` | extra picks at fixed T (misalignment ignored), figure options |
| speed | `n_proc` | worker processes (1 serial, None all cores) |

### 3.4 The pick figures

`plot_pick` rebuilds the pick's loop at its best seen placement (with the strand chosen there), refits it on the full-resolution path and plots it. For MHD modes B0 is the refitted best value. For `constant` with `nup`, B0 is not constrained: the title gives the fitted speed with "B0 not constrained (explored lo–hi G)", the ν_B, ν_UH, |B|, V_a and V_fast curves become bands over the `B0_grid` range, the colour bars show |B|/B0, and the JSON keeps `B0_explored_G` with B0 empty.

### 3.5 Outputs

Folders: basedir/outdir, then `<field_model>/` when `field_model` lists several (outdir then also gets the combined `relevant_fits.csv` and `best_per_progen-mode.csv`), then `par/` and `perp/` when `beam_direction='both'`. Column definitions: README, "Output tables (CSV columns)".

| file | layer | made when | content |
|---|---|---|---|
| `relevant_fits.csv`, `irrelevant_fits.csv` | 1 | always | tabulated: one row per fit_id × progen_mode, ranked by score; geometry (diam, aspect, depth, N_twist, open_q, strand_phi_deg, strand_rho), corona (T_MK, n0, ppf, harm), fit (score, chi2, B0, B0_lo, B0_hi, vmed, B0_at_edge, B_emit_*, VA_emit_med, nup_nuB_*), path_Mm, h_start, h_end, and for `nup` vreq_*, B0_crit_shock(_par). The best `relevant_frac` of the band-covering rows are relevant. |
| `relevant_obs[_<beam>].csv`, `irrelevant_obs[_<beam>].csv` | 2 | always | tabulated: one row per fit_id × placement: fit_id, fit_rank, lat, lon, tilt, tilt_baseline, obs_seg_frac, los_med_deg, beam_angle_med_deg, seen, foot1/2_lat/lon, and for `traced` strand_phi_deg, strand_rho, strand_score |
| `best_per_progen-mode.csv` | 1+2 | an acceptable fit exists | tabulated: best seen (and, VCA3 classic, aligned) fit of each mode with its best placement |
| `shock_check.csv` | 1+2 | `relation='nup'` | tabulated per T_MK: n, B0crit_med, B0crit_max, B0crit_par_med, B0crit_par_max, vreq_med |
| `best_DS.png`, `best_key.png` | picks | always | the pick `best` (best rank, or of `best_mode`, B0 not at the grid edge), as in §2 |
| `likely_emiss-reg_3D.png`, `likely_emiss-reg_2Dproj.png` | picks | always | emitting segment at the pick's best seen placement ("likely": only the searched placements were tried) |
| `best_Bfield.png` | picks | `field_lines` > 0 | field structure |
| `best_speeds_mach.png` | picks | `relation='nup'` | speed the burst drift needs vs V_a, V_fast, C_s, and the fast Mach number |
| `best_profiles.png`, `best_radial.png`, `best_radial_UH.png` | picks | `extra_plots` | as in §2 |
| `best_model.json`, `best_arrays.npz` | picks | always | the pick's fit row and refit summary; track and fit arrays |
| `best_T<T>_*`, `likely_T<T>_*` (same set) | picks | `plot_T_extra` set (isothermal) | best pick at each extra temperature (misalignment ignored) |

---

## 4. `radial1D_DS_model.py`

![radial1D_DS_model.py flow](docs/flowcharts/fig6_radial1D_model.png)

| setting | role |
|---|---|
| `B_models`, `B0_list` | field models and B0 values: one track per (B model, B0) (`user`: B0 not used) |
| `L_B`, `alpha`, `open_closed_ratio`, `multipole_coeff` | shape of B(h): scale length [R★], power-law index, K1/K2 at h = 0, multipole weights |
| `h_min`, `h_max`, `dh` | height range and step [R★] |
| `cos_theta` | strand inclination: a step ds climbs dh = ds cos θ |
| `mode`, `const_speed`, `direction`, `relation`, `harmonic` | progenitor and emission |
| `nu_start`, `nu_end`, `t_start`, `show_obs`, `obs_*` | track range and the observed burst drift drawn for comparison |

**Outputs** (in basedir/outdir, file names start with `out_tag`; with several tracks, one subfolder per (B model, B0)):

| file | where | made when | content |
|---|---|---|---|
| `_DS.png` | outdir | always | all tracks together, synthetic dynamic spectrum, observed burst drift if `show_obs` |
| `_DS.png` | subfolder | several tracks | that track alone |
| `_key.png` | subfolder (outdir if one track) | always | h(s), n_e and \|B\|, progenitor speed, track over the observed burst drift |
| `_profiles.png` | subfolder (outdir if one track) | `extra_plots` | profiles along the path |
| `_tracks.csv` | outdir | always | tabulated: every track point of every (B model, B0) |
| `_summary.json` | outdir | always | settings and per-track summary (h_start_Rstar, h_end_Rstar, duration_s, mean_drift_MHz_s, beta, path_Mm, v_med_Mm_s, v_radial_med_Mm_s) |

---

## 5. `radial1D_DS_search.py`

![radial1D_DS_search.py flow](docs/flowcharts/fig7_radial1D_search.png)

- The settings follow the 1D model's (§4), with grids in place of single values, and the search settings of §3.3 (`score`, `drift_tol`, `n_nu`, `relevant_frac`, `best_mode`, `n_proc`).
- No placement and no observability: the 1D strand has no position on the star.
- `cos_theta_grid` maps how well a tilted strand can match the drift; `best_per_cos_theta.csv` and its figure show the best score at each tilt.
- Constant-speed picks with `nup` use the same B-range figures as the 3D search (§3.4).

**Outputs** (in basedir/outdir; with several `B_models`, one subfolder each, and outdir gets the combined `relevant_fits.csv` and `best_per_progen-mode.csv`). Column definitions: README, "Output tables (CSV columns)".

| file | made when | content |
|---|---|---|
| `relevant_fits.csv`, `irrelevant_fits.csv` | always | tabulated: one row per grid point × progen_mode, ranked by score: B_model, L_B, alpha, open_closed_ratio, T_MK, n0, ppf, harm, cos_theta, score, chi2, B0, B0_lo, B0_hi, vmed, B0_at_edge, B_emit_*, VA_emit_med, nup_nuB_*, and for `nup` vreq_med, B0_crit_shock(_par) |
| `best_per_progen-mode.csv` | a fit covers the band | tabulated: best fit of each mode |
| `best_per_cos_theta.csv` | a fit covers the band | tabulated: best fit at each cos_theta (of `best_mode` if set) |
| `best_score_vs_cos_theta.png` | a fit covers the band | best score versus strand tilt |
| `best_<NN>_DS.png`, `best_<NN>_key.png` | top `n_best_plots` picks | as in §2 |
| `best_costheta_<c>_*` (same set) | `plot_best_per_cos_theta` | best pick at each cos_theta |
| `<pick>_speeds_mach.png` | `relation='nup'`, B model not `user` | speed the burst drift needs vs V_a, V_fast, C_s, and the fast Mach number |
| `<pick>_profiles.png`, `<pick>_radial.png`, `<pick>_radial_UH.png` | `extra_plots` | profiles along the path; ν_p, ν_B, ν_UH versus height |
| `<pick>_model.json` | every pick | the pick's fit row and refit summary (no npz in 1D) |

---

## 6. Defaults chosen in Version 1

| setting | default | why |
|---|---|---|
| `strand` | `'classic'` | reproduces the earlier runs (run 2) exactly |
| `patch_frac` | 0.5 | patch where B_r ≥ 0.72 of its peak (VCA3) |
| `n_sep_min` | 3 | other-source contamination at a footpoint ≤ ~12 % (5–7 % radial) |
| `n_strands` | 9 | a 3 × 3 patch grid, its centre cell on the patch centre (the open axis); deterministic |
| `aspect_grid` (traced) | the template list → 0.5–10 | a wide cut; set `None` to see what each field allows, `(lo, None)` for tall loops |
| `strand_dchi2` | 0.1 | strands this close in score are indistinguishable by the data; visibility decides |
| N_twist length L | π sin(diam/2) | the semicircle over the footpoints, so b = 2 N_twist / sin(diam/2) needs no iteration; `Ntwist_strand` gives the turns along the actual strand |
| dipole `traced` depth | L_B = diam | its surface B_r peaks are then about diam apart, at the footpoints |
| `Ntwist_grid` | [None, 0.0] | Aschwanden's b = 0.1/d and the potential field |
| `beam_direction`, `beam_deg` | None, 60° | occultation only unless asked |
| `score` | `chi2` (3D), `drift_beta` (1D) | as in the original scripts |

Not in Version 1, planned for Version 2: the emission mechanism as an output (from ν_p/ν_B along the strand against the line-of-sight and beam angles), and propagation (near-source scattering, temporal and frequency broadening, light travel time).

## Appendix A. Open-tube strands: frame and mirror symmetry

![Open-tube strands and their mirror symmetry](docs/flowcharts/fig8_open_tube_strands.png)

**Frame.** The cross-section plane is perpendicular to the tube axis **a** (radial through the footpoint centre). **x** is the line of sight **o** projected onto it, **x** = (**o** − (**o**·**a**)**a**) / |**o** − (**o**·**a**)**a**| (φ = 0°), and **y** = **a** × **x** (φ = 90°, counter-clockwise seen from above). So **o** = sin β **x** + cos β **a**, with β the angle between the axis and the line of sight, has no **y** component. Each line keeps its φ (B_φ = 0) while ρ grows as z^(q/2), so the frame holds on every cross-section. An observer straight above the axis (β = 0) has no projection; **x** then falls back to north, and every φ is equivalent.

**Mirror plane.** **x** and **a** span the plane that holds the line of sight and the axis (a). It cuts each cross-section along the x line (b). On any perpendicular to the x line, the two points at ±y are mirror images: 45° ↔ 315°, 90° ↔ 270°, 135° ↔ 225°; points on the x line (0°, the axis, 180°) are their own mirror. The tube and the star are symmetric about this plane and it holds **o**, so a pair has the same r, n, ν_p, |B| and ν_B along the path, the same occultation, and the same angle between its motion (along B) and **o**, hence the same beam test (c, d). Only its sideways drift on the sky flips, which nothing in the code uses. So only cells with y ≥ 0 are traced.

**0° vs 180°** are not a pair: for q > 2 one bends toward the observer and the other away (c), so both are fitted.

This needs a radial axis (the plane then holds the stellar centre); a tilted tube would need the full grid.
