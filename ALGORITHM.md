# Algorithm of the four codes (Version 1)

This file describes how each code works, step by step, and what each setting does in it. The physics and the output columns are in [README.md](README.md); a worked example is in [EXAMPLE.md](EXAMPLE.md). Setting names are those of the parameter files in `inputs/`.

Contents:

1. [Shared building blocks](#1-shared-building-blocks)
2. [`loop3D_DS_model.py`](#2-loop3d_ds_modelpy)
3. [`loop3D_DS_search.py`](#3-loop3d_ds_searchpy)
4. [`radial1D_DS_model.py`](#4-radial1d_ds_modelpy)
5. [`radial1D_DS_search.py`](#5-radial1d_ds_searchpy)
6. [Defaults chosen in Version 1](#6-defaults-chosen-in-version-1)

---

## 1. Shared building blocks

All four codes follow one chain: path → plasma → emitted frequency → progenitor speed → arrival time.

```mermaid
flowchart LR
  A["path s(h)<br/>3D strand or 1D tilted ray"] --> B["corona n_e(h), T(h)<br/>T_profile, T_MK / T_grid, n0, ppf"]
  A --> C["field |B|(s)<br/>field_model / B_models, B0"]
  B --> D["emitted frequency<br/>harmonic x (nu_p | nu_B | nu_UH)<br/>relation"]
  C --> D
  B --> E["progenitor speed v(s)<br/>mode / modes"]
  C --> E
  D --> F["track t(nu) = t_start + integral ds/v<br/>from nu_start to nu_end"]
  E --> F
  F --> G["compare with the observed ridge<br/>t = C + A (nu/nu_ref)^beta"]
```

**Corona** (`core/stellar_atmos.py`). Two hydrostatic components with total base density `n0` and plane-parallel (AR) fraction `ppf`; the star is set by `Mstar`, `Rstar`, `mu`. `T_profile='isothermal'` uses one T per run (`T_MK`, or each value of `T_grid`); `'user'` integrates hydrostatic equilibrium for your `T_user(h)`, and the sound speed uses the local T.

**Emission** (`relation`, `harmonic`/`harmonics`). The emitted frequency is harmonic × ν_p, ν_B or ν_UH. One relation per run: V1 fixes the emission process and fits the rest self-consistently. With `nup` the emitted frequency depends on n_e only, so the band fixes where on the path the source emits, whatever B is. With `nuB`/`nuUH` the emitting segment moves with B0.

**Progenitor speed** (`mode`/`modes`, `rho_ratio`, `B_ratio`, `eta`). `alfven` V_A = B/√(μ0 ρ); `fast` √(V_A² + C_s²); `fast_par` max(V_A, C_s); `tube`, `kink` and `sausage` from the external-medium ratios; `constant` a fixed speed (`const_speed` in the model codes, fitted in the searches).

**Observed ridge** (`obs_nu_start`, `obs_nu_end`, `obs_t_start`, `obs_t_end`, `beta_obs`, `beta_err`, `nu_ref`). t(ν) = C + A (ν/ν_ref)^β through the two end points. The timing uncertainty σ_t(ν) is half the width of the β ± β_err band, floored at `sigma_floor_s`.

**Fitting one path** (`fit_path_grid` in `core/drift_track.py`), used by both searches:

```mermaid
flowchart TD
  P["one path: s, n_e, |B| for B0 = 1, T"] --> Q{"does nu(s) cross the band<br/>monotonically?<br/>(nuB/nuUH: for every B0)"}
  Q -- no --> X["covers_band = False<br/>no fit"]
  Q -- yes --> R["resample s, n_e, B, T on n_nu<br/>band frequencies"]
  R --> S["for every mode and every B0 in B0_grid:<br/>t_model(nu) = t_obs(nu_start) + integral ds/v"]
  R --> K["constant: weighted least squares for 1/v<br/>(score='drift_beta': end-point speed)"]
  S --> T["score per B0<br/>chi2 = mean(((t_model - t_obs)/sigma_t)^2)<br/>or drift_beta"]
  K --> T
  T --> U["best B0 (min score), B0_lo..B0_hi (score <= 1),<br/>B0_at_edge, vmed"]
  U --> V["at the best B0, on the emitting segment:<br/>B_emit min/med/max, VA_emit_med, nu_p/nu_B min/med/max"]
  V --> W["nup only: v_req(nu) of the observed ridge,<br/>B0_crit_shock, B0_crit_shock_par"]
```

- `score='chi2'` (3D default): χ² = mean(((t_model − t_obs)/σ_t)²) over `n_nu` frequencies. ≤ 1 means the model stays inside the observed timing uncertainty on average.
- `score='drift_beta'` (1D default): √(((drift − drift_obs)/`drift_tol`)² + ((β − β_obs)/β_err)²), comparing the mean drift and the power-law index of the model track.
- **Constant speed.** The speed is fitted, not scanned: t_model = t_obs[0] + k·Δs with k = 1/v from the σ-weighted least squares. With `nup` the path, and so the score, do not depend on B0. The B0 columns are then left empty, and the figures draw the B-dependent curves as bands over the explored `B0_grid`. The constant speed competes with the MHD modes only through its score.
- `B0_grid` (tuple → log grid) sets which field strengths are scanned. A best B0 on the grid edge is flagged (`B0_at_edge`), and the searches do not plot such fits.
- **Shock check** (`nup`). v_req(ν) is the speed the observed ridge needs along the path. B0_crit is the largest B0 with fast-mode Mach number v_req/V_fast ≥ 1 everywhere in the band (B0_crit_par with V_fast = max(V_A, C_s)).

**Observability** (`observability` in `core/loop3d.py`, 3D only; `view_lat_deg`, `view_lon_deg`, `beam_direction`, `beam_deg`). A point is unocculted if it is not behind the star for the observer. With `beam_direction='par'` it also needs the angle between the motion and the direction to the observer ≤ `beam_deg`; with `'perp'` it needs |angle − 90°| ≤ `beam_deg`. obs_seg_frac is the fraction of the emitting segment that passes. Observability never changes the fit or the synthetic spectrum.

---

## 2. `loop3D_DS_model.py`

One loop, one corona, one progenitor: the forward model.

```mermaid
flowchart TD
  A["param_file -> settings P"] --> B["build_loop(field_model, lat_deg, lon_deg, tilt_deg,<br/>diam, aspect, B0, vca_depth, vca_twist, strand ...)"]
  B --> C{"field_model"}
  C -- dipole --> D1["classic: depth solved from aspect,<br/>loop = field line through both feet<br/>traced: dipole at depth diam, line from the seed"]
  C -- VCA3 --> D2["two sources at depth d, twist b = 2 N_twist / sin(diam/2)<br/>classic: semi-ellipse of aspect, misalignment reported<br/>traced: line from the seed (strand_phi_deg, strand_rho)"]
  C -- open --> D3["open tube A ~ r^open_q, strand open_strand,<br/>to trace_rmax"]
  C -- user --> D4["RK4 field line of Br, Bth, Bph<br/>from (lat_deg, lon_deg)"]
  D1 --> E["near_leg_tilt: tilt or tilt+180 so the path<br/>runs on the leg nearer the observer (direction)"]
  D2 --> E
  D3 --> F
  D4 --> F
  E --> F["loop_path: s from apex to foot (down) or foot to apex (up)"]
  F --> G["n_e(h(s)), T(h(s)); nu(s) = harmonic x relation;<br/>v(s) = mode_speed(mode)"]
  G --> H["path_track: t(nu) from nu_start to nu_end, t_start"]
  H --> I["observability: unocculted, par, perp per track point"]
  I --> J["figures: _DS, _key, _emiss-reg_3D/_2Dproj, _Bfield;<br/>_track.csv, _summary.json"]
```

What each geometry setting does:

| setting | role |
|---|---|
| `lat_deg`, `lon_deg` | AR centre (HGS). With a spherically symmetric corona they change only occultation and beaming, not the track. |
| `tilt_deg` | baseline axis (−90…90°); the code flips it by 180° if needed so the progenitor runs on the near leg (`tilt_baseline_deg` in the JSON). |
| `diam` | footpoint separation, arc in R★ (= angle in rad). |
| `aspect` | strand height / half separation: the shape of the classic strand. Not used by `traced`, `open` or `user`, which report their own. |
| `strand` | `classic` or `traced` (dipole, VCA3); see §3.2 for the patch geometry. |
| `strand_phi_deg`, `strand_rho` | `traced`: the seed in patch 1. Copy them from a search's `best_per_progen-mode.csv` to redraw a searched strand. |
| `patch_frac`, `n_sep_min` | `traced`: patch radius / L_B, and the minimum VCA3 diam / depth (else stop). |
| `B0` | field scale (meaning per model in README, "What B0 means"). |
| `vca_depth`, `vca_twist` | VCA3 source depth d [R★] (None → diam/2) and twist in turns N_twist (None → b = 0.1/d, 0 → potential). |
| `n_loop`, `trace_ds`, `trace_rmax` | points along the strand; tracing step and outer radius. |
| `open_diam_Mm`, `open_q`, `open_strand` | open tube: foot diameter, expansion index, strand offset or footpoint. |
| `direction` | `down` (apex → foot, positive drift) or `up`. |
| `nu_start`, `nu_end`, `t_start` | the frequency range and start time of the model track. |
| `show_obs` and the `obs_*` settings | draw the observed ridge for comparison (no fit). |
| `view_lat_deg`, `view_lon_deg`, `beam_direction`, `beam_deg` | observer and beaming (§1). |
| `cam_view`, `field_lines`, `extra_plots`, `ridge_fwhm_s` | figure options: 3D camera, number of field lines in `_Bfield`, extra profile figures, width of the synthetic ridge. |

---

## 3. `loop3D_DS_search.py`

The 3D search fits every geometry × corona × B0 for every mode in two layers, emission then observability.

### 3.1 Overview

```mermaid
flowchart TD
  A["param_file -> P; field_model may be a list<br/>(one subfolder each)"] --> B["_geoms: diam_grid x aspect_grid<br/>(VCA3 x depth_frac (cap depth_max) x Ntwist_grid;<br/>open: open_q_grid; user: one)"]
  B --> C{"strand = 'traced'?"}
  C -- yes --> D["strand_family per (diam, depth, N_twist):<br/>n_strands random azimuths, seeds that reach<br/>each aspect and close in patch 2 (3.2)<br/>VCA3: skip diam < n_sep_min x depth"]
  C -- no --> E["one strand per geometry"]
  D --> F
  E --> F["placements = lat_grid x lon_grid x tilt_grid"]
  F --> G["per geometry (n_proc workers):<br/>build every strand at every placement"]
  G --> H["LAYER 1 (emission), per corona<br/>T_grid x n0_grid x ppf_grid x harmonics:<br/>fit_path_grid on each strand (placement-free);<br/>keep the best-scoring strand"]
  H --> I["LAYER 2 (observability), per placement and beam pattern:<br/>strands within strand_dchi2 of the best -><br/>pick the one with max obs_seg_frac"]
  I --> J["split_fits: long table (fit x mode), ranked by score;<br/>best relevant_frac of band-covering fits -> relevant_fits.csv"]
  J --> K["write_obs per study (beam_direction 'both' -> par/, perp/):<br/>relevant_obs / irrelevant_obs, seen = obs_seg_frac >= min_obs_seg_frac"]
  K --> L["summarize: acceptable = covers band, seen somewhere,<br/>VCA3 classic: misalign_med <= max_misalign<br/>-> best_per_progen-mode.csv, shock_check.csv"]
  L --> M["picks: best ranked (of best_mode if set), B0 not at edge;<br/>plus one per plot_T_extra temperature"]
  M --> N["plot_pick: rebuild loop at its best placement and strand,<br/>refit on the full path, figures + JSON + npz"]
```

Why two layers: for `dipole`, `VCA3` and `open` the corona is spherically symmetric and the field is placed relative to the footpoints, so B(s), n_e(s) and the fit are the same at every (lat, lon, tilt). The fit is done once per geometry × corona (layer 1), and the placements only decide what reaches the observer (layer 2). A `user` field is fixed on the star, so its traced line changes with (lat, lon): there every placement is its own fit and carries lat, lon, tilt in layer 1.

### 3.2 Traced strands (`strand='traced'`, dipole and VCA3)

An active region is a bundle, not one line. Each footpoint gets a circular patch on the surface; the strands are field lines that start in patch 1 and end in patch 2.

```mermaid
flowchart TD
  A["(diam, depth d, N_twist) in the canonical frame<br/>AR at lat 0, lon 0, baseline along +y"] --> B["L_B = d (VCA3) or diam (dipole at depth diam)<br/>patch radius = patch_frac x L_B"]
  B --> C{"VCA3 and diam < n_sep_min x d ?"}
  C -- yes --> X["skip geometry (log line)"]
  C -- no --> D["draw n_strands azimuths phi ~ U(0, 360)<br/>(rng seeded by strand_seed and the geometry index)"]
  D --> E["per phi: trace lines from K = 8 offsets<br/>rho = 0 .. patch radius"]
  E --> F["keep lines that land inside patch 2;<br/>aspect of each = (r_apex - cos(diam/2)) / sin(diam/2)"]
  F --> G["per target aspect in aspect_grid:<br/>interpolate rho between the bracketing lines,<br/>trace again, keep if it closes in patch 2"]
  G --> H["seeds {aspect: [(phi, rho/L_B, achieved aspect)]}"]
  H --> I["build_loop: trace the seed once (cached),<br/>rotate rigidly to each placement R = [c d c x d]"]
```

- **`patch_frac`** sets how far from the patch centre a strand may start. For VCA3, B_r falls as (1 + (ρ/d)²)^−3/2, so 0.5 keeps B_r ≥ 0.72 of the peak (0.77 → 0.5; 1.0 → 0.35).
- **`n_sep_min`** keeps the polarities apart: the other source adds 22–25 % of |B| at a footpoint for diam/d = 2, 11–12 % for 3 and 6–7 % for 4. It also stops sources being buried deeper than an AR allows.
- **`aspect_grid`** gives target heights (apex radius cos(diam/2) + aspect·sin(diam/2)); a target that no offset reaches for a given φ is skipped, and a geometry with no seed for an aspect is dropped (counted in the log).
- **`n_strands`** and **`strand_seed`**: a cheap Monte Carlo over the patch azimuth; an integer seed makes runs reproducible, `None` draws anew.
- **Layer 1** fits every strand of the geometry for each corona and keeps the one with the best score (best over modes). Its seed is in `strand_phi_deg`, `strand_rho`.
- **Layer 2**, **`strand_dchi2`**: at each placement and beam pattern, among the strands whose score is within `strand_dchi2` of that best, it takes the one with the largest obs_seg_frac. Score ties within the window are thus settled by what the observer can see. The chosen strand, its score and its footpoints are written per placement.
- The canonical-frame trick is exact because a rigid rotation maps the field and the strand together and the corona is spherically symmetric.

### 3.3 What each search setting does

| group | settings | role |
|---|---|---|
| paths | `basedir`, `outdir` | outputs go to basedir/outdir (subfolders per field model and per beam study) |
| star | `star_name`, `Mstar`, `Rstar`, `mu`, `mu_e` | gravity and mean molecular weights of the corona and the MHD speeds |
| corona | `T_profile`, `T_grid`, `n0_grid`, `ppf_grid` | the coronae scanned in layer 1 (a user T(h) replaces `T_grid`) |
| field | `field_model`, `B0_grid` | model(s) and B0 scan |
| placement | `lat_grid`, `lon_grid`, `tilt_grid` | layer-2 placements (layer 1 for `user`) |
| geometry | `diam_grid`, `aspect_grid`, `depth_frac`, `depth_max`, `Ntwist_grid` | loop geometries (`depth = min(depth_frac × diam, depth_max)`; N_twist in turns, b = 2N/sin(diam/2)) |
| strands | `strand`, `patch_frac`, `n_sep_min`, `n_strands`, `strand_seed`, `strand_dchi2` | §3.2 |
| VCA3 classic | `max_misalign` | maximum median strand-to-field angle of an acceptable pick (realistic departures from VCA3) |
| tracing | `n_loop`, `trace_ds`, `trace_rmax` | strand resolution, tracing step and outer radius |
| open tube | `open_diam_Mm`, `open_q_grid`, `open_strand` | foot diameter, expansion indices, strand offset [Mm] |
| progenitor | `modes`, `rho_ratio`, `B_ratio`, `eta`, `direction` | modes fitted; kink/sausage medium; path direction |
| emission | `relation`, `harmonics` | one relation per run; harmonics scanned |
| ridge | `obs_*`, `beta_obs`, `beta_err`, `nu_ref`, `sigma_floor_s`, `n_nu` | observed ridge, timing uncertainty, number of band frequencies |
| score | `score`, `drift_tol` | `chi2` or `drift_beta` (`drift_tol` is its drift scale [MHz/s]) |
| observer | `view_lat_deg`, `view_lon_deg`, `beam_direction`, `beam_deg`, `min_obs_seg_frac` | layer 2 |
| ranking | `relevant_frac`, `best_mode` | share of band-covering fits saved as relevant; mode restriction of the picks |
| figures | `plot_T_extra`, `field_lines`, `cam_view`, `extra_plots`, `ridge_fwhm_s` | extra picks at fixed T (misalignment ignored), figure options |
| speed | `n_proc` | worker processes (1 serial, None all cores) |

### 3.4 The pick figures

`plot_pick` rebuilds the pick's loop at its best seen placement (with the strand chosen there), refits it on the full-resolution path and plots it. For MHD modes B0 is the refitted best value. For `constant` with `nup`, B0 is not constrained: the title gives the fitted speed with "B0 not constrained (explored lo–hi G)", the ν_B, ν_UH, |B|, V_a and V_fast curves become bands over the `B0_grid` range, the colour bars show |B|/B0, and the JSON keeps `B0_explored_G` with B0 empty.

---

## 4. `radial1D_DS_model.py`

```mermaid
flowchart TD
  A["param_file -> P"] --> B["height grid h_min..h_max step dh;<br/>path s = R* |dh| / cos_theta (direction)"]
  B --> C["corona n_e(h), T(h)"]
  C --> D["for each B model in B_models and B0 in B0_list:<br/>B(h) = B_radial_1D (L_B, alpha, open_closed_ratio,<br/>multipole_coeff, or B_user)"]
  D --> E["nu(h) = harmonic x relation; v(h) = mode_speed(mode)"]
  E --> F["path_track from nu_start to nu_end"]
  F --> G["outdir: combined _DS, _tracks.csv, _summary.json;<br/>per model subfolder: _DS, _key, (_profiles)"]
```

| setting | role |
|---|---|
| `B_models`, `B0_list` | field models and B0 values: one track per (B model, B0) (`user`: B0 not used) |
| `L_B`, `alpha`, `open_closed_ratio`, `multipole_coeff` | shape of B(h): scale length [R★], power-law index, K1/K2 at h = 0, multipole weights |
| `h_min`, `h_max`, `dh` | height range and step [R★] |
| `cos_theta` | strand inclination: a step ds climbs dh = ds cos θ |
| `mode`, `const_speed`, `direction`, `relation`, `harmonic` | progenitor and emission |
| `nu_start`, `nu_end`, `t_start`, `show_obs`, `obs_*` | track range and the observed ridge drawn for comparison |

---

## 5. `radial1D_DS_search.py`

```mermaid
flowchart TD
  A["param_file -> P; each B model in B_models<br/>gets its own subfolder"] --> B["field_specs: B model x L_B_grid<br/>(x alpha_grid, open_closed_ratio_grid where used)"]
  B --> C["grid: specs x T_grid x n0_grid x ppf_grid<br/>x harmonics x cos_theta_grid (n_proc workers)"]
  C --> D["per grid point: path for cos_theta, n_e, B for B0 = 1;<br/>fit_path_grid over B0_grid for every mode<br/>(user B model: one B0 = 1)"]
  D --> E["split_fits -> relevant_fits.csv / irrelevant_fits.csv"]
  E --> F["best_per_progen-mode.csv; best_per_cos_theta.csv;<br/>best_score_vs_cos_theta.png"]
  F --> G["plot_pick for the top n_best_plots<br/>(and the best per cos_theta if plot_best_per_cos_theta)"]
```

- The settings follow the 1D model's (§4), with grids in place of single values, and the search settings of §3.3 (`score`, `drift_tol`, `n_nu`, `relevant_frac`, `best_mode`, `n_proc`).
- No placement and no observability: the 1D strand has no position on the star.
- `cos_theta_grid` maps how well a tilted strand can match the drift; `best_per_cos_theta.csv` and its figure show the best score at each tilt.
- Constant-speed picks with `nup` use the same B-range figures as the 3D search (§3.4).

---

## 6. Defaults chosen in Version 1

| setting | default | why |
|---|---|---|
| `strand` | `'classic'` | reproduces the earlier runs (run 2) exactly |
| `patch_frac` | 0.5 | patch where B_r ≥ 0.72 of its peak (VCA3) |
| `n_sep_min` | 3 | other-source contamination at a footpoint ≤ ~12 % (5–7 % radial) |
| `n_strands`, `strand_seed` | 5, 0 | cheap Monte Carlo over the patch, reproducible |
| `strand_dchi2` | 0.1 | strands this close in score are indistinguishable by the data; visibility decides |
| N_twist length L | π sin(diam/2) | the semicircle over the footpoints, so b = 2 N_twist / sin(diam/2) needs no iteration; `Ntwist_strand` gives the turns along the actual strand |
| dipole `traced` depth | L_B = diam | its surface B_r peaks are then about diam apart, at the footpoints |
| `Ntwist_grid` | [None, 0.0] | Aschwanden's b = 0.1/d and the potential field |
| `beam_direction`, `beam_deg` | None, 60° | occultation only unless asked |
| `score` | `chi2` (3D), `drift_beta` (1D) | as in the original scripts |

Not in Version 1, planned for Version 2: the emission mechanism as an output (from ν_p/ν_B along the strand against the line-of-sight and beam angles), and propagation (near-source scattering, temporal and frequency broadening, light travel time).
