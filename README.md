# Stellar_radioDS_analysis

**A living modelling project.** The code changes as the models grow; changes are listed in [CHANGELOG.md](CHANGELOG.md), and the current status and open items are at the end of this file. For a worked example on AB Dor A, with commands, numbers and figures, see **[EXAMPLE.md](EXAMPLE.md)**; for the algorithm of each code, with flowcharts and the role of every setting, see **[ALGORITHM.md](ALGORITHM.md)**.

**Version 1 (v1.0, 2026-12-17).** V1 fixes the emission process per run (`relation`, `harmonics`) and fits it self-consistently to the data. It writes everything a mechanism study needs (ν_p/ν_B along the strand, the plasma and MHD speeds, and the line-of-sight and beam angles of the moving source); Version 2 is to use these to make the emission mechanism an output, and to add propagation (scattering, temporal and frequency broadening).

Forward models and parameter searches for drifting coherent radio bursts on stars. A progenitor (MHD disturbance or constant-speed driver) moves along a coronal magnetic strand. The emitted frequency, harmonic × (ν_p | ν_B | ν_UH), changes with the local plasma along the way and traces a track in the dynamic spectrum. The searches fit that track to an observed burst drift t = C + A (ν/ν_ref)^β.

The main products of every model and of the best models of every search:

- **`_key.png`**, along the progenitor path, with the path coordinate s on the bottom axis and the radial height h on the top axis:
  - (a) the characteristic frequencies ν_p, ν_B and ν_UH, with the observed band and the emitting segment;
  - (b) n_e (left axis) and |B| (right axis);
  - (c) the progenitor speed with V_a, V_fast = √(V_a² + C_s²) and C_s;
  - (d) the drift track over the observed burst drift.
- **`_DS.png`**: the track with its power-law fit, and a synthetic dynamic spectrum. The spectrum (grey scale) puts, at each frequency, a Gaussian in time of FWHM `ridge_fwhm_s` around the track (peak 1, arbitrary units: no emissivity or flux); the observed drift is orange dashed in both panels (left: with its β band in grey; right: with ±σ_t orange dotted).
- **`_emiss-reg_3D.png`** and **`_emiss-reg_2Dproj.png`** (3D only): the emission region, the loop with its emitting segment, in 3D and projected on the observer's sky plane. In the 3D search these are named `likely_*`, since the search covers only the placements you give.
- **`_Bfield.png`** (3D only): the chosen field model drawn with many field lines (`field_lines`), with the progenitor's strand; for dipole and VCA3 the lines start in footpoint patch 1 and end in patch 2, both outlined.
- For constant-speed picks with `relation='nup'`, B does not enter the fit: the figures give the fitted n0, ppf, T and speed, and draw ν_B, ν_UH, |B|, V_a and V_fast as bands over the explored `B0_grid` range.
- **`_speeds_mach.png`** (searches, ν_p): the speed the observed burst drift needs against the MHD speeds, and the fast-mode Mach number.

All figures share one style (`core/plot_style.py`): paper-size fonts, no grids, few ticks, legends kept clear of the data.

There are two geometries:

- **3D loop**: a loop on the stellar sphere (star-centred axes: z along the rotation axis, x toward lon 0; lat/lon as in Heliographic Stonyhurst) at an active region given by lat, lon, tilt, footpoint separation and aspect. The field model is one of:
  - **`dipole`**: a buried point dipole, B = k/r³ (2 cos θ r̂ + sin θ θ̂). The moment m lies along the footpoint baseline, so the tilt orients m. With `strand='classic'` (default) the depth is solved so that the dipole field line through both footpoints has the requested aspect, and the loop *is* that field line (zero misalignment); with `'traced'` the dipole sits at depth L_B = diam and the strand is a patch-sampled field line (below). B0 = |B| at footpoint 1.
  - **`VCA3`**: two buried VCA3-NLFFF sources (Aschwanden 2019) of opposite sign under the footpoints. With `strand='classic'` (default) the strand is a prescribed semi-ellipse of the given aspect filled with |B|, and the strand-to-field misalignment is reported and cut at `max_misalign`; with `'traced'` it is a patch-sampled VCA3 field line (below). B0 = source strength.
  - **`open`**: an open flux tube, cylindrically symmetric with a circular cross-section, its axis radial at (lat, lon). On the axis B = B0 r^−q, and the cross-section grows as r^q so that the flux B·A is constant (`open_q`; q = 2 is radial). The field is B_z = B0 z^−q, B_ρ = (q/2) B0 ρ z^(−q−1), which is divergence-free; its field lines are ρ ∝ z^(q/2). Set the footpoint diameter `open_diam_Mm` [Mm] and the strand the progenitor follows, `open_strand`: either an offset [Mm] from the axis (+ toward the observer; the strand bends toward the observer) or a footpoint (lat, lon) inside the circle. With `strand='traced'` the search samples one footpoint per cell of a square grid over the foot circle instead, skipping the cells that mirror others across the plane of the axis and the line of sight (ALGORITHM Appendix A), so off-axis strands, which diverge for q > 2, enter the fit. The tube ends at `trace_rmax`. B0 = |B| on the axis at the surface. The axis strand equals the 1D `powerlaw` model with L_B = 1 and α = q. For a large q the tube is wide high up, so the thin-tube picture holds only near the base.
  - **`user`**: your own field, given as the functions `Br(r,th,ph)`, `Bth(r,th,ph)` and `Bph(r,th,ph)` in the parameter file. Their coordinates are star-centred spherical: r in R★ from the centre, th the colatitude from the rotation axis, ph the longitude in the lat/lon frame, angles in radians. The loop is the field line traced (RK4) from the footpoint at (lat, lon) until it returns to the surface (closed) or reaches `trace_rmax` (open). B0 = |B| at that footpoint, so the field is scaled. tilt, separation and aspect are not used: the traced separation and aspect are reported. Because the line depends on where it starts, the 3D search fits each (lat, lon) on its own.
- **1D radial**: radial profiles n_e(h) and |B|(h), r = 1 + h, q = 1 + h/L_B, with `B_models`:

  | B_model | B(h) | inputs |
  |---|---|---|
  | `open` | B0 r⁻², radial open field (L_B = 1 by construction) | B0 |
  | `dipole` | B0 q⁻³ (Aschwanden's B_foot (1+h/h_D)⁻³) | B0, L_B |
  | `powerlaw` | B0 q^−α, α > 0 (any other fall-off, e.g. α = 2) | B0, L_B, alpha |
  | `open_closed` | K1 r⁻² + K2 q^−α, α > 2 | B0 = K1+K2 and open_closed_ratio = K1/K2, both at h = 0; L_B, alpha |
  | `multipole` | B0 Σ c_l q^-(l+2) | B0, L_B, multipole_coeff |
  | `user` | your `def B_user(h)` in the parameter file (h in R★ → G) | — |

  The strand is tilted by θ from the radial direction: a step ds along it climbs dh = ds cos θ, so t = ∫ R★|dh| / (cos θ · v).

### VCA3 geometry

![VCA3 geometry](docs/vca3_geometry.png)

The `VCA3` field is the sum of two buried sources of the vertical-current approximation NLFFF (VCA3-NLFFF; Aschwanden 2019, Eqs. 18–21), one under each footpoint, of strength +B0 and −B0. Panel (a) is drawn in the plane through the two footpoints and the star centre O; panel (b) is one source in its own frame. The parameter-file settings map onto the sketch as:

| setting (search / model) | sketch | meaning |
|---|---|---|
| `diam_grid` / `diam` | diam, the angle between x̂₁ and x̂₂ | footpoint separation, great-circle arc [R★] = angle [rad] |
| `depth_frac` (× diam, capped at `depth_max`) / `vca_depth` | d = \|d⃗ᵢ\| | source depth below each footpoint [R★]; sources at x⃗ᵢ = (1−d) x̂ᵢ, axes d⃗ᵢ = d x̂ᵢ |
| `Ntwist_grid` / `vca_twist` | b | twist in turns N_twist; internally b = 2π N_twist / L [1/R★] with L = π sin(diam/2), the semicircle over the footpoints (Aschwanden 2019); `None` → b = 0.1/d, `0.0` → potential (two point sources, an unsheared bipole) |
| `B0_grid` / `B0` | ±B0 | source strength: \|B\| = B0 at r = d on the axis of one source |
| `strand` | — | `'classic'` (default): the drawn semi-ellipse below; `'traced'`: a field line of the AR bundle sampled in the footpoint patches (next section) |
| `aspect_grid` / `aspect` | aspect × a, a = sin(diam/2) | strand height: `'classic'`, the semi-ellipse of half-width a and height aspect·a above the chord midpoint (a shape, not a field line); `'traced'`, the target apex radius cos(diam/2) + aspect·sin(diam/2) of the traced line |

At a point P, rᵢ = P − x⃗ᵢ, θᵢ is the angle between rᵢ and d⃗ᵢ, and φ̂ = d̂ × r̂, θ̂ = φ̂ × r̂; each source gives B_r = B0 (d/r)²/D, B_φ = B_r · b r sin θ, B_θ = B_r · b² r² sin³θ / cos θ with D = 1 + b² r² sin²θ, and B(P) is the sum of the two in Cartesian components. The accuracy of the approximation falls with b ρ = b r sin θ (the distance from a source axis), so it is best near the footpoints and exact for b = 0. With `'classic'` the strand is not forced to be a field line: the median angle between them is reported as `misalign_med` and cut at `max_misalign` (an allowance for realistic departures from the VCA3 field). For twisted fields, B_θ ∝ 1/cos θ diverges near a source's equatorial plane (θ = 90°); a traced line that does not close inside the second patch is dropped.

### Traced strands: footpoint patches (dipole, VCA3 and open, `strand='traced'`)

An active region is not a point-to-point connection: the flux leaving one polarity spreads over a patch. With `strand='traced'` each footpoint gets a patch of radius `patch_frac`·L_B, where L_B is the AR field scale: the source depth d for VCA3, and diam for the dipole (a horizontal dipole at depth diam, whose surface B_r peaks are about diam apart, i.e. at the footpoints). For VCA3, B_r falls to (1 + (ρ/d)²)^−3/2 of its peak at a distance ρ, so `patch_frac=0.5` keeps B_r ≥ 0.72 of the peak.

- **Separation.** VCA3 geometries need diam ≥ `n_sep_min`·d (default 3), else the two polarities merge into one blob (the other source adds 22–25 % of |B| at a footpoint for diam/d = 2, 11–12 % for 3, 6–7 % for 4). Skipped geometries are counted in the log. This also stops sources being buried deeper than an AR allows.
- **Sampling (patch grid).** For every (diam, depth, N_twist), patch 1 is covered by an m × m grid of cells over its bounding square, m = ceil(√max(`n_strands`, 9)) (default 3 × 3); cells outside the patch are left out. The grid's x axis is the baseline direction away from footpoint 2 (φ = 0). In each cell the centre is tried first, then the 4 points halfway to the corners (those inside the patch); the first line that closes inside patch 2 with its aspect in the `aspect_grid` range is the cell's strand, and a cell with none is dropped. So a geometry has at most one strand per cell, and nothing is random.
- **Aspect is a result.** It is measured on each traced line from its own footpoints, (r_apex − cos(s/2)) / sin(s/2) with s their separation, and `aspect_grid` is a cut, not a grid: `None` keeps every line (the log lists each geometry's aspect range, i.e. the heights the field allows), `(3, None)` keeps tall loops only, a list its min..max. Taller lines come from deeper sources (`depth_frac`), weaker twist and a larger `patch_frac`.
- **Open tube.** The foot circle is gridded the same way (x toward the observer); every cell gives a strand, the same for every q, and no aspect cut applies.
- **Layer 1** keeps, per geometry × corona, the strand with the best score (`strand_phi_deg`, `strand_rho` in units of L_B).
- **Layer 2** chooses the strand per placement and beam pattern: among the strands whose score lies within `strand_dchi2` (0.1) of the best, the one with the largest `obs_seg_frac` (`strand_phi_deg`, `strand_rho`, `strand_score`, and the footpoints `foot1_lat` … `foot2_lon`).
- The picks use the best fit with its best seen placement and strand. `_Bfield.png` then seeds field lines only inside patch 1, keeps those that land in patch 2, and outlines both patches.
- The strand is traced once in a canonical frame (AR at lat 0, lon 0, tilt 0) and turned rigidly to each placement, which the spherically symmetric corona allows.

Traced VCA3 lines are low for small separations: potential and weakly twisted lines from the patch centres reach aspect 1–2 for diam ≤ 0.5 R★; the patch offsets reach higher aspects (up to ~4–5 for potential fields), while strongly twisted lines (the default b = 0.1/d) often do not close inside the patch at all.

Reference: Aschwanden, M. J. 2019, ApJ, "Global Energetics of Solar Flares. IX. Refined Magnetic Modeling" ([arXiv:1909.08672](https://arxiv.org/abs/1909.08672); [doi:10.3847/1538-4357/ab46c1](https://doi.org/10.3847/1538-4357/ab46c1)).

Both geometries use the same corona: a two-component hydrostatic model with total base density n0 and plane-parallel (AR) fraction ppf. The temperature is set by `T_profile`:

- **`'isothermal'`**: one T (`T_MK`, or each value of `T_grid` in a search):
  n_e = ppf·n0·exp[−A(r−1)] + (1−ppf)·n0·exp[−A(1−1/r)], with A = μ m_p G M★ / (k_B T R★).
- **`'user'`**: T(h) from a function you write in the parameter file:

  ```python
  T_profile='user'
  import numpy as np
  def T_user(h):              # h: radial height [R*] (array) -> T [MK]
  	return 2.0+4.0*np.tanh(h/0.4)
  ```

  n_e(h) then follows hydrostatic equilibrium, d ln(n T)/dh = −A(T(h)) g(h)/g(0):
  n_e = n0·T(0)/T(h)·{ppf·exp[−∫A dh] + (1−ppf)·exp[−∫A/(1+h)² dh]}.
  The sound speed in the MHD speeds uses the local T(h). In the searches the one profile replaces `T_grid`, and `plot_T_extra` is ignored.

## Installation

```bash
git clone https://github.com/atul3790/Stellar_radioDS_analysis.git
python -m pip install -r Stellar_radioDS_analysis/requirements.txt     # numpy scipy pandas matplotlib
```

The scripts are not an installed package. Keep the folder together, because each launcher adds `core/` to the import path itself. Tested with Python 3.10.

## Layout

```
loop3D_DS_model.py      (1) 3D loop + progenitor -> track, synthetic dynamic spectrum, loop views
loop3D_DS_search.py     (2) 3D search: geometry x corona x B0 (x lat/lon/tilt) for the best match
radial1D_DS_model.py    (3a) 1D radial profiles + strand tilt -> tracks
radial1D_DS_search.py   (3b) 1D search: B model, L_B, corona, cos(theta), B0
stellar_nuB_nup_nuUH_driftrate.py   radial n_e, B, nu_p, nu_B, nu_UH and gradient diagnostics (unchanged, own INPUT block)
inputs/<script>_inputs.py           every setting of each launcher: guide on top, values below in themed sections
core/                               worker modules
EXAMPLE.md, docs/example/           worked example (AB Dor A) and its figures
ALGORITHM.md, docs/flowcharts/      algorithm of the four codes, flowcharts (PNG), role of each setting
CHANGELOG.md                        changes, newest first
```

## Settings: parameter files

Each launcher's INPUT block has one setting, `param_file`. By default it points at the launcher's file in `inputs/`, which holds every setting with its guide. You can:

- copy that file (for example one per star or event, kept with the event) and give the copy on the command line, or
- edit the file in `inputs/` directly.

A copy only needs the settings it changes. Any setting it leaves out keeps the value in `inputs/`, and an unknown name stops the run. Besides `name=value` lines, a parameter file may define functions: `T_user(h)` (temperature), `B_user(h)` (1D field) and `Br`, `Bth`, `Bph` (3D field). Import numpy in the file if the functions use it.

The templates keep the full parameter guide at the top. Below it, the values are grouped under the same themes (paths, star, temperature, density, field, progenitor, emission, observed burst drift, plotting/outputs), with a short note beside each less obvious setting, so you need not scroll back up to the guide.

```bash
python loop3D_DS_search.py /data/ABDor/3D_analysis/pipeline_params/ABDor_loop3D_search_run2.py
```

Each launcher changes into `basedir`, writes to `basedir/outdir`, and restores the working folder at the end.

The observed burst drift is given by:

- start and end frequency and time: `obs_nu_start`, `obs_nu_end`, `obs_t_start`, `obs_t_end`;
- the power law: `beta_obs` ± `beta_err` at reference frequency `nu_ref`.

The timing uncertainty σ(ν) is the half-width of the β ± error band, with a floor of `sigma_floor_s`.

Grid settings in the searches can be written three ways:

- a scalar gives one value;
- a list gives those values;
- a tuple `(lo, hi, n)` gives n values, log-spaced for `n0_grid` and `B0_grid`.

## The four codes

**(1) `loop3D_DS_model.py`**

- Builds the loop for the chosen field model and fills it with n_e(h(s)).
- Runs a progenitor down (apex → footpoint, positive drift) or up. The progenitor is `constant` or one of `alfven`, `fast`, `fast_par`, `tube`, `kink`, `sausage`. `fast` = √(V_a² + C_s²), the fast speed across B; `fast_par` = max(V_a, C_s), the fast speed along B, for a source tied to the field.
- Integrates t = ∫ ds/v from `nu_start` to `nu_end`.
- Outputs:
  - `_DS.png`: track over the observed β band, plus a synthetic dynamic spectrum that contains only the parts of the track the observer receives;
  - `_emiss-reg_3D.png`: a 3D view from a camera between the observer and the AR (`cam_view` to override). The loop is coloured by |B| (jet_r), parts behind the star are faint and dashed, the emitting segment is magenta, and a thin black arrow beside the field line shows the progenitor's motion. The observer's limb and the direction to the observer are drawn. For an open tube its edge field lines are drawn too;
  - `_emiss-reg_2Dproj.png`: the observer's sky plane (+longitude right, north up), cropped around the emitting segment: the loop (green) visible or behind the star (dashed), the emitting segment (magenta), and hidden footpoints as open circles. With `beam_direction` set, one sky panel per beam pattern (`'par'`, `'perp'`, or both) instead colours the emitting segment by whether a beam along the motion or perpendicular to it reaches the observer (magenta) or misses (grey);
  - `_Bfield.png` (with `field_lines` > 0): the field model with that many field lines traced around the path's footpoint, coloured by |B|, in 3D and on the sky plane;
  - `_key.png` (see the top of this file);
  - with `extra_plots=True` also `_profiles.png` (h, n_e, |B|, T, speeds and frequencies vs s) and `_radial(_UH).png` (vs h);
  - `_track.csv`;
  - `_summary.json`: duration, drift, β, heights, B range, and for the emitting segment `emitting_obs_seg_frac` (fraction not behind the star) and, with `beam_direction`, `emitting_obs_seg_frac_par` / `_perp` (fraction inside the beam too), the line-of-sight angle and the beam angle.
- Beaming: `beam_direction` = None (default: occultation only), `'par'` (beam along the motion: angle to the line of sight ≤ `beam_deg`), `'perp'` (perpendicular to it: |angle − 90°| ≤ `beam_deg`) or `'both'`; `beam_deg` (default 60°) is the half-width. Beaming never changes the fit or the synthetic spectrum (which leaves out only the parts behind the star); it decides what reaches the observer, to judge which plasma mode or polarisation could be seen.

**(2) `loop3D_DS_search.py`**

- For every geometry (footpoint separation; aspect; VCA3 depth and twist N_twist; with `strand='traced'`, the patch-sampled strands of each geometry; for `open`, each q in `open_q_grid`) and corona (T, n0, ppf, harmonic), it fits the emitting path to the observed burst drift.
- B0 is scanned for every mode. For `constant`, it fits the best speed analytically.
- Score: `chi2` = mean((t_model − t_obs)/σ)² over the band, or `drift_beta` (below). A score ≤ 1 is acceptable.
- For `nup` it also reports:
  - the speed the observed burst drift needs, v_req(ν);
  - the fast-mode shock limits: M_f ≥ 1 over the whole band needs B0 ≤ B0_crit (with V_fast) or B0 ≤ B0_crit,|| (with V_fast,|| = max(V_a, C_s)).
- Two layers, emission then propagation:
  - **Layer 1, emission** (`relevant_fits.csv`, `irrelevant_fits.csv`): one row per fit (`fit_id`) × mode. For `dipole`, `VCA3` and `open` the fit does not depend on lat, lon or tilt (the corona is spherically symmetric), so it has no placement columns. For `user` fields the traced line changes with (lat, lon), so each placement is its own fit (with lat, lon, tilt); `tilt_grid`, `diam_grid` and `aspect_grid` are not used.
  - **Layer 2, observability** (`relevant_obs[_<pattern>].csv`, `irrelevant_obs[_<pattern>].csv`): each band-covering fit at every placement: `fit_id`, `fit_rank` (its rank in layer 1), `lat`, `lon`, `tilt`, `tilt_baseline`, `obs_seg_frac` (fraction of the emitting segment not behind the star and, with `beam_direction`, inside the beam), `seen` (`obs_seg_frac` ≥ `min_obs_seg_frac`), `los_med_deg`, `beam_angle_med_deg`. "relevant" rows belong to fits in `relevant_fits.csv`.
  - With `beam_direction='both'`, layer 2 and everything after it run as two separate studies in `outdir/par/` and `outdir/perp/`, identical to two runs with `'par'` and `'perp'`.
  - With several placements the search prints a NOTE: lat/lon/tilt change only what reaches the observer, and a rigid turn of (lat, lon, tilt) about the line of sight is degenerate (on the limb meridian, lat alone). The grid is kept for occultation (and beaming).
- Picks (plotted, and `best_per_progen-mode.csv`): the best-ranked fits that are seen at one placement at least and, for VCA3, have a median strand-to-field misalignment ≤ `max_misalign` (relevant for VCA3 `strand='classic'`, where the drawn strand is not a field line; the cut allows realistic departures from the VCA3 field). Fits whose best B0 lies on the edge of `B0_grid` (`B0_at_edge`) are not plotted. Their figures use the placement with the largest `obs_seg_frac`. `plot_T_extra` picks ignore the misalignment cut.
- **Tilt and the near leg.** `tilt` (−90° to +90°) sets only the baseline axis: the angle from the local latitude circle toward north. The footpoint order is chosen automatically (`near_leg_tilt`) so that the progenitor always runs on the loop leg nearer the observer: `down` falls toward the near footpoint, toward the observer; `up` rises from the near footpoint to the loop top, away from the observer. The baseline angle actually used is reported as `tilt_baseline`.
- Fit tables (both searches): one row per grid point × progenitor mode (columns `progen_mode`, `score`, `chi2`, `B0`, `B0_lo`, `B0_hi`, `vmed`, `B0_at_edge`, the emitting-segment B, V_A and ν_p/ν_B, then the grid values), ranked by score. `relevant_fits.csv` holds the best `relevant_frac` (default 0.1) of the fits that cover the band; `irrelevant_fits.csv` holds the rest, including the grid points that never cover the band (empty fit columns). The ranking ignores the observability and misalignment cuts (`misalign_med` is in the table; observability is in layer 2). With `relation='nup'` the constant-speed χ² does not depend on B0, so its B0 and B columns are left empty, and its figures draw the B-dependent curves (ν_B, ν_UH, |B|, V_a, V_fast) as bands over the explored `B0_grid` range.
- `best_mode=None` (default): the plotted best models are the best scores of any mode; `best_mode='fast'` (or another mode) plots only that progenitor's best fits.
- `n_proc` runs the grid scan on several processes (one loop geometry per job; 1 = serial, None = all cores). The 1D search has the same setting (one grid point per job).
- `field_model` may be a list, e.g. `['open','VCA3']`. Each model is searched with its own grids into `outdir/<field_model>/` (all its tables and figures), and `outdir` gets the combined `relevant_fits.csv` (all models ranked together, with a `field_model` column) and `best_per_progen-mode.csv` (one row per model and mode).
- Outputs:
  - `relevant_fits.csv`, `irrelevant_fits.csv` (layer 1), `relevant_obs[_<pattern>].csv`, `irrelevant_obs[_<pattern>].csv` (layer 2), and per study `best_per_progen-mode.csv`, `shock_check.csv`;
  - for the best model and the best model at each `plot_T_extra` temperature: figures `best_*` `_DS`, `_key`, `_Bfield` (with `field_lines`), `_speeds_mach` (`nup`: the speed the observed burst drift needs vs the MHD speeds) and `likely_*` `_emiss-reg_3D`, `_emiss-reg_2Dproj`, plus `_model.json` and `_arrays.npz` (per-file list and conditions: ALGORITHM.md §3.5).

**(3a) `radial1D_DS_model.py`**

- One track per (B model, B0) for one corona, cos θ and mode.
- Outputs: `_DS.png`, `_key.png`, `_tracks.csv`, `_summary.json`; `_profiles.png` with `extra_plots=True`. With several B models or B0 values, `outdir` keeps the combined `_DS.png` (all tracks), `_tracks.csv` and `_summary.json`, and each model gets a subfolder (e.g. `dipole_L_B_0.35_B0_920_G/`) with its own `_DS`, `_key` and `_profiles`.

**(3b) `radial1D_DS_search.py`**

- Scans B model × L_B (× alpha, open_closed_ratio where used) × T × n0 × ppf × harmonic × cos θ, fitting B0 for each mode. With several `B_models`, each model is searched into `outdir/<B_model>/`, and `outdir` gets the combined `relevant_fits.csv` and `best_per_progen-mode.csv`.
- Default score: `drift_beta` = √(((drift − drift_obs)/drift_tol)² + ((β − β_obs)/β_err)²), as in `stellar_MHD_par_search.py`. `chi2` is also available.
- Outputs:
  - `relevant_fits.csv`, `irrelevant_fits.csv`, `best_per_progen-mode.csv`, `best_per_cos_theta.csv`;
  - `best_score_vs_cos_theta.png`;
  - `_DS`, `_key` and `_speeds_mach` (`nup`, not for the `user` B model) figures and `_model.json` for the top `n_best_plots` models and, with `plot_best_per_cos_theta=True`, the best model at each cos θ (ALGORITHM.md §5).

## Output tables (CSV columns)

Units: lengths along the path in Mm, heights in R★ above the surface, B in G, n in cm⁻³, T in MK, speeds in Mm/s, angles in degrees unless noted. An empty cell means "not applicable" (e.g. VCA3 columns for an open tube) or "no fit" (the grid point does not cover the band).

**Fit tables, layer 1** (`relevant_fits.csv`, `irrelevant_fits.csv`; both searches). One row per fit × progenitor mode, best score first.

| column | meaning |
|---|---|
| `progen_mode` | progenitor mode of this row (`fast`, `fast_par`, `alfven`, `tube`, `kink`, `sausage`, `constant`) |
| `score` | ranking score: χ² (`score='chi2'`) or the drift/β distance (`score='drift_beta'`); ≤ 1 is acceptable |
| `chi2` | mean ((t_model − t_obs)/σ_t)² over the band (also when ranking by `drift_beta`) |
| `B0` | best-fit B0 [G] (see "What B0 means" below); empty for `constant` with `nup` (χ² does not depend on B0) |
| `B0_lo`, `B0_hi` | range of scanned B0 with score ≤ 1 (empty if none) |
| `vmed` | median progenitor speed along the emitting path at the best B0 [Mm/s] (`constant`: the fitted speed) |
| `B0_at_edge` | True if the best B0 is the first or last grid value: widen `B0_grid` |
| `B_emit_min`, `B_emit_med`, `B_emit_max` | \|B\| over the emitting segment (the band) at the best B0 [G]: what the data constrain, whatever B0 means for the model |
| `VA_emit_med` | median Alfvén speed over the emitting segment at the best B0 [Mm/s] |
| `nup_nuB_min`, `nup_nuB_med`, `nup_nuB_max` | ν_p/ν_B over the emitting segment at the best B0 (> 1: plasma emission favoured; < 1: ECMI possible); empty for `constant` with `nup` |
| `fit_id` (3D) | fit number; links layer 1 to layer 2 and to `best_per_progen-mode.csv` |
| `field_model` (3D), `B_model` (1D) | field model |
| `diam` (3D) | footpoint separation [R★ arc = rad]; VCA3: separation of the source footpoints |
| `strand` (3D dipole, VCA3) | `classic` or `traced` |
| `aspect` (3D) | loop height / half separation: the `aspect_grid` value (`classic`), the achieved aspect of the traced line (`traced`, within ~1 % of the target), or the traced aspect of closed `user` lines |
| `depth`, `b` (3D VCA3) | source depth d = L_B [R★]; twist b used [1/R★] |
| `N_twist`, `Ntwist_strand` (3D VCA3) | the `Ntwist_grid` value in turns (`default` = None → b = 0.1/d); turns along this strand, b·L_strand/(2π) |
| `depth` (3D dipole) | depth of the dipole below the AR centre [R★] (= L_B = diam for `traced`) |
| `strand_phi_deg`, `strand_rho` (3D `traced`) | seed of the best-scoring strand in patch 1: azimuth [deg] from the baseline direction away from footpoint 2 (90°: north for tilt_baseline 0) and offset from the patch centre in units of L_B. Open tube: footpoint in the foot circle, azimuth [deg] from the observer direction (counter-clockwise seen from above) and offset in units of the foot radius |
| `closed` (3D) | True if the strand returns to the surface |
| `open_q` (3D open) | expansion index q (B ∝ r^−q on the axis) |
| `apex_h` (3D) | highest point of the strand [R★] |
| `misalign_med` (3D) | median angle between strand and field [deg]; 0 for field lines (dipole, `traced`, user, open) |
| `lat`, `lon`, `tilt` (3D `user` only) | placement of the traced footpoint (other models: in layer 2) |
| `L_B`, `alpha`, `open_closed_ratio` (1D) | field scale length [R★], power-law index, K1/K2 at h = 0 (where the B model uses them) |
| `cos_theta`, `theta_deg` (1D) | path inclination: h = s cos θ |
| `T_MK` | coronal temperature (isothermal grid value; `user` for T_user(h)) |
| `n0` | total base electron density [cm⁻³] |
| `ppf` | plane-parallel (AR) fraction of n0 |
| `harm` | emission harmonic (1 fundamental, 2 harmonic) |
| `covers_band` | True if the emitted frequency along the path spans the observed band |
| `path_Mm` | path length over the band [Mm] |
| `h_start`, `h_end` | height at the first and last band frequency [R★] |
| `vreq_min`, `vreq_med`, `vreq_max` (`nup`) | speed the observed burst drift needs along the path [Mm/s] (1D: median only) |
| `B0_crit_shock`, `B0_crit_shock_par` (`nup`) | largest B0 [G] for which the fast-mode Mach number v_req/V_fast ≥ 1 over the whole band, with V_fast = √(V_a² + C_s²) and with max(V_a, C_s); 0 if v_req ≤ C_s somewhere in the band (no B0 gives a shock) |

**Observability, layer 2** (3D search: `relevant_obs[_par|_perp].csv`, `irrelevant_obs[...]`). One row per band-covering fit × placement, best fit first, then largest `obs_seg_frac`. "relevant" rows belong to fits in `relevant_fits.csv`.

| column | meaning |
|---|---|
| `fit_id` | the fit in layer 1 |
| `fit_rank` | rank of that fit in layer 1 (0 = best) |
| `lat`, `lon`, `tilt` | AR placement (HGS) and baseline tilt [deg] |
| `tilt_baseline` | baseline angle actually used [deg]: `tilt` or `tilt` + 180°, whichever puts the progenitor's path on the loop leg nearer the observer (`near_leg_tilt`) |
| `obs_seg_frac` | fraction of the emitting segment that reaches the observer: not behind the star and, with `beam_direction`, inside the beam |
| `seen` | `obs_seg_frac` ≥ `min_obs_seg_frac` |
| `los_med_deg` | median angle between the strand and the line of sight over the emitting segment, folded to 0–90° (0: strand along the line of sight) [deg] |
| `strand_phi_deg`, `strand_rho`, `strand_score` (`traced`) | the strand chosen at this placement: among the strands within `strand_dchi2` of the best score, the one with the largest `obs_seg_frac`; its score |
| `foot1_lat`, `foot1_lon`, `foot2_lat`, `foot2_lon` | HGS footpoints of that strand [deg] (foot 1 = start of the strand; the path direction picks the leg) |
| `beam_angle_med_deg` | median angle between the motion and the direction to the observer, 0–180° (0: moving straight at the observer; `'par'` needs ≤ `beam_deg`, `'perp'` needs \|angle − 90°\| ≤ `beam_deg`) [deg] |

**`best_per_progen-mode.csv`**: one row per mode, the best acceptable fit for that mode (3D: seen at one placement and, VCA3 `classic`, within `max_misalign`). It holds the layer-1 columns of that fit in wide form, `<mode>-mode_<key>` for every mode and key (`fast-mode_score`, `fast-mode_B0`, `constant-mode_vmed`, `alfven-mode_nup_nuB_med`, …; keys as in layer 1), then (3D) its best placement (`lat`, `lon`, `tilt`, `tilt_baseline`, `obs_seg_frac`, and for `traced` the strand there), and `progen_mode`, the mode the row is best for. `constant-mode_vmed` is the fitted constant speed; with `nup` the `constant-mode_B0…` columns are empty.

**`shock_check.csv`** (`nup`): per temperature, over the acceptable fits: `n` fits, median and maximum of `B0_crit_shock` (`B0crit_med`, `B0crit_max`) and of `B0_crit_shock_par` (`B0crit_par_med`, `B0crit_par_max`) [G], and the median `vreq_med` [Mm/s].

**`best_per_cos_theta.csv`** (1D search): the best row of the fit table for each `cos_theta` (same columns).

**Model tracks** (`_track.csv` 3D, `_tracks.csv` 1D): one row per track point: `t_s` time [s], `nu_MHz` emitted frequency, `s_Mm` distance along the path, `h_Rstar` height, `ne_cm3`, `B_G`, `T_MK`, `v_Mm_s` progenitor speed; 3D also `visible` (not behind the star) and, with `beam_direction`, `obs_par` / `obs_perp` (visible and inside the beam); 1D also `model` (B model of the track).

## Modules (`core/`)

| Module | Functions |
|---|---|
| `stellar_atmos.py` | `T_setup`, `T_label`, `temperature`, `hydrostatic_A`, `ne_profile` (isothermal or T(h)), `nu_p`, `nu_B`, `emitted_frequency`, `mode_speed`, `B_radial_1D` (open, dipole, powerlaw, open_closed, multipole, user), `B_label`, `B_MODELS_1D` |
| `loop3d.py` | `ar_basis`, `dipole_loop`, `dipole_field`, `vca3_loop`, `vca_source_field`, `vca3_field`, `user_field` (spherical components → Cartesian), `trace_field_line` (RK4 field-line tracing), `open_tube` (open flux tube and its strand), `near_leg_tilt`, `vca3_b` (N_twist → b), `beam_patterns` (beam studies of `beam_direction`), `patch_seed`, `grid_cells`, `patch_grid` (patch-grid strands), `loop_aspect` (aspect from a line's own footpoints), `build_loop`, `loop_path`, `visibility`, `observability` (occultation + parallel/perpendicular beam diagnostic), `trace_lines`, `field_seeds`, `plot_field_structure`, `plot_loop3d`, and plot helpers `box3d`, `arrow3d`, `observer_arrow`, `sky_limits` |
| `drift_track.py` | `grid`, `obs_from_settings`, `observed_t`, `observed_sigma`, `fit_powerlaw`, `path_track` (full-resolution track along any path), `fit_path_grid` (vectorised B0 fit of one path for all modes), `split_fits`, `mode_columns`, `wide_names`, `FIT_KEYS` |
| `ds_plots.py` | `plot_track_DS`, `plot_key`, `plot_path_profiles`, `plot_speeds_mach`, `plot_radial_diagnostics` |
| `plot_style.py` | `FS` (font sizes), `fonts` (decorator), `finish` (ticks, grids, legends, layout) |
| `load_params.py` | `load_params` (as in Dynamic_structure_tracking, but it also keeps functions defined in the parameter file, such as `T_user`, `B_user`, `Br`) |

## Example

```python
import sys; sys.path.insert(0,'Stellar_radioDS_analysis/core')
from loop3d import build_loop, loop_path
from stellar_atmos import ne_profile, emitted_frequency, mode_speed
from drift_track import path_track
L = build_loop('dipole', lat_deg=30, lon_deg=90, tilt_deg=10, diam=0.5, aspect=3, B0=300)
p = loop_path(L, 'down', Rstar_Mm=0.96*695.7)
ne = ne_profile(p['h'], T_MK=5, n0=2e10, ppf=1)
tr = path_track(p['s'], emitted_frequency(ne, p['Bmag']), mode_speed('fast', p['Bmag'], ne, 5), 550, 1000)
print(tr['duration'], tr['mean_drift'], tr['beta'])
```

## Validation against the original scripts (2026-12-04, AB Dor A settings)

The pipeline was built from earlier, unreleased scripts (October–November 2026) and checked against them:

- **3D search vs `ABDor_3D_loop_drift_fit.py` (run 2 grid, 66,000 combinations, 9 s).**
  - Same best fast-mode model: VCA3, separation 0.5 R★, aspect 3, depth 0.25, potential, 5 MK, n0 = 1.995e10, AR fraction 1.
  - Same B0 = 1060.9 G; χ² 0.097 (original 0.099).
  - Same 10 MK pick: aspect 6, B0 ≈ 3.86 kG, misalignment 67°. This pick is a twisted field (b = 0.1/d); v1.0 corrects the sign of the VCA3 B_θ, after which the 10 MK pick is aspect 10, B0 ≈ 3.31 kG, misalignment 75°, χ² 0.19. Potential-field results (the best models above) are unchanged.
- **3D model at that best fit.** Misalignment 28.28° (identical), |B| on the emitting path 27.5–221 G, duration 225 s, drift 2.00 MHz/s, β = −2.55.
- **1D model vs `stellar_modDS_with_obs.py` (Nov 8 settings).** Identical: duration 224.248 s, drift 2.00671 MHz/s, β = −2.47544, h from 0.5026 to 0.1222 R★.
- **T(h) checks (2026-12-06).**
  - A constant `T_user` reproduces the isothermal results to ~1e-8, in both 1D and 3D.
  - The T(h) density integral agrees with an independent ODE solve (scipy `solve_ivp`) to 3e-8, for both components.
- **1D search vs `stellar_MHD_par_search.py` (at 3 MK).** Same best B0 at every cos θ; scores within 1.5%. The search compares tracks on an `n_nu` frequency grid; the original used the full height grid.
- **New field options (2026-12-15).**
  - A 3D `user` field set equal to the pipeline's buried dipole reproduces the `dipole` model: duration, β, path and near leg agree to about 1e-7.
  - The traced axis-dipole line lies on r = sin²θ/sin²θ₀ to 3e-7.
  - The 1D formulas and the `open_closed` normalisation are checked directly.
  - The earlier results are unchanged.
- **Open flux tube (2026-12-16).**
  - div B vanishes to 5e-9; on the axis B = B0 r^−q; the flux B·A is constant along the tube.
  - q = 2 gives radial field lines; an offset strand bends toward the observer; a (lat, lon) strand equals the same offset.
  - The axis strand reproduces the 1D `powerlaw` model (L_B = 1, α = q) for q = 2 and 3 to about 1e-6.
  - AB Dor A, q = 7, fast mode: the 3D search and the 1D search agree (χ² 0.088 at B0 ≈ 1176 G, 5 MK, n0 2.5e10).

## Notes and limitations

- **lat, lon and tilt do not change the drift for `dipole`, `VCA3` and `open`.** The corona is spherically symmetric and both field models are placed relative to the footpoints. So B along the loop, the misalignment and the track are the same at any placement. In the 3D codes the placement matters only through what the observer receives: occultation by the star and, with `beam_direction`, beaming (layer 2).
- **Temperature.** With `T_profile='user'`, the searches run the single T(h) you supply. To scan temperatures, either run several parameter files or use `'isothermal'` with `T_grid`.
- **What B0 means depends on the model.**
  - 3D `dipole`: |B| at footpoint 1 (classic: both footpoints).
  - 3D `open`: |B| on the tube axis at the surface.
  - 3D `VCA3`: the source strength (= |B| at r = d on a source axis, i.e. at the patch centre; the total footpoint |B| is 0.82–0.98 B0 with the other source).
  - With `nup`, B0 enters only through the speed (V_A ∝ B/√n, so B0 and n0 trade off); the data constrain |B| on the emitting segment, given as `B_emit_min/med/max`.
  - 3D `user`: |B| at the starting footpoint (lat, lon); the user field is scaled to it.
  - 1D: |B| at h = 0 (`open_closed`: the total K1 + K2); 1D `user`: not used.
- **Density convention.** n0 is the TOTAL base density. The original 1D model used n0_pp = n0_ss = 1e10, which equals n0 = 2e10 with ppf = 0.5.
- **What the searches check.** With `nuB`/`nuUH`, the band must be crossed monotonically for every scanned B0. The best model is always recomputed and plotted on the full-resolution path.

## Status and open items

Current state (v1.0, 2026-12-17):

- 3D loops (dipole, VCA3, an open flux tube with B ∝ r^−q, or a field line traced through a user field B(r, θ, φ)) and 1D radial strands (open, dipole, power-law, open + closed, multipole or user B(h)).
- Isothermal or user T(h) corona, seven progenitor modes, ν_p / ν_B / ν_UH emission at any harmonic.
- Occultation and beaming (along or perpendicular to the motion) decide what reaches the observer, not the fit or the synthetic spectrum.
- Dipole and VCA3 strands either classic or patch-sampled field lines (`strand='traced'`); open-tube strands sampled over the foot circle the same way; VCA3 twist in turns.

Open items, not yet in the model (Version 2):

- the emission mechanism as an output: ν_p/ν_B along the strand against the line-of-sight and beam angles, judged with plasma-emission and ECMI models;
- propagation: near-source scattering, temporal and frequency broadening, light travel time;

- refraction and the escape of emission through denser plasma (e.g. occultation by the critical layer), and free-free absorption;
- direction-dependent emission patterns tied to the emission process (e.g. a hollow cone about B);
- non-spherical coronae (for dipole and VCA3 the drift does not depend on the AR placement for now);
- user fields from data, e.g. PFSS or ZDI extrapolations, read from a file rather than written as functions.
