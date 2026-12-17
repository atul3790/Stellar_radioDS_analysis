# Changelog

Living project: the newest changes are at the top. Dates are YYYY-MM-DD.

## 2026-12-17: open-tube strand sampling
- `field_model='open'` with `strand='traced'`: footpoints sampled in the foot circle (below), the same for every q; layer 1 keeps the best-scoring strand, layer 2 the most visible within `strand_dchi2`. Tables give `strand_phi_deg` (from the observer direction) and `strand_rho` (foot radius units); the model script redraws a strand from them. Off-axis strands diverge for q > 2, so q is no longer fitted on the axis alone.
- Traced strands (dipole, VCA3, open) come from a patch grid, not from random azimuths: m × m cells over the footpoint patch, m = ceil(√max(`n_strands`, 9)); per cell the centre, then the 4 points halfway to the corners, and the first line that closes inside patch 2 with its aspect in range is kept (else the cell is dropped). For traced strands `aspect_grid` is now a cut on the line's own aspect ((lo, hi), open ends as None, None = any), not a target grid, so geometries are (diam, depth, N_twist) and the fits are faster. Aspect of traced lines from their own footpoints. `strand_seed` removed (nothing random); `strand_family` → `patch_grid`, `grid_cells`, `loop_aspect`. Default `n_strands` 5 → 9. Traced dipole and VCA3 results change; the log lists strands and aspect range per geometry.
- Open tube: only grid cells with y ≥ 0 are traced (6 of 9 for 3 × 3); the y < 0 cells mirror them across the plane of the axis and the line of sight, which leaves ν_p, ν_B, occultation and beam angle unchanged. New figure `docs/flowcharts/fig8_open_tube_strands.png` (ALGORITHM Appendix A).
- `open_tube(phi_deg=...)` turns an offset strand about the axis. Open runs now report `strand` = `classic` (was empty); `classic` results are unchanged.

## 2026-12-17: docs after v1.0 (no change to results)
- ALGORITHM.md: flowcharts as PNGs in `docs/flowcharts/` (titled; physics in math mode, settings and table columns as typed, tabulated columns marked "tabulated:"); an Outputs table per code (files, figures, when each is made); ρ, C_s, the `drift_beta` constant-speed fit and B0_crit = 0 stated.
- "ridge" → "burst drift" in docs, templates, comments and the `_DS` plot title; the setting `ridge_fwhm_s` keeps its name.
- Input templates: the strand settings in a "Field line selection [expert users only; check algorithm]" block.
- README: B0_crit_shock uses Mach ≥ 1 and is 0 when no B0 gives a shock; picks skip B0 at the grid edge; output lists of the searches corrected; `beam_patterns` in the module table.

## 2026-12-17: Version 1 (v1.0)
- Strands (dipole, VCA3): `strand='classic'` (default; the earlier runs: dipole field line through both feet, VCA3 semi-ellipse) or `'traced'`: field lines of the AR bundle sampled in footpoint patches of radius `patch_frac`·L_B (L_B = d for VCA3, diam for the dipole, then at depth diam). `n_strands` random azimuths (`strand_seed`) per geometry; the offset that reaches each target aspect is solved and the line must close inside the far patch. VCA3 needs diam ≥ `n_sep_min`·d. Layer 1 keeps the best-scoring strand; layer 2 takes, per placement, the most visible strand within `strand_dchi2` of it. Replaces the unreleased `vca3_strand`.
- VCA3 twist in turns: `twist_grid` → `Ntwist_grid` (search), `vca_twist` in turns (model); b = 2π N_twist / L with L = π sin(diam/2). Tables give `N_twist`, `b` and `Ntwist_strand`. None and 0 behave as before.
- Fix: VCA3 B_θ had the wrong sign (θ̂ = r̂ × φ̂ instead of φ̂ × r̂). Twisted VCA3 results change (e.g. the 10 MK pick misalignment 77° → 71°); potential fields (b = 0) are unchanged.
- New fit columns at the best B0 on the emitting segment: `B_emit_min/med/max`, `VA_emit_med`, `nup_nuB_min/med/max` (also in the pick JSON); layer-2 tables add the chosen strand and footpoints (`traced`).
- Renames: long tables `mode` → `progen_mode`; wide tables (`best_per_progen-mode.csv`, pick JSON) `<mode>_<key>` → `<mode>-mode_<key>`.
- Constant speed with `nup`: B0 columns empty (χ² does not depend on B0); its figures draw the B-dependent curves as bands over the explored `B0_grid`, and the JSON gives `B0_explored_G`.
- `_Bfield.png`: dipole and VCA3 field lines start in footpoint patch 1, only lines landing in patch 2 are kept, both patches outlined.
- Docs: ALGORITHM.md (algorithm of the four codes with flowcharts and the role of each setting); README column tables and parameter guides updated.

## 2026-12-16
- README: a table of every column of the output CSV files.
- Fixes: an empty observability table no longer crashes the 3D search; the 1D `best_per_cos_theta.csv` no longer carries the internal `relevant` flag.
- 3D `field_model='open'`: an open flux tube, cylindrically symmetric with a circular cross-section, axis radial at (lat, lon); B = B0 r^−q on the axis and area ∝ r^q (B·A constant, div B = 0). Settings `open_diam_Mm`, `open_q` (search: `open_q_grid`), `open_strand` (offset from the axis toward the observer [Mm], or a footpoint (lat, lon) inside the circle). The axis strand equals the 1D `powerlaw` model with L_B = 1, α = q.
- New progenitor mode `fast_par` = max(V_a, C_s), the fast speed along B for a field-tied source (`fast` = √(V_a² + C_s²) is kept). The searches report both shock limits, `B0_crit_shock` and `B0_crit_shock_par`; `_speeds_mach.png` shows both.
- New figure `_Bfield.png` (`field_lines`): the field model drawn with many field lines, with the progenitor's strand.
- The old `_loop3D.png` is split into `_emiss-reg_3D.png` (the 3D view, legend below the box) and `_emiss-reg_2Dproj.png` (the sky panel(s), cropped around the emitting segment). The 3D search names them `likely_emiss-reg_*`, since it covers only the given placements. 3D panels: axis labels 16, ticks 15, colourbar 16. |B| in jet_r, emitting segment magenta, loop green on the sky plane, 3D arrows with cone heads, a thin progenitor-motion arrow that follows the field line beside it.
- All figures share one style (`core/plot_style.py`): the paper-size fonts of the SGRE figures (labels 18, ticks 15, titles 16, legends 13), no grids, ~5 ticks per axis, more white space, no repeated y labels along a row, legends in 2 columns and kept clear of the data. Diagnostic notes (e.g. the B0_crit definition) are grey text above the panels.
- `_DS.png` synthetic spectrum in grey scale (arbitrary units); observed drift orange dashed in both panels (one legend entry with β on the left; ±σ_t orange dotted on the right); track legend on two lines.
- 1D model: with several B models or B0 values, each gets a subfolder with its own `_DS`, `_key` and `_profiles`; the combined `_DS`, `_tracks.csv` and `_summary.json` stay in `outdir`.
- Searches: `best_per_mode.csv` renamed `best_per_progen-mode.csv`.
- Docs: VCA3 geometry sketch (`docs/vca3_geometry.png`) and a README section linking `diam`, `depth_frac`, `twist`, `aspect` to d, b, N_twist of Aschwanden (2019).
- Searches: `n_proc` runs the grid scan in parallel (multiprocessing Pool; default 1 = serial).
- 3D search: `field_model` may be a list; one subfolder per model, combined tables in `outdir`.
- Searches: `all_fits.csv` is replaced by `relevant_fits.csv` (best `relevant_frac` of the band-covering fits, one row per grid point × mode, ranked by score) and `irrelevant_fits.csv` (the rest).
- Searches: `best_mode=None` (new default) plots the best fits of any progenitor mode; a mode name restricts the plots to it.
- 1D search: several `B_models` -> one subfolder per model, combined tables in `outdir`.
- Worked example: an open-tube section and the new figures.
- 3D search in two layers. Layer 1 (emission): one row per fit (`fit_id`) × mode in `relevant_fits.csv` / `irrelevant_fits.csv`, without placement columns (except `user`), since the fit does not depend on lat, lon or tilt. Layer 2 (observability): each band-covering fit at every placement in `relevant_obs[_<pattern>].csv` / `irrelevant_obs[_<pattern>].csv` (`obs_seg_frac`, `seen`, `fit_rank`, angles). A NOTE warns that lat/lon/tilt affect only occultation (and beaming) and that a rigid turn about the line of sight is degenerate.
- Beaming is now a layer-2 choice: `beam_direction` = None (occultation only), `'par'`, `'perp'` or `'both'` (two separate studies in `outdir/par/` and `outdir/perp/`, identical to separate runs); `beam_deg` (default 60) is its half-width. It replaces `beam_filter`. `min_obs_seg_frac` replaces `min_visible_frac`; `obs_seg_frac` replaces `visible_frac`, `beam_par_frac`, `beam_perp_frac`. The sky figure shows one panel per chosen pattern. 3D model: same `beam_direction`; `_summary.json` gives `emitting_obs_seg_frac[_par|_perp]`.
- Picks: best-ranked fit that is seen at one placement at least and (VCA3) within `max_misalign`; figures use its placement with the largest `obs_seg_frac`. Picks are plotted in parallel (`n_proc`).

## 2026-12-15
- 3D `field_model='user'`: user functions `Br`, `Bth`, `Bph` of (r, colatitude, longitude). The loop is the field line traced from the footpoint at (lat, lon), closed or open to `trace_rmax`, scaled so that |B| = B0 there. In the 3D search each placement is fitted separately for this model.
- 1D field models `open` (r⁻²), `powerlaw` (q^−α), `open_closed` (K1 r⁻² + K2 q^−α, K1/K2 = `open_closed_ratio` at h = 0) and `user` (`def B_user(h)`), besides `dipole` and `multipole`. Settings: one `L_B` (replaces `L_B_dipole`, `L_B_multipole`), `alpha`, `open_closed_ratio`; searches scan `alpha_grid`, `open_closed_ratio_grid`.
- The value blocks of all four `inputs/*_inputs.py` are now sectioned by theme, with short notes beside the less obvious settings.
- Fixed the emitting-segment shading in `_key.png`, which was drawn from s = 0 instead of where the track lies.

## 2026-12-11
- Key figure `_key.png` for every model and best pick: ν_p, ν_B, ν_UH; n_e and |B|; progenitor vs V_a, V_fast, C_s (all vs s, with h on the top axis); and the drift track. The older `_profiles` and `_radial` figures are now optional (`extra_plots=True`).
- `tilt` (−90° to +90°) sets only the footpoint baseline axis; the progenitor always runs on the loop leg nearer the observer (`near_leg_tilt`), reported as `tilt_baseline`.
- Beaming (`beam_deg`, default None) is a diagnostic only: `_loop3D.png` shows where a beam along, or perpendicular to, the motion reaches the observer.
- `_loop3D.png` redrawn: 3D view from a camera between the observer and the AR, with occlusion, the observer's limb and the direction of motion; the sky-plane projection now uses the correct north axis.
- Speed legends: V_a, V_fast, C_s.

## 2026-12-10
- Code test of all four launchers against the original scripts; fixed a sound-speed label crash in isothermal searches; plot clean-ups in `_DS.png`.

## 2026-12-06
- User-defined temperature profile T(h) (`T_profile='user'`, `def T_user(h)`), with hydrostatic n_e(h).

## 2026-12-04
- First version: 3D loop model and search (dipole or VCA3 field), 1D radial model and search, shared corona, progenitor speeds and plots.
