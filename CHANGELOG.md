# Changelog

Living project: the newest changes are at the top. Dates are YYYY-MM-DD.

## 2026-12-16
- 3D `field_model='open'`: an open flux tube, cylindrically symmetric with a circular cross-section, axis radial at (lat, lon); B = B0 r^−q on the axis and area ∝ r^q (B·A constant, div B = 0). Settings `open_diam_Mm`, `open_q` (search: `open_q_grid`), `open_strand` (offset from the axis toward the observer [Mm], or a footpoint (lat, lon) inside the circle). The axis strand equals the 1D `powerlaw` model with L_B = 1, α = q.
- New progenitor mode `fast_par` = max(V_a, C_s), the fast speed along B for a field-tied source (`fast` = √(V_a² + C_s²) is kept). The searches report both shock limits, `B0_crit_shock` and `B0_crit_shock_par`; `_speeds_mach.png` shows both.
- New figure `_Bfield.png` (`field_lines`): the field model drawn with many field lines, with the progenitor's strand.
- The old `_loop3D.png` is split into `_emiss-reg_3D.png` (the 3D view, legend below the box) and `_emiss-reg_2Dproj.png` (the sky panel(s), cropped around the emitting segment). The 3D search names them `likely_emiss-reg_*`, since it covers only the given placements. 3D panels: axis labels 16, ticks 15, colourbar 16. |B| in jet_r, emitting segment magenta, loop green on the sky plane, 3D arrows with cone heads, a thin progenitor-motion arrow that follows the field line beside it.
- All figures share one style (`core/plot_style.py`): the paper-size fonts of the SGRE figures (labels 18, ticks 15, titles 16, legends 13), no grids, ~5 ticks per axis, more white space, no repeated y labels along a row, legends in 2 columns and kept clear of the data. Diagnostic notes (e.g. the B0_crit definition) are grey text above the panels.
- Worked example: an open-tube section and the new figures.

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
