# Changelog

Living project: the newest changes are at the top. Dates are YYYY-MM-DD.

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
