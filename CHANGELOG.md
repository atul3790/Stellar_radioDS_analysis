# Changelog

Living project: the newest changes are at the top. Dates are YYYY-MM-DD.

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
