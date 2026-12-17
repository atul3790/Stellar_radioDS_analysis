# Example run: a drifting burst on AB Dor A

This walks through one session with the pipeline. You model an observed burst with a 3D loop, search for the best loop and corona, and compare a 1D radial model. The numbers below are from real runs (2026-12-15, open tube 2026-12-16). Each step takes seconds on a laptop.

**The observed burst.** The burst drifts from 550 to 1000 MHz over 0 → 225 s, which is about +2 MHz/s. It follows t = C + A (ν/812 MHz)^β with β = −2.48 ± 0.26. The star is AB Dor A (M★ = 0.86 M☉, R★ = 0.96 R☉). These values are already the defaults in `inputs/`, so you only need to set where the outputs go.

## 0. Get the code

```bash
git clone https://github.com/atul3790/Stellar_radioDS_analysis.git
cd Stellar_radioDS_analysis
python -m pip install -r requirements.txt
```

## 1. Write a parameter file

Each launcher reads its settings from a template in `inputs/`. That file holds every setting with a short note, grouped by theme (paths, star, temperature, density, field, progenitor, emission, observed burst drift, plotting), with the full guide at its top. Don't edit the template. Instead, make a small file of your own that lists only what you change, for example `my_runs/ABDor_3D_model.py`:

```python
basedir='/path/to/my_runs'      # outputs go under here
outdir='ABDor_3D_model'
```

Every setting you leave out keeps its template value, and a misspelt name stops the run. Here that means:
- a VCA3 loop at lat 30°, lon 90°, tilt 10°, with footpoint separation 0.5 R★ and aspect 3;
- B0 = 1060 G;
- an isothermal 5 MK corona with n0 = 2e10 cm⁻³;
- a fast-mode progenitor moving down the leg nearer the observer, emitting at the fundamental plasma frequency ν_p.

## 2. Run the 3D model

```bash
python loop3D_DS_model.py /path/to/my_runs/ABDor_3D_model.py
```

It prints a summary, which is also saved as `model_summary.json`:

| quantity | value |
|---|---|
| duration, mean drift, β | 226 s, 1.99 MHz/s, −2.55 |
| emitting heights | h = 0.67 → 0.19 R★ (550 → 1000 MHz) |
| emitting path, \|B\| on it | 358 Mm, 28–221 G |
| median progenitor speed | 1.42 Mm/s |
| strand–field misalignment (VCA3) | 28° |
| visible fraction of the emitting segment | 100 % |

The main figure is `model_key.png`. It plots everything along the path, with the path coordinate s on the bottom axis and the height h on the top axis:
- (a) ν_p, ν_B and ν_UH;
- (b) n_e and |B|;
- (c) the progenitor speed against V_a, V_fast and C_s;
- (d) the drift track over the observed burst drift.

The grey band marks the segment that emits in the observed band.

![key figure](docs/example/3D_model_key.png)

`model_emiss-reg_3D.png` shows where this happens on the star. The loop is coloured by |B|, the emitting segment is magenta, and the thin black arrow beside the field line gives the progenitor's motion. The tilt only sets the baseline axis: the code picks the footpoint order so that the progenitor runs on the leg nearer the observer, here a baseline angle of 190°.

![emission region, 3D](docs/example/3D_model_emiss-reg_3D.png)

`model_emiss-reg_2Dproj.png` is the same loop projected on the observer's sky plane, cropped around the emitting segment.

![emission region, sky plane](docs/example/3D_model_emiss-reg_2Dproj.png)

`model_Bfield.png` draws the field model itself, with 30 field lines (`field_lines`) traced around the footpoint and the progenitor's strand in magenta.

![field structure](docs/example/3D_model_Bfield.png)

`model_DS.png` shows the track with its power-law fit, and the synthetic dynamic spectrum (grey scale; a Gaussian burst drift of FWHM `ridge_fwhm_s` in time around the track, in arbitrary units), with the observed drift in orange.

![dynamic spectrum](docs/example/3D_model_DS.png)

Optional settings to try in the same parameter file:
- `beam_direction='both'` (half-width `beam_deg`, default 60°) colours the sky view by whether a beam along, or perpendicular to, the motion reaches the observer. It does not change the fit.
- `field_model='dipole'` uses a buried-dipole loop instead.
- `field_model='open'` uses an open flux tube (section 2b).
- `mode='fast_par'` uses the fast speed along B, max(V_a, C_s), for a source tied to the field.
- `field_model='user'` uses your own `Br`, `Bth`, `Bph` functions; the loop is then the field line traced from (lat, lon).
- In the 3D search, `field_model=['open','VCA3']` searches both models in one run: each gets its own subfolder, and `outdir` holds the combined `relevant_fits.csv` and `best_per_progen-mode.csv`.

## 2b. An open flux tube

`my_runs/ABDor_open_model.py` puts the progenitor on the axis of an open tube that diverges strongly with height, B = B0 r⁻⁷ on the axis:

```python
basedir='/path/to/my_runs'
outdir='ABDor_open_model'
field_model='open'
open_q=7.0          # area ~ r^7, B ~ r^-7 on the axis
B0=1176             # [G] on the axis at the surface
n0=2.5e10
```

The template supplies the rest: a footpoint 50 Mm across at lat 30°, lon 90° (`open_diam_Mm`), the axis strand (`open_strand=0`), the tube out to 5 R★ (`trace_rmax`), 5 MK and a fast-mode progenitor moving down.

```bash
python loop3D_DS_model.py /path/to/my_runs/ABDor_open_model.py
```

| quantity | value |
|---|---|
| duration, mean drift, β | 220 s, 2.04 MHz/s, −2.47 |
| emitting heights | h = 0.76 → 0.28 R★ (550 → 1000 MHz) |
| emitting path, \|B\| on it | 321 Mm, 22–206 G |

![open tube, emission region in 3D](docs/example/open_model_emiss-reg_3D.png)

![open tube field](docs/example/open_model_Bfield.png)

This model fits as well as the closed loop: a 3D search with `field_model='open'` and `open_q_grid=[7.0]` gives χ² = 0.088 at B0 ≈ 1176 G (5 MK, n0 2.5e10). Since the axis strand of an open tube is the 1D `powerlaw` model with L_B = 1 and α = q, `radial1D_DS_search.py` with `B_models=['powerlaw']` finds the same fit.

## 3. Search for the best loop and corona

`my_runs/ABDor_3D_search.py`:

```python
basedir='/path/to/my_runs'
outdir='ABDor_3D_search'
```

The template grid scans:
- footpoint separation 0.1–0.5 R★ and aspect 0.5–10;
- VCA3 source depth and twist (N_twist = None, i.e. b = 0.1/d, and 0 = potential), with the classic strand (`strand='classic'`: the drawn semi-ellipse);
- T = 5–15 MK, n0 = 1e10–1e11 cm⁻³, AR fraction 0.5–1;
- harmonics 1 and 2;
- for each of these, B0 from 30 G to 5 kG and the modes fast, Alfvén, tube and constant speed.

```bash
python loop3D_DS_search.py /path/to/my_runs/ABDor_3D_search.py
```

The search runs 66,000 fits (one per loop geometry × corona; the template has one placement, so the observability layer has one row per band-covering fit) in about 9 s:
- 2,460 cross the 550–1000 MHz band;
- 16 are also seen (≥ 50 % of the emitting segment in front of the star) and field-aligned (misalignment ≤ 30°).

| mode | best score (χ²) | B0 | loop, corona |
|---|---|---|---|
| fast | 0.097 | 1061 G | VCA3 sep 0.5, aspect 3, depth 0.25, potential; 5 MK, n0 2.0e10, AR fraction 1 |
| Alfvén | 0.082 | 1117 G | same |
| tube | 0.53 | 441 G | n0 1.3e10 |
| constant | 3.1 | not constrained | 1.8 Mm/s; depth 0.125, n0 1.3e10, AR fraction 0.5 |

A score ≤ 1 is acceptable. The fast-mode shock check gives B0_crit ≈ 896 G: the fast-mode Mach number exceeds 1 over the whole band only if B0 is below that. The best-fit B0 of 1061 G is above it, so at the best fit the source is not a shock everywhere along the band. With the fast speed along B, max(V_a, C_s), the limit B0_crit,|| is nearly the same (≈ 901 G). `best_speeds_mach.png` shows both.

Outputs are in `ABDor_3D_search/`:
- layer 1: `relevant_fits.csv` (the best 10 % of the band-covering fits, one row per fit × mode with its `fit_id`, ranked by χ²) and `irrelevant_fits.csv` (the rest);
- layer 2: `relevant_obs.csv` and `irrelevant_obs.csv` (each band-covering fit at each placement: `obs_seg_frac`, `seen`);
- `best_per_progen-mode.csv`, `shock_check.csv`;
- the `best_*` figures (`_DS`, `_key`, `_Bfield`, `_speeds_mach`) and JSON, the emission-region figures `likely_emiss-reg_3D.png` and `likely_emiss-reg_2Dproj.png`, and `best_T10_*` (`likely_T10_*`) for the best model at 10 MK (`plot_T_extra`).
- With `best_mode=None` the plotted best model is the best score of any mode, here Alfvén (χ² 0.082). The best 10 MK model is a constant-speed source (6.3 Mm/s, χ² 0.091) on an aspect-10 loop with a 71° misalignment, so the hot corona is disfavoured. Its figures draw ν_B, ν_UH, |B|, V_a and V_fast as bands over the explored 30–5000 G, since with ν_p emission a constant speed leaves B unconstrained.

![constant-speed pick: B-dependent curves as bands over the explored B0](docs/example/3D_search_constant_key.png)

- Each fit row also gives the field the data actually constrain, on the emitting segment at the best B0: for the Alfvén pick |B| = 29–234 G (median 82 G) and ν_p/ν_B = 1.5–6.7, so plasma emission dominates over the gyrofrequency along the whole segment. Set `best_mode='fast'` to plot only fast-mode fits.
- With `lat_grid`, `lon_grid`, `tilt_grid` lists and `beam_direction='both'`, the layer-2 tables become `*_obs_par.csv` and `*_obs_perp.csv` in `ABDor_3D_search/par/` and `perp/`, each with its own picks; layer 1 is unchanged.

### 3b. Traced strands (`strand='traced'`)

The same search with patch-sampled field lines in place of the drawn semi-ellipse, added to the parameter file:

```python
strand='traced'
diam_grid=[0.3,0.5,0.7,1.0]
n_proc=4
```

- With `n_sep_min=3`, 8 of the 16 (diam, depth) pairs are skipped (diam < 3 d: the two polarities would merge), so only depth = 0.25 diam survives.
- 5 random azimuths per geometry (`strand_seed=0`) give strands for 16 of the 160 (geometry, aspect) targets in 27 s: potential lines reach aspect 1–4 inside the patches, while the default twist b = 0.1/d closes inside the far patch only at aspect ~1.
- Of 5,280 fits, 79 cross the band, all seen and field-aligned (misalignment 0).
- Best: fast mode, χ² 0.009 at B0 = 1117 G, sep 0.7 R★ (40°), d = 0.175 R★, potential, aspect 3.0 (apex 0.97 R★), 5 MK, n0 2.0e10, AR fraction 1. The strand starts at φ = 28°, ρ = 0.22 L_B in patch 1; |B| on the emitting segment is 27–212 G and ν_p/ν_B = 1.7–7.4. Alfvén reaches χ² 0.17 and constant speed 0.14 (3.3 Mm/s).
- `best_Bfield.png` shows the AR bundle (lines from patch 1 that land in patch 2) with both patches outlined.

![traced strand in its AR bundle](docs/example/3D_search_traced_Bfield.png)

## 4. Compare a 1D radial model

The 1D model takes radial profiles n_e(h) and B(h) along a strand tilted by θ from the radial direction, with dh = ds cos θ. `my_runs/ABDor_1D_model.py` compares a closed-field dipole with an open + closed field:

```python
basedir='/path/to/my_runs'
outdir='ABDor_1D_model'
B_models=['dipole','open_closed']
```

The template supplies the rest:
- B0 = 920 G, L_B = 0.35 R★;
- for `open_closed`: α = 3 and K1/K2 = 0.02 (open over closed field at the base);
- 3 MK, cos θ = 0.34, a fast-mode progenitor.

```bash
python radial1D_DS_model.py /path/to/my_runs/ABDor_1D_model.py
```

| B model | duration | mean drift | β |
|---|---|---|---|
| `dipole` (B0 q⁻³) | 224 s | 2.01 MHz/s | −2.48 |
| `open_closed` (0.02 open) | 210 s | 2.14 MHz/s | −2.34 |

![1D tracks](docs/example/1D_model_DS.png)

`ABDor_1D_model/model_DS.png` compares both tracks. Each B model gets a subfolder (`dipole_L_B_0.35_B0_920_G/`, `open_closed_L_B_0.35_alpha_3_K1_K2_0.02_B0_920_G/`) with its own `model_DS.png` and `model_key.png`.

Even a 2 % open component makes |B| fall off more slowly with height. The progenitor then moves faster high up, so the drift is quicker and β is flatter. To scan the shape instead of trying values by hand, use `radial1D_DS_search.py` with `alpha_grid` and `open_closed_ratio_grid`.

## 5. Your own profiles

Any parameter file may define functions as well as values:

```python
import numpy as np             # a parameter file needs its own imports
T_profile='user'
def T_user(h):                 # h [R*] -> T [MK]; n_e then follows hydrostatic equilibrium
	return 2.0+4.0*np.tanh(h/0.4)

B_models=['user']              # 1D: your |B|(h) [G]
def B_user(h):
	return 900*(1+h/0.3)**-3+20*(1+h)**-2

field_model='user'             # 3D: your field components, star-centred (r [R*], colatitude th, longitude ph [rad])
def Br(r,th,ph):  return 2*np.cos(th)/r**3
def Bth(r,th,ph): return np.sin(th)/r**3
def Bph(r,th,ph): return 0*r
```

See the guide at the top of each `inputs/*_inputs.py` for every setting.
