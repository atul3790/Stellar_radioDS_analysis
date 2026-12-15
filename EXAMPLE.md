# Example run: a drifting burst on AB Dor A

This walks through one session with the pipeline. You model an observed burst with a 3D loop, search for the best loop and corona, and compare a 1D radial model. The numbers below are from a real run (2026-12-15). Each step takes seconds on a laptop.

**The observed burst.** A ridge drifts from 550 to 1000 MHz over 0 → 225 s, which is about +2 MHz/s. It follows t = C + A (ν/812 MHz)^β with β = −2.48 ± 0.26. The star is AB Dor A (M★ = 0.86 M☉, R★ = 0.96 R☉). These values are already the defaults in `inputs/`, so you only need to set where the outputs go.

## 0. Get the code

```bash
git clone https://github.com/atul3790/Stellar_radioDS_analysis.git
cd Stellar_radioDS_analysis
python -m pip install -r requirements.txt
```

## 1. Write a parameter file

Each launcher reads its settings from a template in `inputs/`. That file holds every setting with a short note, grouped by theme (paths, star, temperature, density, field, progenitor, emission, observed ridge, plotting), with the full guide at its top. Don't edit the template. Instead, make a small file of your own that lists only what you change, for example `my_runs/ABDor_3D_model.py`:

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
- (d) the drift track over the observed ridge.

The grey band marks the segment that emits in the observed band.

![key figure](docs/example/3D_model_key.png)

`model_loop3D.png` shows where this happens on the star. On the left is a 3D view with the emitting segment in red and the direction of motion. On the right is the observer's sky plane. The tilt only sets the baseline axis: the code picks the footpoint order so that the progenitor runs on the leg nearer the observer, here a baseline angle of 190°.

![loop](docs/example/3D_model_loop3D.png)

`model_DS.png` shows the track with its power-law fit, and the synthetic dynamic spectrum.

![dynamic spectrum](docs/example/3D_model_DS.png)

Optional settings to try in the same parameter file:
- `beam_deg=60` colours the sky view by whether a beam along, or perpendicular to, the motion reaches the observer. This is a diagnostic only.
- `field_model='dipole'` uses a buried-dipole loop instead.
- `field_model='user'` uses your own `Br`, `Bth`, `Bph` functions; the loop is then the field line traced from (lat, lon).

## 3. Search for the best loop and corona

`my_runs/ABDor_3D_search.py`:

```python
basedir='/path/to/my_runs'
outdir='ABDor_3D_search'
```

The template grid scans:
- footpoint separation 0.1–0.5 R★ and aspect 0.5–10;
- VCA3 source depth and twist;
- T = 5–15 MK, n0 = 1e10–1e11 cm⁻³, AR fraction 0.5–1;
- harmonics 1 and 2;
- for each of these, B0 from 30 G to 5 kG and the modes fast, Alfvén, tube and constant speed.

```bash
python loop3D_DS_search.py /path/to/my_runs/ABDor_3D_search.py
```

The search runs 66,000 combinations in about 9 s:
- 2,460 cross the 550–1000 MHz band;
- 16 also pass the visibility and misalignment (≤ 30°) filters.

| mode | best score (χ²) | B0 | loop, corona |
|---|---|---|---|
| fast | 0.097 | 1061 G | VCA3 sep 0.5, aspect 3, depth 0.25, potential; 5 MK, n0 2.0e10, AR fraction 1 |
| Alfvén | 0.082 | 1117 G | same |
| tube | 0.53 | 441 G | n0 1.3e10 |
| constant | 7.3 | — | (1.8 Mm/s) |

A score ≤ 1 is acceptable. The fast-mode shock check gives B0_crit ≈ 896 G: the fast-mode Mach number exceeds 1 over the whole band only if B0 is below that. The best-fit B0 of 1061 G is above it, so at the best fit the source is not a shock everywhere along the band.

Outputs are in `ABDor_3D_search/`:
- `all_fits.csv` (every combination), `best_per_mode.csv`, `shock_check.csv`;
- the `best_*` figures and JSON, and `best_T10_*` for the best model at 10 MK (`plot_T_extra`). That model needs aspect 6, B0 ≈ 3.9 kG and a 67° misalignment, so the hot corona is disfavoured.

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
