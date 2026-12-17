"""Settings for loop3D_DS_search.py: every setting with its value, and the parameter guide.

Copy this file (e.g. one per star/event) and give the copy as param_file, or on the command line:
python loop3D_DS_search.py my_settings.py. Settings left out of a copy keep the values here. Plain name=value lines, plus the functions T_user(h) and Br, Bth, Bph.
Grid settings: scalar -> one value; list -> those values; tuple (lo,hi,n) -> n values (log-spaced for n0_grid, B0_grid).
"""
#################### INPUT PARAMETER GUIDE ####################
# ---- paths
# basedir, outdir : working folder and the results folder inside it.
# ---- star (two-component hydrostatic corona)
# star_name, Mstar [Msun], Rstar [Rsun], mu, mu_e : as in loop3D_DS_model_inputs.py.
# T_grid      : coronal temperatures [MK].
# T_profile   : 'isothermal' -> one temperature (T_MK, or each value of T_grid in a search) at all heights.
#               'user'       -> T(h) from the function T_user(h) below, whose body you write: h = radial height above
#                               the photosphere [R*] (numpy array) -> T [MK] (array or scalar, > 0). n_e(h) then follows
#                               hydrostatic equilibrium with that T(h), and the sound speed uses the local T.
#                               In the searches T_grid (and plot_T_extra) is ignored: the one profile is used.
# n0_grid     : TOTAL base electron densities [cm^-3] (tuple -> log grid).
# ppf_grid    : plane-parallel (AR) fractions of n0.
# ---- loop and field
# field_model : 'dipole', 'VCA3', 'user' or 'open' (see loop3D_DS_model_inputs.py), or a list of them, e.g. ['open','VCA3']:
#               each model is searched with its own grids into outdir/<field_model>/; outdir gets the combined
#               relevant_fits.csv and best_per_progen-mode.csv.
#               'user': Br, Bth, Bph below (r [R*], colatitude th, longitude ph [rad]); each (lat, lon) is a
#               footpoint whose field line is traced and fitted on its own; tilt, diam, aspect grids are not used.
#               'open': an open flux tube (area ~ r^q) centred at each (lat, lon); open_q_grid is scanned;
#               tilt, diam, aspect grids are not used.
# lat_grid, lon_grid, tilt_grid : AR centre latitude/longitude and baseline tilt [deg].
#               tilt is the baseline AXIS: angle from the local latitude circle (east-west) toward north,
#               within -90..90 deg. The footpoint order is chosen automatically so that the progenitor runs on the
#               loop leg NEARER the observer: 'down' falls toward the near footpoint, 'up' rises from it to the top.
#               NOTE: the corona is spherically symmetric, so the drift, B along the loop and the misalignment do NOT
#               depend on lat/lon/tilt. They enter only through what the observer receives from the emitting
#               segment: occultation by the star and, with beam_direction, beaming (layer 2, min_obs_seg_frac).
# diam_grid   : footpoint separation, great-circle arc length [R*] = angle between the footpoints [rad] (AR-sized: <= ~0.5).
#               Geometry sketch: docs/vca3_geometry.png (README, 'VCA3 geometry').
# aspect_grid : strand height ('dipole', 'VCA3'): apex height aspect*a above the chord midpoint, a = sin(diam/2)
#               (classic: a semi-ellipse of half-width a, one geometry per value). traced: a cut, not a grid: the
#               range (lo, hi) of the traced lines' own aspect (None for an open end, e.g. (3, None) = tall loops
#               only); None = any aspect (the log then shows which aspects each geometry allows); a list = its min..max.
# B0_grid     : field strengths [G] scanned in every fit (tuple -> log grid).
# depth_frac  : VCA3 source depth d = min(depth_frac*diam, depth_max) [R*]: d of the VCA3 source, see Aschwanden 2019 [VCA3 only].
# Ntwist_grid : VCA3 twist in turns N_twist over the loop: b = 2*pi*N_twist/L [1/R*] with L = pi*sin(diam/2) (the
#               semicircle over the footpoints), Aschwanden 2019; None -> b = 0.1/d (default), 0.0 -> potential [VCA3 only].
#               The tables give N_twist, b and Ntwist_strand = b*L_strand/(2*pi) (turns along the actual strand).
# max_misalign: VCA3: reject loops whose median strand-to-field angle exceeds this [deg].
# n_loop      : points along each loop.
# trace_ds, trace_rmax : 'user': tracing step and outer radius [R*] (an open line ends at trace_rmax).
#               'open': trace_rmax is the outer end of the tube [R*].
# open_diam_Mm: 'open': footpoint diameter of the tube [Mm].
# open_q_grid : 'open': expansion indices q (area ~ r^q, B ~ r^-q on the axis; 2 = radial).
# open_strand : 'open': footpoint offset of the path's field line from the axis [Mm]: + toward the observer, - away,
#               0 = axis. Only a number here (a (lat, lon) point cannot follow the scanned placements). Not used
#               with strand='traced'.
# ---- Field line selection [expert users only; check algorithm]
# strand      : which field line ('dipole', 'VCA3', 'open') is the progenitor's strand:
#               'classic' (default): dipole -> the field line through both footpoints, its depth solved from aspect;
#                 VCA3 -> the drawn semi-ellipse of the given aspect, filled with the VCA3 |B| (misalignment reported and
#                 cut at max_misalign).
#               'traced': a real field line of the AR bundle. Each footpoint has a patch of radius patch_frac*L_B
#                 (L_B = AR field scale = source depth d for VCA3; for the dipole L_B = diam, i.e. a horizontal dipole
#                 at depth diam whose surface B_r peaks are the footpoints). Patch 1 is covered by an m x m grid,
#                 m = ceil(sqrt(max(n_strands, 9))); per cell the centre, then the 4 points halfway to the corners, are
#                 tried, and the first line that lands inside patch 2 with its aspect in the aspect_grid range is the
#                 cell's strand; a cell with none is dropped. Aspect is a result. Misalignment 0 by construction.
#                 VCA3 geometries with diam < n_sep_min*d are skipped (the source patches would merge). A VCA3 line
#                 that never closes in patch 2 is dropped (VCA3 B_theta ~ 1/cos(theta) diverges near the other
#                 source's equatorial plane for twisted fields).
#               'open': 'classic' = open_strand; 'traced' = one footpoint per cell of the same grid over the foot
#                 circle with y >= 0 (the same for every q; no aspect). The y < 0 cells mirror them across the plane of
#                 the line of sight and the tube axis (same fit and visibility; ALGORITHM Appendix A). Off-axis
#                 strands, which diverge for q > 2, are fitted too.
# patch_frac  : 'traced': footpoint patch radius in units of L_B (0.5: B_r >= 0.72 of its peak for VCA3).
# n_sep_min   : 'traced' VCA3: minimum footpoint separation in units of d (3: the other source adds <= ~12% at a footpoint).
# n_strands   : 'traced': grid cells per patch, at least 9, rounded up to a square m x m (at most one strand per cell).
# strand_dchi2: 'traced': layer 1 keeps the best-scoring strand of each geometry x corona; at each placement layer 2
#               takes, among the strands within strand_dchi2 of that score, the one with the largest obs_seg_frac.
# ---- progenitor and emission
# modes       : progenitor modes to fit: 'fast','fast_par','alfven','tube','kink','sausage','constant' (best constant speed).
#               With relation 'nup' a constant speed leaves B out of the fit: its B0 columns are empty and its figures
#               show B-dependent curves as bands over B0_grid. Tables: one row per fit x mode ('progen_mode'), and in
#               best_per_progen-mode.csv / pick JSON wide columns '<mode>-mode_<key>' (e.g. fast-mode_B0); each fit also
#               gives |B|, V_A and nu_p/nu_B on the emitting segment (B_emit_*, VA_emit_med, nup_nuB_*). All columns: README.
#               fast = sqrt(v_A^2+c_s^2) (across B); fast_par = max(v_A, c_s) (fast speed along B, field-tied source).
# rho_ratio, B_ratio, eta : kink/sausage external medium (as in stellar_atmos.mode_speed).
# direction   : 'down' (apex -> footpoint, positive drift) or 'up' (footpoint -> apex).
# relation    : 'nup', 'nuB' or 'nuUH'.  harmonics : list of harmonics.
# ---- observed burst drift
# obs_nu_start, obs_nu_end, obs_t_start, obs_t_end : start/end frequency [MHz] and time [s] of the observed burst drift.
# beta_obs, beta_err, nu_ref : power law t = C + A (nu/nu_ref)^beta and its uncertainty.
# sigma_floor_s : minimum timing uncertainty [s].
# n_nu        : frequencies on which model and observed burst drift are compared.
# n_proc      : processes for the grid scan (one loop geometry per job): 1 -> serial, None -> all cores.
# score       : 'chi2' (mean ((t_model-t_obs)/sigma)^2 over the band) or 'drift_beta'
#               (sqrt(((drift-drift_obs)/drift_tol)^2 + ((beta-beta_obs)/beta_err)^2)). score<=1 = acceptable.
# drift_tol   : mean-drift tolerance [MHz/s] for score 'drift_beta'.
# ---- visibility and outputs
# view_lat_deg, view_lon_deg : observer direction in HGS [deg].
# beam_direction : emission pattern relative to the progenitor velocity, for what reaches the observer (layer 2):
#               None  -> occultation only (no beaming);
#               'par' -> emitted within beam_deg of the motion; 'perp' -> within beam_deg of 90 deg from it;
#               'both' -> 'par' and 'perp' as two separate studies.
#               It never changes the fit or the synthetic spectrum.
#               Each study writes relevant_obs[_<pattern>].csv / irrelevant_obs[_<pattern>].csv (one row per band-covering
#               fit x placement: obs_seg_frac, seen) and its own picks; for 'both' in the subfolders par/ and perp/.
# beam_deg    : beam half-width [deg], used only when beam_direction is set.
# cam_view    : (lat, lon) [deg] of the camera for the 3D panel of _loop3D.png; None = between observer and AR.
# field_lines : number of field lines of the chosen field model traced from around the path's footpoint (open tube:
#               from inside its base circle) for a separate figure _Bfield.png of the field structure; 0 = no figure.
# min_obs_seg_frac : a placement is 'seen' if at least this fraction of the emitting segment reaches the observer
#               (obs_seg_frac: not behind the star and, with beam_direction, inside the beam). A pick needs one seen placement.
# best_mode   : mode used to pick the best model(s) plotted. 
#               None means best mode is selected based on chi square for various modes tried.
#               A mode (e.g. 'fast', 'constant') plots only that progenitor's best fits. The tables always rank all modes.
# relevant_frac: fraction of the band-covering fits (fit x mode, best score first) saved in relevant_fits.csv;
#               the rest, and the fits that do not cover the band, go to irrelevant_fits.csv.
# plot_T_extra: also plot the best model (of best_mode if set) at these temperatures [MK], ignoring max_misalign
#               (its misalignment is reported in the JSON).
# extra_plots : False (default) saves the main figures only: _key (characteristic frequencies, n_e and |B|,
#               progenitor vs MHD speeds, all vs s with h on top; plus the drift track), _DS and _loop3D.
#               True also saves the older _profiles and _radial/_radial_UH figures.
# ridge_fwhm_s: synthetic burst drift width in the dynamic-spectrum plot [s].
###############################################################
import numpy as np

########### paths ###########
basedir='/path/to/working_folder'
outdir='loop3D_DS_search'       # inside basedir

########### star ###########
star_name='AB Dor A'
Mstar=0.86                      # [Msun]
Rstar=0.96                      # [Rsun]
mu=0.60                         # mean mass per particle [m_p]
mu_e=1.18                       # mean mass per electron [m_p]

########### temperature ###########
T_grid=[5.0,7.5,10.0,12.5,15.0]  # [MK], used when T_profile='isothermal'
T_profile='isothermal'          # 'isothermal' or 'user' (T_user below)
def T_user(h):
	# Example: 2 MK at the base rising to 8 MK with a 0.3 R* scale. Edit freely; used only when T_profile='user'.
	return 2.0+6.0*(1-np.exp(-h/0.3))

########### density ###########
n0_grid=(1.0e10,1.0e11,11)      # TOTAL base n_e [cm^-3]; tuple -> log grid
ppf_grid=[0.5,0.8,1.0]          # plane-parallel (AR) fraction of n0

########### loop and field ###########
field_model='VCA3'              # 'dipole', 'VCA3', 'user' (Br, Bth, Bph below) or 'open' (open_* below); one per run
lat_grid=30.0                   # AR centre, HGS [deg]
lon_grid=90.0
tilt_grid=10.0                  # baseline axis, -90..90 [deg]; placement affects visibility only
diam_grid=[0.1,0.2,0.3,0.4,0.5]  # footpoint separation, arc length in R*
aspect_grid=[0.5,1.0,1.5,2.0,3.0,4.0,5.0,6.0,8.0,10.0]  # loop height / half separation (classic: grid; traced: range lo..hi, or (lo, None), None)
B0_grid=(30.0,5000.0,100)       # [G], fitted; tuple -> log grid
depth_frac=[0.25,0.5]           # VCA3 source depth / diam
depth_max=0.9                   # VCA3 depth cap [R*]
Ntwist_grid=[None,0.0]          # VCA3 twist turns; None -> b = 0.1/depth; 0 = potential
max_misalign=30.0               # VCA3: max median strand-field angle [deg]
n_loop=3000                     # points along each loop
def Br(r,th,ph):
	# Example (field_model='user'): star-centred dipole along the rotation axis. Edit freely; B0 sets the scale.
	return 2*np.cos(th)/r**3
def Bth(r,th,ph):
	return np.sin(th)/r**3
def Bph(r,th,ph):
	return 0*r
trace_ds=2.0e-3                 # 'user': tracing step [R*]
trace_rmax=5.0                  # 'user', 'open': open lines stop here [R*]
open_diam_Mm=50.0               # 'open': footpoint diameter [Mm]
open_q_grid=[2.0,2.5,3.0,3.5,4.0]  # 'open': area ~ r^q, B ~ r^-q on the axis
open_strand=0.0                 # 'open': footpoint offset from the axis [Mm] (+ toward observer; 0 = axis)

########### Field line selection [expert users only; check algorithm in GitHub] ###########
strand='classic'                # 'classic' (dipole line / VCA3 semi-ellipse / open_strand) or 'traced' (patch-sampled field lines)
patch_frac=0.5                  # traced: patch radius / L_B
n_sep_min=3.0                   # traced VCA3: min diam / depth
n_strands=9                     # traced: grid cells per patch (>= 9, rounded up to a square)
strand_dchi2=0.1                # traced: score window for the layer-2 strand choice

########### progenitor and emission ###########
modes=['fast','alfven','tube','constant']  # fitted modes
rho_ratio=0.5                   # rho_e/rho_i (kink, sausage)
B_ratio=1.0                     # B_e/B_i (kink, sausage)
eta=0.5                         # sausage interpolation factor
direction='down'                # 'down' (apex -> near footpoint) or 'up'
relation='nup'                  # 'nup', 'nuB' or 'nuUH'
harmonics=[1,2]

########### observed burst drift and scoring ###########
obs_nu_start=550.0              # [MHz]
obs_nu_end=1000.0               # [MHz]
obs_t_start=0.0                 # [s]
obs_t_end=225.0                 # [s]
beta_obs=-2.48                  # t = C + A (nu/nu_ref)^beta
beta_err=0.26
nu_ref=812.0                    # [MHz]
sigma_floor_s=5.0               # minimum timing uncertainty [s]
n_nu=91                         # comparison frequencies
score='chi2'                    # 'chi2' or 'drift_beta'; <=1 acceptable
n_proc=1                        # 1 serial; None all cores
drift_tol=0.25                  # [MHz/s], for 'drift_beta'

########### visibility and outputs ###########
view_lat_deg=0.0                # observer direction, HGS [deg]
view_lon_deg=0.0
beam_direction=None             # None, 'par', 'perp' or 'both'
beam_deg=60.0                   # beam half-width [deg] (only with beam_direction)
cam_view=None                   # (lat, lon) of the 3D camera [deg]; None = auto
field_lines=30                  # field lines in the separate _Bfield.png; 0 = none
min_obs_seg_frac=0.5            # min fraction of the emitting segment reaching the observer
best_mode=None                  # None: best of any mode; or e.g. 'fast'
relevant_frac=0.1               # top fraction of fits -> relevant_fits.csv
plot_T_extra=[10.0]             # also plot the best model at these T [MK]
extra_plots=False               # True: also the older _profiles and _radial figures
ridge_fwhm_s=6.0                # synthetic burst drift width [s]
