"""Settings for radial1D_DS_search.py: every setting with its value, and the parameter guide.

Copy this file and give the copy as param_file, or on the command line: python radial1D_DS_search.py my_settings.py.
Settings left out of a copy keep the values here. Plain name=value lines, plus the functions T_user(h) and B_user(h).
Grid settings: scalar -> one value; list -> those values; tuple (lo,hi,n) -> n values (log-spaced for n0_grid, B0_grid).
"""
#################### INPUT PARAMETER GUIDE ####################
# ---- paths
# basedir, outdir : working folder and the results folder inside it.
# ---- star (two-component hydrostatic corona)
# star_name, Mstar [Msun], Rstar [Rsun], mu, mu_e : as in radial1D_DS_model_inputs.py.
# ---- temperature
# T_grid      : coronal temperatures [MK] scanned for T_profile 'isothermal'.
# T_profile   : 'isothermal' -> each value of T_grid at all heights.
#               'user'       -> T(h) from the function T_user(h) below, whose body you write: h = radial height above
#                               the photosphere [R*] (numpy array) -> T [MK] (array or scalar, > 0). n_e(h) then follows
#                               hydrostatic equilibrium with that T(h); T_grid is ignored (the one profile is used).
# ---- density
# n0_grid     : TOTAL base electron densities [cm^-3] (tuple -> log grid);  ppf_grid : plane-parallel (AR) fractions.
# ---- radial field B(h)
# B_models    : list of field models (several -> one subfolder each in outdir, combined tables in outdir); h = radial height above the photosphere [R*], r = 1 + h, q = 1 + h/L_B:
#               'open'        B0 r^-2                  radial open field: L_B = 1 by construction (L_B_grid ignored)
#               'dipole'      B0 q^-3                  AR (closed) field; Aschwanden's B_foot (1+h/h_D)^-3
#               'powerlaw'    B0 q^-alpha, alpha > 0   any other fall-off (e.g. alpha=2 for an open-like q^-2)
#               'open_closed' K1 r^-2 + K2 q^-alpha    open + closed field, alpha > 2; K1 + K2 = B0 and
#                                                      K1/K2 = open_closed_ratio, both at the footpoint (h=0)
#               'multipole'   B0 sum_l c_l q^-(l+2)    AR field with multipole_coeff
#               'user'        B_user(h) below          your function: h [R*] (numpy array) -> |B| [G] (> 0);
#                                                      B0_grid, L_B, alpha are not used (B0 is reported as 1)
# L_B_grid    : decay scales L_B [R*] scanned (all but 'open' and 'user').
# alpha_grid  : power-law indices scanned (powerlaw, open_closed only).
# open_closed_ratio_grid : K1/K2 values scanned (open_closed only).
# multipole_coeff : {l: c_l}.
# B0_grid     : base fields [G] scanned in every fit (tuple -> log grid; a list such as list(range(800,1201,10)) is linear).
# h_min, h_max, dh : radial height grid [R*].
# ---- geometry and progenitor
# cos_theta_grid : cos of the strand tilt from the radial direction (dh = ds cos(theta)); sets the path length, not v.
# modes       : progenitor modes fitted: 'fast','fast_par','alfven','tube','kink','sausage','constant' (best constant speed).
#               With relation 'nup' a constant speed leaves B out of the fit: its B0 columns are empty and its figures
#               show B-dependent curves as bands over B0_grid. Tables: one row per fit x mode ('progen_mode'), and in
#               best_per_progen-mode.csv / pick JSON wide columns '<mode>-mode_<key>' (e.g. fast-mode_B0); each fit also
#               gives |B|, V_A and nu_p/nu_B on the emitting segment (B_emit_*, VA_emit_med, nup_nuB_*). All columns: README.
#               fast = sqrt(v_A^2+c_s^2) (across B); fast_par = max(v_A, c_s) (fast speed along B, field-tied source).
# rho_ratio, B_ratio, eta : kink/sausage external medium.
# direction   : 'down' or 'up'.
# ---- emission
# relation    : 'nup', 'nuB' or 'nuUH';  harmonics : list of harmonics.
# ---- observed burst drift and scoring
# obs_nu_start, obs_nu_end, obs_t_start, obs_t_end, beta_obs, beta_err, nu_ref, sigma_floor_s : observed burst drift.
# n_nu        : frequencies on which model and observed burst drift are compared.
# n_proc      : processes for the grid scan (one grid point per job): 1 -> serial, None -> all cores.
# score       : 'drift_beta' (as stellar_MHD_par_search.py: sqrt(((drift-drift_obs)/drift_tol)^2+((beta-beta_obs)/beta_err)^2))
#               or 'chi2' (mean ((t_model-t_obs)/sigma)^2 over the band). score<=1 = acceptable.
# drift_tol   : mean-drift tolerance [MHz/s] for 'drift_beta'.
# ---- outputs
# best_mode   : None -> the plotted models are the best scores of any progenitor mode; or a mode (e.g. 'fast',
#               'constant') to plot only that progenitor's best fits. The tables always rank all modes.
# relevant_frac: fraction of the band-covering fits (grid point x mode, best score first) saved in relevant_fits.csv;
#               the rest, and the fits that do not cover the band, go to irrelevant_fits.csv.
# n_best_plots: plot the n best models; plot_best_per_cos_theta : also the best model at every cos(theta).
# extra_plots : False (default) saves the main figures only: _key (characteristic frequencies, n_e and |B|,
#               progenitor vs MHD speeds, all vs s with h on top; plus the drift track), _DS.
#               True also saves the older _profiles and _radial/_radial_UH figures.
# ridge_fwhm_s: FWHM in time [s] of the synthetic burst drift in the dynamic spectrum (fixed at every frequency).
###############################################################
import numpy as np

########### paths ###########
basedir='/path/to/working_folder'
outdir='radial1D_DS_search'     # inside basedir

########### star ###########
star_name='AB Dor A'
Mstar=0.86                      # [Msun]
Rstar=0.96                      # [Rsun]
mu=0.60                         # mean mass per particle [m_p]
mu_e=1.18                       # mean mass per electron [m_p]

########### temperature ###########
T_grid=[10.0]                   # [MK], used when T_profile='isothermal'
T_profile='isothermal'          # 'isothermal' or 'user' (T_user below)
def T_user(h):
	# Example: 2 MK at the base rising to 8 MK with a 0.3 R* scale. Edit freely; used only when T_profile='user'.
	return 2.0+6.0*(1-np.exp(-h/0.3))

########### density ###########
n0_grid=[2.0e10]                # TOTAL base n_e [cm^-3]; tuple -> log grid
ppf_grid=[0.5]                  # plane-parallel (AR) fraction of n0

########### magnetic field B(h) ###########
B_models=['dipole']             # 'open','dipole','powerlaw','open_closed','multipole','user'
B0_grid=list(range(800,1201,10))  # |B| at h=0 [G], fitted; tuple -> log grid
L_B_grid=[0.4]                  # q = 1+h/L_B [R*]; 'open' always uses r = 1+h
alpha_grid=[3.0]                # powerlaw; closed part of open_closed (> 2 there)
open_closed_ratio_grid=[0.02]   # K1/K2 open/closed at h=0 (placeholder: set for your star)
multipole_coeff={1:0.72,2:0.21,3:0.07}  # {l: c_l}
def B_user(h):
	# Example: open_closed with B0=920 G, K1/K2=0.02, L_B=0.35, alpha=3. Edit freely; used only for 'user'.
	return 18.04*(1+h)**-2+901.96*(1+h/0.35)**-3
h_min=0.0                       # radial height grid [R*]
h_max=1.5
dh=2.0e-4

########### geometry and progenitor ###########
cos_theta_grid=[0.1,0.2,0.3,0.5,0.7,0.9,1.0]  # strand tilt from radial: dh = ds cos(theta)
modes=['fast']                  # fitted: 'fast','fast_par','alfven','tube','kink','sausage','constant'
rho_ratio=0.30                  # rho_e/rho_i (kink, sausage)
B_ratio=1.0                     # B_e/B_i (kink, sausage)
eta=0.5                         # sausage interpolation factor
direction='down'                # 'down' (positive drift) or 'up'

########### emission ###########
relation='nup'                  # 'nup', 'nuB' or 'nuUH'
harmonics=[1]

########### observed burst drift and scoring ###########
obs_nu_start=550.0              # [MHz]
obs_nu_end=1000.0               # [MHz]
obs_t_start=0.0                 # [s]
obs_t_end=225.0                 # [s]
beta_obs=-2.48                  # t = C + A (nu/nu_ref)^beta
beta_err=0.26
nu_ref=812.0                    # [MHz]
sigma_floor_s=5.0               # minimum timing uncertainty [s]
n_nu=181                        # comparison frequencies
score='drift_beta'              # 'drift_beta' or 'chi2'; <=1 acceptable
n_proc=1                        # 1 serial; None all cores
drift_tol=0.25                  # [MHz/s], for 'drift_beta'

########### outputs ###########
best_mode=None                  # None: best of any mode; or e.g. 'fast'
relevant_frac=0.1               # top fraction of fits -> relevant_fits.csv
n_best_plots=8
plot_best_per_cos_theta=True
extra_plots=False               # True: also the older _profiles and _radial figures
ridge_fwhm_s=6.0                # synthetic burst drift width [s]
