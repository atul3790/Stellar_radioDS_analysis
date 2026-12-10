"""Settings for radial1D_DS_search.py: every setting with its value, and the parameter guide.

Copy this file and give the copy as param_file, or on the command line: python radial1D_DS_search.py my_settings.py.
Settings left out of a copy keep the values here. Plain name=value lines, plus the function T_user(h).
Grid settings: scalar -> one value; list -> those values; tuple (lo,hi,n) -> n values (log-spaced for n0_grid, B0_grid).
"""
#################### INPUT PARAMETER GUIDE ####################
# ---- paths
# basedir, outdir : working folder and the results folder inside it.
# ---- star (two-component hydrostatic corona)
# star_name, Mstar [Msun], Rstar [Rsun], mu, mu_e : as in radial1D_DS_model_inputs.py.
# T_profile   : 'isothermal' -> one temperature (T_MK, or each value of T_grid in a search) at all heights.
#               'user'       -> T(h) from the function T_user(h) below, whose body you write: h = radial height above
#                               the photosphere [R*] (numpy array) -> T [MK] (array or scalar, > 0). n_e(h) then follows
#                               hydrostatic equilibrium with that T(h), and the sound speed uses the local T.
#                               In the searches T_grid (and plot_T_extra) is ignored: the one profile is used.
# T_grid [MK], n0_grid (TOTAL base n_e, cm^-3), ppf_grid (plane-parallel fraction) : corona scan.
# ---- radial field B(h)
# B_models    : list of 'dipole' and/or 'multipole' (q = 1 + h/L_B).
# L_B_grid    : decay scales L_B [R*] scanned (both models).
# multipole_coeff : {l: c_l}.
# B0_grid     : base fields [G] scanned in every fit (tuple -> log grid; a list such as list(range(800,1201,10)) is linear).
# h_min, h_max, dh : radial height grid [R*].
# ---- geometry and progenitor
# cos_theta_grid : cos of the strand tilt from the radial direction (dh = ds cos(theta)).
# modes       : progenitor modes fitted: 'fast','alfven','tube','kink','sausage','constant' (best constant speed).
# rho_ratio, B_ratio, eta : kink/sausage external medium.
# direction   : 'down' or 'up'.
# relation    : 'nup', 'nuB' or 'nuUH';  harmonics : list of harmonics.
# ---- observed ridge and scoring
# obs_nu_start, obs_nu_end, obs_t_start, obs_t_end, beta_obs, beta_err, nu_ref, sigma_floor_s : observed ridge.
# n_nu        : frequencies on which model and observed ridge are compared.
# score       : 'drift_beta' (as stellar_MHD_par_search.py: sqrt(((drift-drift_obs)/drift_tol)^2+((beta-beta_obs)/beta_err)^2))
#               or 'chi2' (mean ((t_model-t_obs)/sigma)^2 over the band). score<=1 = acceptable.
# drift_tol   : mean-drift tolerance [MHz/s] for 'drift_beta'.
# ---- outputs
# best_mode   : mode whose ranking picks the plotted models.
# n_best_plots: plot the n best models; plot_best_per_cos_theta : also the best model at every cos(theta).
# extra_plots : False (default) saves the main figures only: _key (characteristic frequencies, n_e and |B|,
#               progenitor vs MHD speeds, all vs s with h on top; plus the drift track), _DS.
#               True also saves the older _profiles and _radial/_radial_UH figures.
# ridge_fwhm_s: synthetic ridge width [s].
###############################################################
basedir='/path/to/working_folder'
outdir='radial1D_DS_search'
star_name='AB Dor A'
Mstar=0.86
Rstar=0.96
mu=0.60
mu_e=1.18
T_grid=[10.0]
T_profile='isothermal'
import numpy as np
def T_user(h):
	# Example: 2 MK at the base rising to 8 MK with a 0.3 R* scale. Edit freely; used only when T_profile='user'.
	return 2.0+6.0*(1-np.exp(-h/0.3))
n0_grid=[2.0e10]
ppf_grid=[0.5]
B_models=['dipole']
L_B_grid=[0.4]
multipole_coeff={1:0.72,2:0.21,3:0.07}
B0_grid=list(range(800,1201,10))
h_min=0.0
h_max=1.5
dh=2.0e-4
cos_theta_grid=[0.1,0.2,0.3,0.5,0.7,0.9,1.0]
modes=['fast']
rho_ratio=0.30
B_ratio=1.0
eta=0.5
direction='down'
relation='nup'
harmonics=[1]
obs_nu_start=550.0
obs_nu_end=1000.0
obs_t_start=0.0
obs_t_end=225.0
beta_obs=-2.48
beta_err=0.26
nu_ref=812.0
sigma_floor_s=5.0
n_nu=181
score='drift_beta'
drift_tol=0.25
best_mode='fast'
n_best_plots=8
plot_best_per_cos_theta=True
extra_plots=False
ridge_fwhm_s=6.0
