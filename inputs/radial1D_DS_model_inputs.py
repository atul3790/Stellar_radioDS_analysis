"""Settings for radial1D_DS_model.py: every setting with its value, and the parameter guide.

Copy this file and give the copy as param_file, or on the command line: python radial1D_DS_model.py my_settings.py.
Settings left out of a copy keep the values here. Plain name=value lines, plus the function T_user(h).
"""
#################### INPUT PARAMETER GUIDE ####################
# ---- paths
# basedir, outdir, out_tag : working folder, results folder inside it, file-name prefix.
# ---- star (two-component hydrostatic corona)
# star_name, Mstar [Msun], Rstar [Rsun], mu, mu_e : label, mass, radius, mean mass per particle / per electron [m_p].
# T_MK        : coronal temperature [MK] for T_profile 'isothermal' (scale height and sound speed).
# T_profile   : 'isothermal' -> one temperature (T_MK, or each value of T_grid in a search) at all heights.
#               'user'       -> T(h) from the function T_user(h) below, whose body you write: h = radial height above
#                               the photosphere [R*] (numpy array) -> T [MK] (array or scalar, > 0). n_e(h) then follows
#                               hydrostatic equilibrium with that T(h), and the sound speed uses the local T.
#                               In the searches T_grid (and plot_T_extra) is ignored: the one profile is used.
# n0          : TOTAL base electron density at h=0 [cm^-3].
# ppf         : plane-parallel (AR) fraction of n0 (0.5 = equal components, as n0_pp=n0_ss in stellar_modDS_with_obs.py).
# ---- radial field B(h)
# B_models    : list of 'dipole' (B0 q^-3) and/or 'multipole' (B0 sum_l c_l q^-(l+2)), q = 1 + h/L_B.
# B0_list     : list of base fields [G]; one track per (B model, B0).
# L_B_dipole, L_B_multipole : decay scales L_B [R*] of the two models.
# multipole_coeff : {l: c_l}.
# h_min, h_max, dh : radial height grid [R*].
# ---- geometry and progenitor
# cos_theta   : cos of the angle between the strand and the radial direction: a progenitor moving ds along the
#               strand climbs/descends dh = ds cos(theta) (0 < cos_theta <= 1).
# mode        : 'constant','alfven','fast','tube','kink','sausage';  const_speed : speed along the strand [Mm/s].
# rho_ratio, B_ratio, eta : rho_e/rho_i, B_e/B_i (kink, sausage), sausage interpolation factor.
# direction   : 'down' (toward the surface: n_e rises, positive drift) or 'up'.
# ---- emission
# relation, harmonic : nu_obs = harmonic x ('nup' | 'nuB' | 'nuUH').
# nu_start, nu_end, t_start : track start/end frequency [MHz] and start time [s]; None -> the observed values
#               (nu_end None with show_obs False: run to the end of the height grid).
# ---- observed ridge (reference overlay)
# show_obs, obs_nu_start, obs_nu_end, obs_t_start, obs_t_end, beta_obs, beta_err, nu_ref, sigma_floor_s :
#               as in loop3D_DS_model_inputs.py.
# extra_plots : False (default) saves the main figures only: _key (characteristic frequencies, n_e and |B|,
#               progenitor vs MHD speeds, all vs s with h on top; plus the drift track), _DS.
#               True also saves the older _profiles and _radial/_radial_UH figures.
# ridge_fwhm_s: synthetic ridge width [s].
###############################################################
basedir='/path/to/working_folder'
outdir='radial1D_DS_model'
out_tag='model'
star_name='AB Dor A'
Mstar=0.86
Rstar=0.96
mu=0.60
mu_e=1.18
T_MK=3.0
T_profile='isothermal'
import numpy as np
def T_user(h):
	# Example: 2 MK at the base rising to 8 MK with a 0.3 R* scale. Edit freely; used only when T_profile='user'.
	return 2.0+6.0*(1-np.exp(-h/0.3))
n0=2.0e10
ppf=0.5
B_models=['dipole']
B0_list=[920.0]
L_B_dipole=0.35
L_B_multipole=0.40
multipole_coeff={1:0.72,2:0.21,3:0.07}
h_min=0.0
h_max=2.0
dh=2.0e-4
cos_theta=0.34
mode='fast'
const_speed=2.0
rho_ratio=0.5
B_ratio=1.0
eta=0.5
direction='down'
relation='nup'
harmonic=1
nu_start=None
nu_end=None
t_start=None
show_obs=True
obs_nu_start=550.0
obs_nu_end=1000.0
obs_t_start=0.0
obs_t_end=225.0
beta_obs=-2.48
beta_err=0.26
nu_ref=812.0
sigma_floor_s=5.0
extra_plots=False
ridge_fwhm_s=6.0
