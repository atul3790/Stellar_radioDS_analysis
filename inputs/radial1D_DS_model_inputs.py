"""Settings for radial1D_DS_model.py: every setting with its value, and the parameter guide.

Copy this file and give the copy as param_file, or on the command line: python radial1D_DS_model.py my_settings.py.
Settings left out of a copy keep the values here. Plain name=value lines, plus the functions T_user(h) and B_user(h).
"""
#################### INPUT PARAMETER GUIDE ####################
# ---- paths
# basedir, outdir, out_tag : working folder, results folder inside it, file-name prefix.
# ---- star (two-component hydrostatic corona)
# star_name, Mstar [Msun], Rstar [Rsun], mu, mu_e : label, mass, radius, mean mass per particle / per electron [m_p].
# ---- temperature
# T_MK        : coronal temperature [MK] for T_profile 'isothermal' (scale height and sound speed).
# T_profile   : 'isothermal' -> one temperature (T_MK) at all heights.
#               'user'       -> T(h) from the function T_user(h) below, whose body you write: h = radial height above
#                               the photosphere [R*] (numpy array) -> T [MK] (array or scalar, > 0). n_e(h) then follows
#                               hydrostatic equilibrium with that T(h), and the sound speed uses the local T.
# ---- density
# n0          : TOTAL base electron density at h=0 [cm^-3].
# ppf         : plane-parallel (AR) fraction of n0 (0.5 = equal components, as n0_pp=n0_ss in stellar_modDS_with_obs.py).
# ---- radial field B(h)
# B_models    : list of field models; h = radial height above the photosphere [R*], r = 1 + h, q = 1 + h/L_B:
#               'open'        B0 r^-2                  radial open field: L_B = 1 by construction (L_B ignored)
#               'dipole'      B0 q^-3                  AR (closed) field; Aschwanden's B_foot (1+h/h_D)^-3
#               'powerlaw'    B0 q^-alpha, alpha > 0   any other fall-off (e.g. alpha=2 for an open-like q^-2)
#               'open_closed' K1 r^-2 + K2 q^-alpha    open + closed field, alpha > 2; K1 + K2 = B0 and
#                                                      K1/K2 = open_closed_ratio, both at the footpoint (h=0)
#               'multipole'   B0 sum_l c_l q^-(l+2)    AR field with multipole_coeff
#               'user'        B_user(h) below          your function: h [R*] (numpy array) -> |B| [G] (> 0);
#                                                      B0_list, L_B, alpha are not used (one track)
# B0_list     : list of base coronal field strengths [G] at h=0; one track per (B model, B0).
# L_B         : decay scale [R*] in q (dipole, powerlaw, multipole, closed part of open_closed).
# alpha       : power-law index (powerlaw; closed part of open_closed).
# open_closed_ratio : K1/K2, open over closed field at the footpoint (open_closed only).
# multipole_coeff : {l: c_l}.
# h_min, h_max, dh : radial height grid [R*].
# ---- geometry and progenitor
# cos_theta   : cos of the angle between the strand and the radial direction: a progenitor moving ds along the
#               strand climbs/descends dh = ds cos(theta) (0 < cos_theta <= 1). It sets the path length, not v.
# mode        : 'constant','alfven','fast','fast_par','tube','kink','sausage';  const_speed : speed along the strand [Mm/s].
#               fast = sqrt(v_A^2+c_s^2) (across B); fast_par = max(v_A, c_s) (fast speed along B, field-tied source).
# rho_ratio, B_ratio, eta : rho_e/rho_i, B_e/B_i (kink, sausage), sausage interpolation factor.
# direction   : 'down' (toward the surface: n_e rises, positive drift) or 'up'.
# ---- emission
# relation, harmonic : nu_obs = harmonic x ('nup' | 'nuB' | 'nuUH').
# nu_start, nu_end, t_start : track start/end frequency [MHz] and start time [s]; None -> the observed values
#               (nu_end None with show_obs False: run to the end of the height grid).
# ---- observed burst drift (reference overlay)
# show_obs, obs_nu_start, obs_nu_end, obs_t_start, obs_t_end, beta_obs, beta_err, nu_ref, sigma_floor_s :
#               as in loop3D_DS_model_inputs.py.
# ---- plotting
# extra_plots : False (default) saves the main figures only: _key (characteristic frequencies, n_e and |B|,
#               progenitor vs MHD speeds, all vs s with h on top; plus the drift track), _DS.
#               True also saves the older _profiles and _radial/_radial_UH figures.
# ridge_fwhm_s: FWHM in time [s] of the synthetic burst drift in the dynamic spectrum (fixed at every frequency).
###############################################################
import numpy as np

########### paths ###########
basedir='/path/to/working_folder'
outdir='radial1D_DS_model'      # inside basedir
out_tag='model'                 # file-name prefix

########### star ###########
star_name='AB Dor A'
Mstar=0.86                      # [Msun]
Rstar=0.96                      # [Rsun]
mu=0.60                         # mean mass per particle [m_p]
mu_e=1.18                       # mean mass per electron [m_p]

########### temperature ###########
T_MK=3.0                        # [MK], used when T_profile='isothermal'
T_profile='isothermal'          # 'isothermal' or 'user' (T_user below)
def T_user(h):
	# Example: 2 MK at the base rising to 8 MK with a 0.3 R* scale. Edit freely; used only when T_profile='user'.
	return 2.0+6.0*(1-np.exp(-h/0.3))

########### density ###########
n0=2.0e10                       # TOTAL base n_e [cm^-3]
ppf=0.5                         # plane-parallel (AR) fraction of n0

########### magnetic field B(h) ###########
B_models=['dipole']             # 'open','dipole','powerlaw','open_closed','multipole','user'
B0_list=[920.0]                 # |B| at h=0 [G]; one track each
L_B=0.35                        # q = 1+h/L_B [R*]; 'open' always uses r = 1+h
alpha=3.0                       # powerlaw index; closed part of open_closed (> 2 there)
open_closed_ratio=0.02          # K1/K2 open/closed at h=0 (placeholder: set for your star)
multipole_coeff={1:0.72,2:0.21,3:0.07}  # {l: c_l}
def B_user(h):
	# Example: open_closed with B0=920 G, K1/K2=0.02, L_B=0.35, alpha=3. Edit freely; used only for 'user'.
	return 18.04*(1+h)**-2+901.96*(1+h/0.35)**-3
h_min=0.0                       # radial height grid [R*]
h_max=2.0
dh=2.0e-4

########### geometry and progenitor ###########
cos_theta=0.34                  # strand tilt from radial: dh = ds cos(theta)
mode='fast'                     # 'constant','alfven','fast','fast_par','tube','kink','sausage'
const_speed=2.0                 # [Mm/s], mode 'constant' only
rho_ratio=0.5                   # rho_e/rho_i (kink, sausage)
B_ratio=1.0                     # B_e/B_i (kink, sausage)
eta=0.5                         # sausage interpolation factor
direction='down'                # 'down' (positive drift) or 'up'

########### emission ###########
relation='nup'                  # 'nup', 'nuB' or 'nuUH'
harmonic=1
nu_start=None                   # [MHz]; None -> obs_nu_start
nu_end=None                     # [MHz]; None -> obs_nu_end
t_start=None                    # [s]; None -> obs_t_start

########### observed burst drift ###########
show_obs=True
obs_nu_start=550.0              # [MHz]
obs_nu_end=1000.0               # [MHz]
obs_t_start=0.0                 # [s]
obs_t_end=225.0                 # [s]
beta_obs=-2.48                  # t = C + A (nu/nu_ref)^beta
beta_err=0.26
nu_ref=812.0                    # [MHz]
sigma_floor_s=5.0               # minimum timing uncertainty [s]

########### plotting ###########
extra_plots=False               # True: also the older _profiles and _radial figures
ridge_fwhm_s=6.0                # synthetic burst drift width [s]
