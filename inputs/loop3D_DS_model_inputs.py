"""Settings for loop3D_DS_model.py: every setting with its value, and the parameter guide.

Copy this file (e.g. one per star/event) and give the copy as param_file, or on the command line:
python loop3D_DS_model.py my_settings.py. Settings left out of a copy keep the values here. Plain name=value lines, plus the function T_user(h).
"""
#################### INPUT PARAMETER GUIDE ####################
# ---- paths
# basedir     : working folder; outdir and all outputs are inside it.
# outdir      : output folder (created).
# out_tag     : file-name prefix of the outputs.
# ---- star (two-component hydrostatic corona)
# star_name   : label for plots.
# Mstar, Rstar: stellar mass [Msun] and radius [Rsun].
# mu, mu_e    : mean mass per particle and per electron [m_p].
# T_MK        : coronal temperature [MK] for T_profile 'isothermal' (scale height and sound speed).
# T_profile   : 'isothermal' -> one temperature (T_MK, or each value of T_grid in a search) at all heights.
#               'user'       -> T(h) from the function T_user(h) below, whose body you write: h = radial height above
#                               the photosphere [R*] (numpy array) -> T [MK] (array or scalar, > 0). n_e(h) then follows
#                               hydrostatic equilibrium with that T(h), and the sound speed uses the local T.
#                               In the searches T_grid (and plot_T_extra) is ignored: the one profile is used.
# n0          : TOTAL base electron density at h=0 [cm^-3].
# ppf         : plane-parallel (AR) fraction of n0; 1-ppf goes to the spherical component.
# ---- loop and field
# field_model : 'dipole' -> buried point dipole, m along the footpoint baseline, depth solved from diam and aspect;
#                           the loop is the dipole field line through both footpoints. B0 = |B| at the footpoints.
#               'VCA3'   -> two buried VCA3-NLFFF sources under the footpoints filling a semi-elliptical strand.
#                           B0 = VCA3 source strength.
# lat_deg, lon_deg : HGS latitude/longitude of the AR centre (midpoint of the footpoint baseline) [deg].
# tilt_deg    : footpoint baseline tilt [deg]; for 'dipole' it orients the moment m.
#               tilt is the baseline AXIS: angle from the local latitude circle (east-west) toward north,
#               within -90..90 deg. The footpoint order is chosen automatically so that the progenitor runs on the
#               loop leg NEARER the observer: 'down' falls toward the near footpoint, 'up' rises from it to the top.
# diam        : footpoint separation, great-circle arc length [R*] (angle = diam rad).
# aspect      : loop height / half footpoint separation (1 ~ semicircle).
# B0          : field strength [G] (meaning above).
# vca_depth   : VCA3 source depth [R*]; None -> diam/2.
# vca_twist   : VCA3 twist b [1/R*]; None -> 0.1/depth; 0 -> potential.
# n_loop      : points along the loop.
# ---- progenitor
# mode        : 'constant', 'alfven', 'fast', 'tube', 'kink' or 'sausage'.
# const_speed : speed along the strand for mode 'constant' [Mm/s].
# rho_ratio, B_ratio, eta : rho_e/rho_i, B_e/B_i (kink, sausage) and the sausage interpolation factor.
# direction   : 'down' (apex -> footpoint: n_e rises, positive drift) or 'up' (footpoint -> apex).
# ---- emission
# relation    : 'nup', 'nuB' or 'nuUH';  harmonic : emission harmonic (nu_obs = harmonic x relation).
# nu_start, nu_end : track start/end frequency [MHz]; None -> obs_nu_start / obs_nu_end. nu_end None AND
#               show_obs False -> run to the end of the path.
# t_start     : track start time [s]; None -> obs_t_start.
# ---- observed ridge (reference overlay)
# show_obs    : draw the observed ridge.
# obs_nu_start, obs_nu_end, obs_t_start, obs_t_end : start/end frequency [MHz] and time [s] of the observed ridge.
# beta_obs, beta_err, nu_ref : power law t = C + A (nu/nu_ref)^beta and its uncertainty.
# sigma_floor_s : minimum timing uncertainty [s] (drawn as the ridge width).
# ---- plotting
# view_lat_deg, view_lon_deg : observer direction in HGS [deg] (0,0 = disk centre seen from Earth).
# beam_deg    : None (default) or a half-width [deg] for a beaming DIAGNOSTIC; it does not change the fit or the
#               synthetic spectrum. _loop3D.png then shows two sky panels colouring the emitting segment by whether
#               a beam ALONG the motion (angle to the line of sight <= beam_deg) or PERPENDICULAR to it
#               (|angle - 90| <= beam_deg) reaches the observer, to judge which mode/polarisation could be seen.
# cam_view    : (lat, lon) [deg] of the camera for the 3D panel of _loop3D.png; None = between observer and AR.
#               (Parts of the track behind the star are left out of the synthetic dynamic spectrum.)
# extra_plots : False (default) saves the main figures only: _key (characteristic frequencies, n_e and |B|,
#               progenitor vs MHD speeds, all vs s with h on top; plus the drift track), _DS and _loop3D.
#               True also saves the older _profiles and _radial/_radial_UH figures.
# ridge_fwhm_s : width of the synthetic ridge in the dynamic spectrum [s].
###############################################################
basedir='/path/to/working_folder'
outdir='loop3D_DS_model'
out_tag='model'
star_name='AB Dor A'
Mstar=0.86
Rstar=0.96
mu=0.60
mu_e=1.18
T_MK=5.0
T_profile='isothermal'
import numpy as np
def T_user(h):
	# Example: 2 MK at the base rising to 8 MK with a 0.3 R* scale. Edit freely; used only when T_profile='user'.
	return 2.0+6.0*(1-np.exp(-h/0.3))
n0=2.0e10
ppf=1.0
field_model='VCA3'
lat_deg=30.0
lon_deg=90.0
tilt_deg=10.0
diam=0.5
aspect=3.0
B0=1060.0
vca_depth=0.25
vca_twist=0.0
n_loop=3000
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
view_lat_deg=0.0
view_lon_deg=0.0
beam_deg=None
cam_view=None
extra_plots=False
ridge_fwhm_s=6.0
