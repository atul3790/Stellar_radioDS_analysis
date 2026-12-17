"""Settings for loop3D_DS_model.py: every setting with its value, and the parameter guide.

Copy this file (e.g. one per star/event) and give the copy as param_file, or on the command line:
python loop3D_DS_model.py my_settings.py. Settings left out of a copy keep the values here. Plain name=value lines, plus the functions T_user(h) and Br, Bth, Bph.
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
#               'user'   -> your field: the functions Br, Bth, Bph below, whose bodies you write. Each takes
#                           star-centred spherical coordinates r [R*] from the centre (1 = surface), th = colatitude
#                           from the north (rotation) axis [rad], ph = longitude [rad] (same frame as lat/lon; ph = 0
#                           faces the observer at view 0,0), as numpy arrays, and returns that B component (any units).
#                           The loop is the field line traced from the footpoint at (lat, lon) until it returns to the
#                           surface (closed) or reaches trace_rmax (open). tilt, diam, aspect are not used (the traced
#                           separation and aspect are reported). B0 = |B| at the footpoint (lat, lon): the field is scaled.
#                           Unlike dipole/VCA3, the placement changes the loop and hence the drift.
#               'open'   -> open flux tube, cylindrically symmetric with a circular cross-section, its axis radial
#                           through the footpoint centre (lat, lon). With z = distance along the axis from the stellar
#                           centre and rho = distance from the axis [R*]: B_z = B0 z^-q, B_rho = (q/2) B0 rho z^(-q-1)
#                           (div B = 0), so the cross-section area grows as z^q and B x area is constant
#                           (q = 2: radial expansion, a cone from the stellar centre; q > 2: super-radial). Field lines:
#                           rho = c z^(q/2). On the axis B = B0 r^-q, as the 1D 'powerlaw' with L_B = 1 and alpha = q.
#                           The path follows one field line (open_strand) up to trace_rmax. tilt, diam, aspect are not
#                           used. B0 = |B| on the axis at the surface.
# lat_deg, lon_deg : HGS latitude/longitude of the AR centre (midpoint of the footpoint baseline) [deg].
# tilt_deg    : footpoint baseline tilt [deg]; for 'dipole' it orients the moment m.
#               tilt is the baseline AXIS: angle from the local latitude circle (east-west) toward north,
#               within -90..90 deg. The footpoint order is chosen automatically so that the progenitor runs on the
#               loop leg NEARER the observer: 'down' falls toward the near footpoint, 'up' rises from it to the top.
# diam        : footpoint separation, great-circle arc length [R*] = angle between the footpoints [rad] (docs/vca3_geometry.png).
# aspect      : strand height ('dipole', VCA3 'classic'): semi-ellipse of half-width a = sin(diam/2), height aspect*a above the chord midpoint (1 = semicircle).
# B0          : field strength [G] (meaning above).
# vca_depth   : VCA3 source depth d [R*] (d of the VCA3 source, see Aschwanden 2019); None -> diam/2.
# vca_twist   : VCA3 twist in turns N_twist: b = 2*pi*N_twist/L with L = pi*sin(diam/2), Aschwanden 2019; None -> b = 0.1/d; 0 -> potential.
# n_loop      : points along the loop.
# trace_ds, trace_rmax : 'user': tracing step and outer radius [R*] (an open line ends at trace_rmax).
#               'open': trace_rmax is the outer end of the tube [R*].
# open_diam_Mm: 'open': footpoint diameter of the tube [Mm] (arc on the surface).
# open_q      : 'open': expansion index q (area ~ r^q, B ~ r^-q on the axis); > 0.
# open_strand : 'open': the field line the progenitor follows, either
#               a number = its footpoint offset from the axis [Mm]: + toward the observer (for q > 2 the line then
#                          bends toward the observer), - away from it, 0 = the axis; or
#               (lat, lon) = its footpoint [deg], which must lie inside the footpoint circle; the line is traced outward.
# ---- Field line selection [expert users only; check algorithm]
# strand      : which field line ('dipole', 'VCA3', 'open') is the progenitor's strand:
#               'classic' (default): dipole -> the field line through both footpoints, its depth solved from aspect;
#                 VCA3 -> the drawn semi-ellipse of the given aspect, filled with the VCA3 |B| (misalignment reported).
#               'traced': a real field line of the AR bundle, started at the seed (strand_phi_deg, strand_rho) in the
#                 footpoint-1 patch (radius patch_frac*L_B; L_B = source depth d for VCA3, diam for the dipole, whose
#                 horizontal dipole then sits at depth diam); aspect is not used (the line's own aspect is reported).
#                 Take the seed from a search's best_per_progen-mode.csv. VCA3 needs diam >= n_sep_min*d.
#               'open': 'classic' = open_strand; 'traced' = the footpoint (strand_phi_deg, strand_rho) in the foot circle.
#   strand_phi_deg: 'traced': seed azimuth [deg] from the baseline direction away from footpoint 2 (90: north for tilt 0);
#                 open: from the observer direction, counter-clockwise seen from above.
#   strand_rho  : 'traced': seed offset from the patch centre in units of L_B (0..patch_frac); open: / foot radius (0..1).
#   patch_frac, n_sep_min : 'traced': patch radius / L_B; VCA3 minimum diam / depth.
# ---- progenitor
# mode        : 'constant', 'alfven', 'fast', 'fast_par', 'tube', 'kink' or 'sausage'.
#               fast = sqrt(v_A^2+c_s^2) (across B); fast_par = max(v_A, c_s) (fast speed along B, field-tied source).
# const_speed : speed along the strand for mode 'constant' [Mm/s].
# rho_ratio, B_ratio, eta : rho_e/rho_i, B_e/B_i (kink, sausage) and the sausage interpolation factor.
# direction   : 'down' (apex -> footpoint: n_e rises, positive drift) or 'up' (footpoint -> apex).
# ---- emission
# relation    : 'nup', 'nuB' or 'nuUH';  harmonic : emission harmonic (nu_obs = harmonic x relation).
# nu_start, nu_end : track start/end frequency [MHz]; None -> obs_nu_start / obs_nu_end. nu_end None AND
#               show_obs False -> run to the end of the path.
# t_start     : track start time [s]; None -> obs_t_start.
# ---- observed burst drift (reference overlay)
# show_obs    : draw the observed burst drift.
# obs_nu_start, obs_nu_end, obs_t_start, obs_t_end : start/end frequency [MHz] and time [s] of the observed burst drift.
# beta_obs, beta_err, nu_ref : power law t = C + A (nu/nu_ref)^beta and its uncertainty.
# sigma_floor_s : minimum timing uncertainty [s] (drawn as the burst drift width).
# ---- plotting
# view_lat_deg, view_lon_deg : observer direction in HGS [deg] (0,0 = disk centre seen from Earth).
# beam_direction : emission pattern relative to the progenitor velocity, for what reaches the observer (layer 2):
#               None  -> occultation only (no beaming);
#               'par' -> emitted within beam_deg of the motion; 'perp' -> within beam_deg of 90 deg from it;
#               'both' -> 'par' and 'perp' as two separate studies.
#               It never changes the fit or the synthetic spectrum.
# beam_deg    : beam half-width [deg], used only when beam_direction is set.
#               _emiss-reg_2Dproj.png then shows one sky panel per pattern (magenta: reaches the observer, grey: misses), and
#               _summary.json gives emitting_obs_seg_frac[_<pattern>]: the fraction of the emitting segment that reaches the
#               observer (not behind the star and, with a pattern, inside the beam).
# cam_view    : (lat, lon) [deg] of the camera for the 3D panel of _loop3D.png; None = between observer and AR.
# field_lines : number of field lines of the chosen field model traced from around the path's footpoint (open tube:
#               from inside its base circle) for a separate figure _Bfield.png of the field structure; 0 = no figure.
#               (Parts of the track behind the star are left out of the synthetic dynamic spectrum.)
# extra_plots : False (default) saves the main figures only: _key (characteristic frequencies, n_e and |B|,
#               progenitor vs MHD speeds, all vs s with h on top; plus the drift track), _DS and _loop3D.
#               True also saves the older _profiles and _radial/_radial_UH figures.
# ridge_fwhm_s : FWHM in time [s] of the synthetic burst drift in the dynamic spectrum (fixed at every frequency).
###############################################################
import numpy as np

########### paths ###########
basedir='/path/to/working_folder'
outdir='loop3D_DS_model'        # inside basedir
out_tag='model'                 # file-name prefix

########### star ###########
star_name='AB Dor A'
Mstar=0.86                      # [Msun]
Rstar=0.96                      # [Rsun]
mu=0.60                         # mean mass per particle [m_p]
mu_e=1.18                       # mean mass per electron [m_p]

########### temperature ###########
T_MK=5.0                        # [MK], used when T_profile='isothermal'
T_profile='isothermal'          # 'isothermal' or 'user' (T_user below)
def T_user(h):
	# Example: 2 MK at the base rising to 8 MK with a 0.3 R* scale. Edit freely; used only when T_profile='user'.
	return 2.0+6.0*(1-np.exp(-h/0.3))

########### density ###########
n0=2.0e10                       # TOTAL base n_e [cm^-3]
ppf=1.0                         # plane-parallel (AR) fraction of n0

########### loop and field ###########
field_model='VCA3'              # 'dipole', 'VCA3', 'user' (Br, Bth, Bph below) or 'open' (open_* below)
lat_deg=30.0                    # AR centre, HGS [deg]
lon_deg=90.0
tilt_deg=10.0                   # baseline axis from the latitude circle, -90..90 [deg]; near leg chosen automatically
diam=0.5                        # footpoint separation, arc [R*]
aspect=3.0                      # loop height / half separation
B0=1060.0                       # [G]: dipole |B| at footpoints; VCA3 source strength; open: |B| on the axis at the surface
vca_depth=0.25                  # VCA3 source depth [R*]; None -> diam/2
vca_twist=0.0                   # VCA3 twist turns N_twist; None -> b = 0.1/depth; 0 = potential
n_loop=3000                     # points along the loop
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
open_q=2.0                      # 'open': area ~ r^q, B ~ r^-q on the axis (2 = radial)
open_strand=0.0                 # 'open': footpoint offset from the axis [Mm] (+ toward observer; 0 = axis), or (lat, lon) [deg]

########### Field line selection [expert users only; check algorithm] ###########
strand='classic'                # 'classic' or 'traced' (dipole, VCA3, open)
strand_phi_deg=0.0              # traced: seed azimuth [deg]
strand_rho=0.0                  # traced: seed offset / L_B
patch_frac=0.5                  # traced: patch radius / L_B
n_sep_min=3.0                   # traced VCA3: min diam / depth

########### progenitor ###########
mode='fast'                     # 'constant','alfven','fast','fast_par','tube','kink','sausage'
const_speed=2.0                 # [Mm/s], mode 'constant' only
rho_ratio=0.5                   # rho_e/rho_i (kink, sausage)
B_ratio=1.0                     # B_e/B_i (kink, sausage)
eta=0.5                         # sausage interpolation factor
direction='down'                # 'down' (apex -> near footpoint) or 'up' (near footpoint -> apex)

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
view_lat_deg=0.0                # observer direction, HGS [deg]
view_lon_deg=0.0
beam_direction=None             # None, 'par', 'perp' or 'both'
beam_deg=60.0                   # beam half-width [deg] (only with beam_direction)
cam_view=None                   # (lat, lon) of the 3D camera [deg]; None = auto
field_lines=30                  # field lines in the separate _Bfield.png; 0 = none
extra_plots=False               # True: also the older _profiles and _radial figures
ridge_fwhm_s=6.0                # synthetic burst drift width [s]
