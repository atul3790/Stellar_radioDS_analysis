"""
Coronal density, magnetic-field, radio-frequency, and frequency-gradient profiles.

The atmosphere is the sum of plane-parallel and spherical hydrostatic density
components. Two magnetic prescriptions are available, selected with `B_model`:

    'dipole'    : scaled dipole,     B/B0 = q^-3,                      q = 1 + (r-1)/B_scale
    'multipole' : scaled multipole,  B/B0 = 0.72 q^-3 + 0.21 q^-4 + 0.07 q^-5,
                                                                       q = 1 + (r-1)/B_scale_mp
    'both'      : plot both models together

r is the centre-based stellar radius in units of R_star. Only the selected
model(s) are drawn in the final figures, and the model choice is added to the
figure titles and output file names.
"""

import builtins
import os

import matplotlib.pyplot as plt
import numpy as np
from matplotlib import ticker as mticker


#################### INPUT ####################

basedir = "./"
star_name = "AB Dor A"

# Stellar / coronal parameters
M_star = 0.86              # M_sun
R_star = 0.96              # R_sun
T_MK = 3.3                 # MK
mu = 0.60                  # mean particle mass / m_p

# Density model
n0 = 1.0e10                # cm^-3; amplitude of EACH density component
n0_ss = n0                 # spherical / quiescent component
n0_pp = n0                 # plane-parallel / active-region component

# Magnetic model
B_model = "dipole"           # 'dipole', 'multipole', or 'both'
B0 = (500.0, 1100.0)       # G; scalar or (low, high)
B_scale = 0.35             # R_star; magnetic radial decay scale for dipole model
B_scale_mp = 0.20          # R_star; magnetic radial decay scale for multipole model

# Height / observing-frequency range
h_max = 2.5                # maximum height above photosphere, in R_star
h_step = 0.01              # R_star
obs_band_MHz = (550.0, 1000.0)
nu_cutoff_MHz = 10.0       # None disables plasma-frequency cutoff

# Plot controls
frequency_yscale = "sqrt"   # "linear", "sqrt", or "log"
ratio_choice = 1            # 1: nu_p/nu_B ; 2: nu_B/nu_p
ratio_ylim = (0, 5)         # None for automatic limits
show_obs_third = True
show_obs_half_UH = True
plasma_ticks_MHz = None     # None -> use evenly spaced height locations
dpi = 90

################################################


#################### CONSTANTS ####################

G = 6.67430e-11
mp = 1.67262e-27
kb = 1.380649e-23
Msun = 1.98847e30
Rsun = 6.957e8
gyro_coeff_MHz_G = 2.799249

T_K = T_MK * 1.0e6
R_star_Mm = R_star * Rsun / 1.0e6
h_min = 0.0

A_hydro = mu * mp * G * M_star * Msun / (kb * T_K * R_star * Rsun)


#################### VALIDATION / GRID ####################

if not (builtins.min(M_star, R_star, T_K, mu, h_step, B_scale, B_scale_mp) > 0):
    raise ValueError("M_star, R_star, T, mu, h_step, B_scale and B_scale_mp must be positive.")

if h_max <= h_min:
    raise ValueError("h_max must exceed h_min.")

if n0_ss < 0 or n0_pp < 0 or (n0_ss + n0_pp) <= 0:
    raise ValueError("Density amplitudes must be non-negative with positive sum.")

if ratio_choice not in (1, 2):
    raise ValueError("ratio_choice must be 1 (nu_p/nu_B) or 2 (nu_B/nu_p).")

if frequency_yscale not in ("linear", "sqrt", "log"):
    raise ValueError("frequency_yscale must be 'linear', 'sqrt', or 'log'.")

if nu_cutoff_MHz is not None and nu_cutoff_MHz <= 0:
    raise ValueError("nu_cutoff_MHz must be positive or None.")

B_model = str(B_model).strip().lower()
if B_model not in ("dipole", "multipole", "both"):
    raise ValueError("B_model must be 'dipole', 'multipole', or 'both'.")
show_dipole = B_model in ("dipole", "both")
show_multipole = B_model in ("multipole", "both")

B_limits = np.atleast_1d(B0).astype(float)
if B_limits.size not in (1, 2) or np.any(B_limits <= 0):
    raise ValueError("B0 must be a positive scalar or a (low, high) pair.")

B_low = float(np.min(B_limits))
B_high = float(np.max(B_limits))

obs_low, obs_high = map(float, obs_band_MHz)
if obs_low <= 0 or obs_high <= obs_low:
    raise ValueError("obs_band_MHz must be a positive increasing (low, high) tuple.")

ratio_mode = "plasma_over_frequency" if ratio_choice == 1 else "frequency_over_plasma"

n_h = int(np.floor((h_max - h_min) / h_step + 1e-9)) + 1
h = h_min + h_step * np.arange(n_h)
r = 1.0 + h  # centre-based radius in units of R_star

os.makedirs(basedir, exist_ok=True)


#################### DENSITY / FIELD PROFILES ####################

def ne(r_Rstar, fct=1.0):
    """Electron density [cm^-3] at centre-based radius r/R_star."""
    rr = np.asarray(r_Rstar, dtype=float)
    return fct * (
        n0_pp * np.exp(-A_hydro * (rr - 1.0))
        + n0_ss * np.exp(-A_hydro * (1.0 - 1.0 / rr))
    )


def nup(ne_cm3):
    """Electron plasma frequency [MHz] for ne in cm^-3."""
    return 8.980e-3 * np.sqrt(np.asarray(ne_cm3, dtype=float))


def _q_from_r(r_Rstar, B_scl):
    """Scaled magnetic radial coordinate."""
    return 1.0 + (np.asarray(r_Rstar, dtype=float) - 1.0) / B_scl


def B(r_Rstar, B0=300.0):
    """
    Scaled multipole magnetic field [G].

    B/B0 = 0.72 q^-3 + 0.21 q^-4 + 0.07 q^-5,  q = 1 + (r-1)/B_scale_mp
    """
    q = _q_from_r(r_Rstar, B_scale_mp)
    return B0 * (0.72 / q**3 + 0.21 / q**4 + 0.07 / q**5)


def Bsun(r_Rstar, B0=300.0):
    """Scaled dipole magnetic field [G]: B/B0 = q^-3,  q = 1 + (r-1)/B_scale."""
    q = _q_from_r(r_Rstar, B_scale)
    return B0 * q**-3


def dBsun_dh_unit(r_Rstar):
    """
    d(B/B0)/d(h/R_star) for the scaled dipole.
    Since q = 1 + h/B_scale, dq/dh = 1/B_scale.
    """
    q = _q_from_r(r_Rstar, B_scale)
    return -(3.0 / B_scale) * q**-4


def dB_dh_unit(r_Rstar):
    """
    d(B/B0)/d(h/R_star) for the scaled multipole.
    """
    q = _q_from_r(r_Rstar, B_scale_mp)
    return (1.0 / B_scale_mp) * (
        -3.0 * 0.72 / q**4
        -4.0 * 0.21 / q**5
        -5.0 * 0.07 / q**6
    )


nes = ne(r)
nups = nup(nes)

# As r -> infinity, the plane-parallel term vanishes and the spherical
# component approaches n0_ss exp(-A_hydro).
nu_infinity = nup(n0_ss * np.exp(-A_hydro))

if nu_cutoff_MHz is not None:
    hits = np.flatnonzero(nups < nu_cutoff_MHz)

    if hits.size:
        stop = int(hits[0]) + 1
        h, r, nes, nups = [arr[:stop] for arr in (h, r, nes, nups)]
        print(f"Cutoff reached at h/R_star = {h[-1]:.2f}")

    elif nu_cutoff_MHz <= nu_infinity:
        print(
            "Cutoff unreachable: asymptotic plasma frequency "
            f"{nu_infinity:.2f} MHz; using h_max."
        )

    else:
        print("Cutoff lies beyond h_max; using h_max.")


#################### FREQUENCIES / GRADIENTS ####################
# Both models are evaluated (cheap); only the selected ones are plotted.

# Magnetic profiles
Bs1_l1 = Bsun(r, B_low)
Bs1_l2 = Bsun(r, B_high)
Bs2_l1 = B(r, B_low)
Bs2_l2 = B(r, B_high)

# Fundamental electron gyrofrequencies
nuBs1_l1 = gyro_coeff_MHz_G * Bs1_l1
nuBs1_l2 = gyro_coeff_MHz_G * Bs1_l2
nuBs2_l1 = gyro_coeff_MHz_G * Bs2_l1
nuBs2_l2 = gyro_coeff_MHz_G * Bs2_l2

# Density derivative with respect to normalized height h/R_star
dne_dh_Rstar = -A_hydro * (
    n0_pp * np.exp(-A_hydro * (r - 1.0))
    + n0_ss * np.exp(-A_hydro * (1.0 - 1.0 / r)) / r**2
)

# Plasma-frequency derivative [MHz / R_star]
dnup_dh_Rstar = 0.5 * nups * dne_dh_Rstar / nes

# Gyrofrequency derivatives [MHz / R_star]
dnuBs1_l1_Rstar = gyro_coeff_MHz_G * B_low * dBsun_dh_unit(r)
dnuBs1_l2_Rstar = gyro_coeff_MHz_G * B_high * dBsun_dh_unit(r)
dnuBs2_l1_Rstar = gyro_coeff_MHz_G * B_low * dB_dh_unit(r)
dnuBs2_l2_Rstar = gyro_coeff_MHz_G * B_high * dB_dh_unit(r)

# Convert all gradients to MHz/Mm
dnup_dh = dnup_dh_Rstar / R_star_Mm
dnuBs1_l1 = dnuBs1_l1_Rstar / R_star_Mm
dnuBs1_l2 = dnuBs1_l2_Rstar / R_star_Mm
dnuBs2_l1 = dnuBs2_l1_Rstar / R_star_Mm
dnuBs2_l2 = dnuBs2_l2_Rstar / R_star_Mm

# Upper-hybrid frequencies
nuUHs1_l1 = np.sqrt(nups**2 + (gyro_coeff_MHz_G * Bs1_l1)**2)
nuUHs1_l2 = np.sqrt(nups**2 + (gyro_coeff_MHz_G * Bs1_l2)**2)
nuUHs2_l1 = np.sqrt(nups**2 + (gyro_coeff_MHz_G * Bs2_l1)**2)
nuUHs2_l2 = np.sqrt(nups**2 + (gyro_coeff_MHz_G * Bs2_l2)**2)

# Upper-hybrid gradients [MHz/Mm]
# (the nuB gradients above were overwritten with MHz/Mm values, so recompute
#  the gyrofrequency itself from B for the UH derivative)
nuB_s1_l1 = gyro_coeff_MHz_G * Bs1_l1
nuB_s1_l2 = gyro_coeff_MHz_G * Bs1_l2
nuB_s2_l1 = gyro_coeff_MHz_G * Bs2_l1
nuB_s2_l2 = gyro_coeff_MHz_G * Bs2_l2

dnuUHs1_l1 = (nups * dnup_dh + nuB_s1_l1 * dnuBs1_l1) / nuUHs1_l1
dnuUHs1_l2 = (nups * dnup_dh + nuB_s1_l2 * dnuBs1_l2) / nuUHs1_l2
dnuUHs2_l1 = (nups * dnup_dh + nuB_s2_l1 * dnuBs2_l1) / nuUHs2_l1
dnuUHs2_l2 = (nups * dnup_dh + nuB_s2_l2 * dnuBs2_l2) / nuUHs2_l2


#################### PLOT HELPERS ####################

# Style for each B model (colour / hatch kept as in the original script)
DIP = dict(color="b", hatch="++", alpha=0.25)
MUL = dict(color="gray", hatch=".", alpha=0.4)


def apply_frequency_scale(ax, ymax):
    """Apply the requested frequency-axis display transform."""
    if frequency_yscale == "sqrt":
        ax.set_yscale(
            "function",
            functions=(lambda v: np.sqrt(np.maximum(v, 0.0)), np.square),
        )
        ax.set_ylim(0, 1.05 * float(ymax))

        if obs_high > 10000:
            ax.yaxis.set_major_locator(mticker.MaxNLocator(6))
        else:
            ax.set_yticks([0, 100, 250, 500, 850, 1500, 2500, 3500])

    elif frequency_yscale == "log":
        ax.set_yscale("log")


def apply_height_axis(ax, height_ticks, xlabel=False):
    """Apply the common sqrt-height display transform."""
    ax.set_xscale("function", functions=(np.sqrt, np.square))
    ax.set_xticks(height_ticks)
    ax.xaxis.set_major_formatter(mticker.FormatStrFormatter("%g"))
    ax.set_xlim(h[0], builtins.max(h[-1], h[0] + h_step))

    if xlabel:
        ax.set_xlabel(r"Height above photosphere, $h/R_\star$", fontsize=15)

    ax.tick_params(labelsize=12)
    ax.grid(alpha=0.2)


def add_plasma_frequency_top_axis(ax, tick_h, tick_nup, show_label=True):
    """Map the plotted height coordinates to local plasma frequency."""
    top = ax.twiny()
    top.set_xscale("function", functions=(np.sqrt, np.square))
    top.set_xlim(h[0], builtins.max(h[-1], h[0] + h_step))
    top.set_xticks(tick_h)
    top.set_xticklabels([f"{v:.0f}" for v in tick_nup])

    if show_label:
        top.set_xlabel(r"$\nu_p(h)$ (MHz)", fontsize=12, labelpad=8)

    top.tick_params(labelsize=11)
    return top


def model_title_tag():
    """Short text describing the selected B model(s) and their scale heights."""
    parts = []
    if show_dipole:
        parts.append(rf"dipole ($B_{{\rm scale}}={B_scale:g}\,R_\star$)")
    if show_multipole:
        parts.append(rf"multipole ($B_{{\rm scale}}={B_scale_mp:g}\,R_\star$)")
    return "B model: " + " + ".join(parts)


# Common height ticks
height_ticks = np.array(
    [0.0, 0.1, 0.25, 0.5, 1.0, 1.5, 2.0, 2.5, 3.0, 4.0, 5.0,
     7.0, 10.0, 15.0, 20.0, 30.0, 50.0, 100.0]
)
height_ticks = height_ticks[(height_ticks >= h[0]) & (height_ticks <= h[-1])]

# Top-axis plasma-frequency ticks
if plasma_ticks_MHz is None:
    tick_h = np.linspace(h[0], h[-1], 5)
    tick_nup = nup(ne(1.0 + tick_h))
else:
    tick_nup = np.asarray(plasma_ticks_MHz, dtype=float)
    tick_nup = tick_nup[(tick_nup >= nups[-1]) & (tick_nup <= nups[0])]
    tick_h = np.interp(tick_nup, nups[::-1], h[::-1])


#################### FIGURE 1 ####################

fig = plt.figure(figsize=(10, 8), dpi=dpi)

ax = fig.add_subplot(221)
ax1 = fig.add_subplot(223, sharex=ax)
ax2 = fig.add_subplot(222, sharex=ax)
ax3 = fig.add_subplot(224, sharex=ax)

# (a) Density and magnetic field
ax.plot(h, nes / 1e9, "k", label=r"$n_e$")
ax.set_ylabel(r"$n_e$ ($10^9$ cm$^{-3}$)", fontsize=16)

axb = ax.twinx()
if show_dipole:
    axb.fill_between(h, Bs1_l1, Bs1_l2, label="B: Dipole", **DIP)
if show_multipole:
    axb.fill_between(h, Bs2_l1, Bs2_l2, label="B: Multipole", **MUL)
axb.set_ylabel(r"$|B_r|$ (G)", fontsize=16)
axb.tick_params(labelsize=12)

ax.legend(handles=list(ax.lines) + list(axb.collections),
          loc="upper right", fontsize=11)
ax.set_title("(a) Density and radial magnetic field", fontsize=14)

# (b) Plasma, gyro, and observing frequencies
ax1.plot(h, nups, "k", label=r"$\nu_p$")
if show_dipole:
    ax1.fill_between(h, nuBs1_l1 if False else nuB_s1_l1, nuB_s1_l2,
                     label=r"$\nu_B$: Dipole", **DIP)
if show_multipole:
    ax1.fill_between(h, nuB_s2_l1, nuB_s2_l2,
                     label=r"$\nu_B$: Multipole", **MUL)
ax1.fill_between(
    h, obs_low, obs_high,
    color="r", alpha=0.25, hatch="/", label=r"$\nu_{\rm obs}$"
)

if show_obs_third:
    ax1.fill_between(
        h, obs_low / 3.0, obs_high / 3.0,
        color="olive", alpha=0.25, hatch="\\",
        label=r"$\nu_{\rm obs}/3$"
    )

ymax_candidates = [np.nanmax(nups), obs_high]
if show_dipole:
    ymax_candidates.append(np.nanmax(nuB_s1_l2))
if show_multipole:
    ymax_candidates.append(np.nanmax(nuB_s2_l2))
ymax = np.nanmax(ymax_candidates)
apply_frequency_scale(ax1, ymax)

ax1.set_ylabel(r"$\nu$ (MHz)", fontsize=16)
ax1.legend(fontsize=11, ncol=2)
ax1.set_title(r"(b) Plasma, gyro and observing $\nu(h)$", fontsize=14)

# (c) Frequency ratios (lo/hi arrays for each selected model)
nuB_dip_lo, nuB_dip_hi = nuB_s1_l1, nuB_s1_l2      # low-B, high-B gyrofrequency
nuB_mul_lo, nuB_mul_hi = nuB_s2_l1, nuB_s2_l2

if ratio_mode == "frequency_over_plasma":
    dip_r1, dip_r2 = nuB_dip_lo / nups, nuB_dip_hi / nups
    mul_r1, mul_r2 = nuB_mul_lo / nups, nuB_mul_hi / nups
    obs_r1, obs_r2 = obs_low / nups, obs_high / nups
    third_r1, third_r2 = obs_low / (3.0 * nups), obs_high / (3.0 * nups)
    ratio_label = r"$\nu/\nu_p$"
    thresholds = [
        (1.0 / 3.0, "-", r"$1/3$"),
        (1.0 / 0.3, "--", r"$1/0.3$"),
        (1.0 / 1.3, ":", r"$1/1.3$"),
    ]

else:
    dip_r1, dip_r2 = nups / nuB_dip_hi, nups / nuB_dip_lo
    mul_r1, mul_r2 = nups / nuB_mul_hi, nups / nuB_mul_lo
    obs_r1, obs_r2 = nups / obs_high, nups / obs_low
    third_r1, third_r2 = 3.0 * nups / obs_high, 3.0 * nups / obs_low
    ratio_label = r"$\nu_p/\nu$"
    thresholds = [
        (3.0, "-", "3"),
        (0.3, "--", "0.3"),
        (1.3, ":", "1.3"),
    ]

if show_dipole:
    ax2.fill_between(h, dip_r1, dip_r2, **DIP)
if show_multipole:
    ax2.fill_between(h, mul_r1, mul_r2, **MUL)
ax2.fill_between(h, obs_r1, obs_r2, color="r", hatch="/", alpha=0.25)

if show_obs_third:
    ax2.fill_between(
        h, third_r1, third_r2,
        color="olive", hatch="\\", alpha=0.25
    )

for value, style, label in thresholds:
    ax2.axhline(value, color="k", ls=style, label=f"{ratio_label} = {label}")

ax2.axhline(1.0, color="g", label=f"{ratio_label} = 1")
ax2.set_ylabel(ratio_label, fontsize=16)

if ratio_ylim is not None:
    ax2.set_ylim(ratio_ylim)

ax2.legend(loc="upper right", fontsize=10, ncol=2)
ax2.set_title("(c) Frequency ratios", fontsize=14)

# (d) Frequency gradients
ax3.plot(h, dnup_dh, "k", label=r"$\nabla_h\nu_p$")
if show_dipole:
    ax3.fill_between(h, dnuBs1_l2, dnuBs1_l1,
                     label=r"$\nabla_h\nu_B$: Dipole", **DIP)
if show_multipole:
    ax3.fill_between(h, dnuBs2_l2, dnuBs2_l1,
                     label=r"$\nabla_h\nu_B$: Multipole", **MUL)

ax3.set_yscale("symlog", linthresh=0.01)
ax3.set_ylabel(r"$\nabla_h\nu$ (MHz/Mm)", fontsize=16)
ax3.legend(fontsize=11)
ax3.set_title("(d) Frequency gradients", fontsize=14)

# Shared height axes
for panel in (ax, ax1, ax2, ax3):
    apply_height_axis(panel, height_ticks, xlabel=(panel in (ax1, ax3)))

for panel in (ax1, ax2, ax3):
    panel.tick_params(
        axis="y", which="both", right=True, direction="in", labelright=False
    )

# Plasma-frequency top axes on right-hand panels.
# Keep the axis label only on the upper-right panel.
add_plasma_frequency_top_axis(ax2, tick_h, tick_nup, show_label=True)
add_plasma_frequency_top_axis(ax3, tick_h, tick_nup, show_label=False)

fig.suptitle(
    f"{star_name}: T = {T_MK:g} MK; surface |B| = {B_low:g}–{B_high:g} G; "
    + model_title_tag() + "\n"
    + rf"$M={M_star:g}\,M_\odot$; $R={R_star:g}\,R_\odot$; "
    + rf"coronal base $n_e={n0_ss+n0_pp:.2e}$ cm$^{{-3}}$",
    fontsize=13,
)

fig.tight_layout()
out1 = os.path.join(
    basedir, star_name.replace(" ", "") + f"_1D_profiles_{B_model}.png"
)
fig.savefig(out1, dpi=dpi)
plt.close(fig)


#################### FIGURE 2: UPPER-HYBRID DIAGNOSTICS ####################

figUH = plt.figure(figsize=(10, 4.8), dpi=dpi)
axUH = figUH.add_subplot(121)
axUHgrad = figUH.add_subplot(122, sharex=axUH)

# (a) Plasma and upper-hybrid frequency profiles
axUH.plot(h, nups, "k", label=r"$\nu_p$")
if show_dipole:
    axUH.fill_between(h, nuUHs1_l1, nuUHs1_l2,
                      label=r"$\nu_{\rm UH}$: Dipole", **DIP)
if show_multipole:
    axUH.fill_between(h, nuUHs2_l1, nuUHs2_l2,
                      label=r"$\nu_{\rm UH}$: Multipole", **MUL)
axUH.fill_between(
    h, obs_low, obs_high,
    color="r", alpha=0.25, hatch="/",
    label=r"$\nu_{\rm obs}$"
)

if show_obs_half_UH:
    axUH.fill_between(
        h, obs_low / 2.0, obs_high / 2.0,
        color="olive", alpha=0.25, hatch="\\",
        label=r"$\nu_{\rm obs}/2$"
    )

ymax_UH_candidates = [np.nanmax(nups), obs_high]
if show_dipole:
    ymax_UH_candidates.append(np.nanmax(nuUHs1_l2))
if show_multipole:
    ymax_UH_candidates.append(np.nanmax(nuUHs2_l2))
ymax_UH = np.nanmax(ymax_UH_candidates)
apply_frequency_scale(axUH, ymax_UH)

axUH.set_ylabel(r"$\nu$ (MHz)", fontsize=16)
axUH.legend(fontsize=11, ncol=2)
axUH.set_title(
    r"(a) Plasma, upper-hybrid and observing $\nu(h)$",
    fontsize=14,
)

# (b) Plasma- and upper-hybrid-frequency gradients
axUHgrad.plot(h, dnup_dh, "k", label=r"$\nabla_h\nu_p$")

if show_dipole:
    axUHgrad.fill_between(
        h, np.minimum(dnuUHs1_l1, dnuUHs1_l2), np.maximum(dnuUHs1_l1, dnuUHs1_l2),
        label=r"$\nabla_h\nu_{\rm UH}$: Dipole", **DIP
    )
if show_multipole:
    axUHgrad.fill_between(
        h, np.minimum(dnuUHs2_l1, dnuUHs2_l2), np.maximum(dnuUHs2_l1, dnuUHs2_l2),
        label=r"$\nabla_h\nu_{\rm UH}$: Multipole", **MUL
    )

axUHgrad.set_yscale("symlog", linthresh=0.01)
axUHgrad.set_ylabel(r"$\nabla_h\nu$ (MHz/Mm)", fontsize=16)
axUHgrad.legend(fontsize=11)
axUHgrad.set_title("(b) Frequency gradients", fontsize=14)

for panel in (axUH, axUHgrad):
    apply_height_axis(panel, height_ticks, xlabel=True)
    panel.tick_params(
        axis="y", which="both", right=True, direction="in", labelright=False
    )

add_plasma_frequency_top_axis(
    axUHgrad, tick_h, tick_nup, show_label=True
)

figUH.suptitle(
    f"{star_name}: upper-hybrid diagnostics for ECMI-induced plasma emission\n"
    f"T = {T_MK:g} MK; surface |B| = {B_low:g}–{B_high:g} G; "
    + model_title_tag() + "; "
    + rf"coronal base $n_e={n0_ss+n0_pp:.2e}$ cm$^{{-3}}$",
    fontsize=12,
)

figUH.tight_layout()
out2 = os.path.join(
    basedir, star_name.replace(" ", "") + f"_UH_profiles_{B_model}.png"
)
figUH.savefig(out2, dpi=dpi)
plt.close(figUH)

print(f"B model: {B_model}")
print(f"Saved: {out1}")
print(f"Saved: {out2}")