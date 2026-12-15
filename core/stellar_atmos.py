"""Stellar corona building blocks shared by the 1D and 3D radio drift models.

* Two-component hydrostatic density n_e(h), n0 = TOTAL base density, f_pp = plane-parallel (AR) fraction,
  r = 1+h/R*, A(T) = mu m_p G M*/(k_B T R*):
	isothermal : n_e = f_pp n0 exp[-A(r-1)] + (1-f_pp) n0 exp[-A(1-1/r)]
	T(h)       : hydrostatic equilibrium d ln(n T)/dh = -A(T(h)) g(h)/g(0), so
	             n_e = n0 T(0)/T(h) { f_pp exp[-int_0^h A dh'] + (1-f_pp) exp[-int_0^h A/(1+h')^2 dh'] }
	             (reduces to the isothermal form for constant T).
* Radio frequencies: nu_p = 8.98e-3 sqrt(n_e) MHz, nu_B = 2.799249 B MHz, nu_UH = sqrt(nu_p^2+nu_B^2).
* Progenitor speeds [Mm/s]: constant, alfven, fast, fast_par, tube, kink, sausage (as in stellar_modDS_with_obs.py).
  fast = sqrt(v_A^2 + c_s^2) (fast speed across B); fast_par = max(v_A, c_s) (fast speed along B, for a field-tied source).
* 1D radial |B|(h), r = 1+h, q = 1+h/L_B: 'open' r^-2, 'dipole' q^-3, 'powerlaw' q^-alpha, 'open_closed' K1 r^-2 + K2 q^-alpha,
  'multipole' sum_l c_l q^-(l+2), or 'user' B_user(h).

Importable: T_setup, T_label, hydrostatic_A, temperature, ne_profile, nu_p, nu_B, emitted_frequency, mode_speed, B_radial_1D, B_label, B_MODELS_1D, MODES.
Units: h in R*, n_e in cm^-3, B in G, T in MK, speeds in Mm/s.
"""
import numpy as np

G=6.67430e-11; mp=1.67262192369e-27; kb=1.380649e-23; mu0=4e-7*np.pi
Msun=1.98847e30; Rsun=6.957e8; gyro_MHz_G=2.799249; nup_coeff=8.98e-3; gamma_ad=5.0/3.0
MODES=('constant','alfven','fast','fast_par','tube','kink','sausage')

def hydrostatic_A(T_MK,Mstar=0.86,Rstar=0.96,mu=0.60):
	"""Dimensionless gravity parameter A = mu m_p G M*/(k_B T R*). Mstar [Msun], Rstar [Rsun]."""
	return mu*mp*G*Mstar*Msun/(kb*T_MK*1e6*Rstar*Rsun)

def T_setup(P):
	"""T_func from launcher settings: None for T_profile 'isothermal', the user's T_user(h) for 'user'."""
	if P['T_profile']=='isothermal':return None
	if P['T_profile']=='user':return P['T_user']
	raise ValueError("T_profile must be 'isothermal' or 'user'.")

def T_label(T_MK,T_path=None):
	"""Plot label: 'T=5 MK' (isothermal) or 'T(h): 2-8 MK' over the path."""
	if T_MK!='user':return 'T=%g MK'%T_MK
	return 'T(h): %.3g-%.3g MK'%(np.min(T_path),np.max(T_path))

def temperature(h,T_MK=None,T_func=None):
	"""Coronal temperature [MK] at heights h [R*]: T_func(h) if given (user T(h) profile), else T_MK everywhere."""
	h=np.asarray(h,dtype=float)
	if T_func is None:return np.full(h.shape,float(T_MK))
	T=np.broadcast_to(np.asarray(T_func(h),dtype=float),h.shape).copy()
	if np.any(~np.isfinite(T))or np.any(T<=0):raise ValueError('T_user(h) must return finite T>0 [MK] at every height.')
	return T

def ne_profile(h,T_MK,n0,ppf=0.5,Mstar=0.86,Rstar=0.96,mu=0.60,T_func=None,n_int=20001):
	"""Electron density [cm^-3] at heights h [R*]; n0 = total base density, ppf = plane-parallel fraction.
	T_func None: isothermal at T_MK. T_func(h) -> T [MK]: hydrostatic equilibrium with that profile (module docstring),
	integrated on n_int heights from min(h,0) to max(h)."""
	if not 0<=ppf<=1:raise ValueError('ppf must be in [0,1].')
	h=np.asarray(h,dtype=float);r=1.0+h
	if T_func is None:
		A=hydrostatic_A(T_MK,Mstar,Rstar,mu)
		return ppf*n0*np.exp(-A*(r-1.0))+(1-ppf)*n0*np.exp(-A*(1.0-1.0/r))
	hg=np.linspace(min(h.min(),0.0),max(h.max(),0.0)+1e-9,int(n_int));Ag=hydrostatic_A(temperature(hg,T_func=T_func),Mstar,Rstar,mu)
	cum=lambda y:np.concatenate([[0],np.cumsum(0.5*(y[1:]+y[:-1])*np.diff(hg))])
	Ipp,Isp=cum(Ag),cum(Ag/(1+hg)**2);Ipp-=np.interp(0,hg,Ipp);Isp-=np.interp(0,hg,Isp)  # integrals from h=0
	T0=temperature(0.0,T_func=T_func);Th=temperature(h,T_func=T_func)
	return n0*T0/Th*(ppf*np.exp(-np.interp(h,hg,Ipp))+(1-ppf)*np.exp(-np.interp(h,hg,Isp)))

def nu_p(ne):return nup_coeff*np.sqrt(np.asarray(ne,dtype=float))
def nu_B(B):return gyro_MHz_G*np.abs(np.asarray(B,dtype=float))

def emitted_frequency(ne,B,relation='nup',harmonic=1.0):
	"""Observed frequency [MHz] = harmonic x (nu_p | nu_B | nu_UH)."""
	if relation=='nup':return harmonic*nu_p(ne)
	if relation=='nuB':return harmonic*nu_B(B)
	if relation=='nuUH':return harmonic*np.sqrt(nu_p(ne)**2+nu_B(B)**2)
	raise ValueError("relation must be 'nup', 'nuB' or 'nuUH'.")

def mode_speed(mode,B,ne,T_MK,mu=0.60,mu_e=1.18,const_v=None,rho_ratio=0.5,B_ratio=1.0,eta=0.5):
	"""Progenitor speed along the strand [Mm/s]; B [G], ne [cm^-3], T_MK [MK] (scalar or T(h) array) broadcast.
	const_v: speed for mode 'constant'. rho_ratio=rho_e/rho_i, B_ratio=B_e/B_i (kink, sausage); eta: sausage interpolation."""
	ne=np.asarray(ne,dtype=float);B=np.abs(np.asarray(B,dtype=float))
	if mode=='constant':
		if const_v is None or const_v<=0:raise ValueError('constant mode needs const_v>0.')
		return np.full(np.broadcast(B,ne).shape,float(const_v))
	rho=mu_e*mp*ne*1e6
	va=B*1e-4/np.sqrt(mu0*rho)/1e6
	cs=np.sqrt(gamma_ad*kb*np.asarray(T_MK,dtype=float)*1e6/(mu*mp))/1e6
	if mode=='alfven':return va
	if mode=='fast':return np.sqrt(va**2+cs**2)
	if mode=='fast_par':return np.maximum(va,cs)
	if mode=='tube':return va*cs/np.sqrt(va**2+cs**2)
	vae=va*B_ratio/np.sqrt(rho_ratio)
	if mode=='kink':return np.sqrt((va**2+rho_ratio*vae**2)/(1+rho_ratio))
	if mode=='sausage':return va+eta*(vae-va)
	raise ValueError('mode must be one of '+', '.join(MODES))

B_MODELS_1D=('open','dipole','powerlaw','open_closed','multipole','user')

def B_label(model,L_B=None,alpha=None,oc_ratio=None):
	"""Short text for a 1D field model and its shape parameters (no B0), e.g. 'powerlaw (L_B=0.35, alpha=2.5)'."""
	if model=='user':return 'user B(h)'
	if model=='open':return 'open (r^-2)'
	x='L_B=%g'%L_B+(', alpha=%g'%alpha if model in('powerlaw','open_closed') else '')+(', K1/K2=%g'%oc_ratio if model=='open_closed' else '')
	return '%s (%s)'%(model,x)

def B_radial_1D(model,h,B0,L_B,alpha=3.0,oc_ratio=1.0,coeff={1:0.72,2:0.21,3:0.07},B_func=None):
	"""|B|(h) [G] for the 1D radial models, h [R*], r = 1+h, q = 1+h/L_B:
	'open' B0 r^-2 (radial open field, i.e. L_B = 1; L_B ignored); 'dipole' B0 q^-3; 'powerlaw' B0 q^-alpha (alpha>0, e.g. 2 for an open-like q^-2);
	'multipole' B0 sum_l c_l q^-(l+2); 'open_closed' K1 r^-2 + K2 q^-alpha (alpha>2) with K1+K2 = B0 (total at h=0)
	and K1/K2 = oc_ratio; 'user' B_func(h) [G] as written by the user (B0, L_B, alpha ignored).
	All but 'user' are B0 x a fixed shape."""
	h=np.asarray(h,dtype=float)
	if model=='user':
		B=np.broadcast_to(np.asarray(B_func(h),dtype=float),h.shape).copy()
		if np.any(~np.isfinite(B))or np.any(B<=0):raise ValueError('B_user(h) must return finite |B|>0 [G] at every height.')
		return B
	if model=='open':return B0*(1.0+h)**-2
	q=1.0+h/L_B
	if model=='powerlaw'and not alpha>0:raise ValueError("alpha must be > 0 for 'powerlaw'.")
	if model=='open_closed'and not alpha>2:raise ValueError("alpha must be > 2 for 'open_closed' (closed part steeper than the open r^-2).")
	if model=='dipole':return B0*q**-3
	if model=='powerlaw':return B0*q**-alpha
	if model=='multipole':return B0*sum(c*q**-(l+2) for l,c in coeff.items())
	if model=='open_closed':
		if not oc_ratio>=0:raise ValueError('open_closed_ratio (K1/K2) must be >= 0.')
		return B0*(oc_ratio*(1.0+h)**-2+q**-alpha)/(1.0+oc_ratio)
	raise ValueError('1D field model must be one of '+', '.join(B_MODELS_1D))
