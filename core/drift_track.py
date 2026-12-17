"""Frequency-time tracks of a progenitor moving along a path, the observed power-law burst drift, and fits.

The same machinery serves the 1D and 3D models: a path is a strand coordinate s [Mm] in the
direction of motion with the emitted frequency nu(s) and speed v(s) along it, and
	t(s) = t_start + integral ds / v(s).
1D: s = R* |dh| / cos(theta) (theta: angle between the strand and the radial direction).
3D: s is the arc length along the loop strand itself.

Observed burst drift: t(nu) = C + A (nu/nu_ref)^beta with t(nu_start)=t_start and t(nu_end)=t_end.
Timing uncertainty sigma(nu) = half-width of the beta +/- beta_err band, floored at sigma_floor.

Importable: grid, obs_from_settings, observed_t, observed_sigma, fit_powerlaw, path_track, fit_path_grid, split_fits,
mode_columns, wide_names, FIT_KEYS.
"""
import os
import numpy as np
import pandas as pd
from scipy.optimize import minimize_scalar
from stellar_atmos import mode_speed,emitted_frequency,mu0,mp,nu_p,nu_B

def grid(spec,log=False):
	"""Scan values from a setting: scalar -> [v]; list -> as given; tuple (lo,hi,n) -> n values (geometric if log)."""
	if isinstance(spec,tuple):
		lo,hi,n=spec;return np.geomspace(lo,hi,int(n)) if log else np.linspace(lo,hi,int(n))
	return np.atleast_1d(np.asarray(spec,dtype=object if any(v is None for v in np.atleast_1d(spec)) else float))

def obs_from_settings(P):
	"""Observed burst-drift dict from launcher settings obs_nu_start, obs_nu_end, obs_t_start, obs_t_end, beta_obs, beta_err, nu_ref, sigma_floor_s."""
	return dict(nu_start=P['obs_nu_start'],nu_end=P['obs_nu_end'],t_start=P['obs_t_start'],t_end=P['obs_t_end'],
		beta=P['beta_obs'],beta_err=P['beta_err'],nu_ref=P['nu_ref'],sigma_floor=P['sigma_floor_s'])

def observed_t(nu,obs,beta=None):
	"""Observed burst drift time [s] at nu [MHz]. obs: dict nu_start,nu_end,t_start,t_end,beta,nu_ref. beta overrides obs['beta']."""
	b=obs['beta'] if beta is None else beta
	x0,x1=(obs['nu_start']/obs['nu_ref'])**obs['beta'],(obs['nu_end']/obs['nu_ref'])**obs['beta']
	A=(obs['t_end']-obs['t_start'])/(x1-x0);C=obs['t_start']-A*x0
	return C+A*(np.asarray(nu,dtype=float)/obs['nu_ref'])**b

def observed_sigma(nu,obs):
	"""Timing uncertainty [s]: half-width of the beta +/- beta_err band, floored at obs['sigma_floor']."""
	band=np.abs(observed_t(nu,obs,obs['beta']+obs['beta_err'])-observed_t(nu,obs,obs['beta']-obs['beta_err']))/2
	return np.maximum(band,obs['sigma_floor'])

def fit_powerlaw(freq,time,nu_ref):
	"""Fit t = C + A (nu/nu_ref)^beta (beta in [-8,1], C and A linear). Returns (beta, C, A), NaNs if it fails."""
	ff,tt=np.asarray(freq,float),np.asarray(time,float);g=np.isfinite(ff)&np.isfinite(tt);ff,tt=ff[g],tt[g]
	if len(ff)<8 or np.ptp(ff)<=0:return np.nan,np.nan,np.nan
	def solve(beta):
		X=np.column_stack((np.ones_like(ff),(ff/nu_ref)**beta));c,*_=np.linalg.lstsq(X,tt,rcond=None)
		return float(np.sum((tt-X@c)**2)),float(c[0]),float(c[1])
	try:
		o=minimize_scalar(lambda b:solve(b)[0],bounds=(-8.0,1.0),method='bounded',options={'xatol':1e-5,'maxiter':200})
		_,C,A=solve(o.x);return float(o.x),C,A
	except Exception:return np.nan,np.nan,np.nan

def _crossing(nu,target,i0=0):
	"""First segment j>=i0 with nu[j]..nu[j+1] spanning target; returns (j, frac) or None."""
	d=nu-target;j=np.flatnonzero((d[i0:-1]*d[i0+1:]<=0)&(nu[i0+1:]!=nu[i0:-1]))
	if not len(j):return None
	j=int(j[0])+i0;return j,float(np.clip((target-nu[j])/(nu[j+1]-nu[j]),0,1))

def path_track(s,nu,v,nu_start,nu_end=None,t_start=0.0,nu_ref=812.0,extra=None):
	"""Track of a progenitor along a path, from where nu crosses nu_start to where it crosses nu_end.
	s [Mm] increasing in the direction of motion; nu [MHz] and v [Mm/s] on s; extra: dict of other arrays on s
	(e.g. h, ne, B) carried into the track. nu_end None: run to the end of the path.
	Returns dict s, nu, v, t, extra arrays, duration, mean_drift [MHz/s], beta, beta_C, beta_A, nu_ref; None if nu_start
	(or nu_end) is not crossed or the speed is not positive."""
	s,nu,v=[np.asarray(a,float) for a in (s,nu,v)];X=dict(s=s,nu=nu,v=v,**{k:np.asarray(a,float) for k,a in (extra or {}).items()})
	c0=_crossing(nu,nu_start)
	if c0 is None:return None
	j0,f0=c0
	c1=_crossing(nu,nu_end,j0+1 if f0==1 else j0) if nu_end is not None else (len(s)-2,1.0)
	if c1 is None:return None
	j1,f1=c1
	if (j1,f1)<=(j0,f0):return None
	lerp=lambda a,j,f:a[j]+f*(a[j+1]-a[j])
	T={k:np.concatenate(([lerp(a,j0,f0)],a[j0+1:j1+1],[lerp(a,j1,f1)])) for k,a in X.items()}
	T['nu'][0]=nu_start
	if nu_end is not None:T['nu'][-1]=nu_end
	if np.any(~np.isfinite(T['v']))or np.any(T['v']<=0):return None
	T['t']=t_start+np.concatenate(([0.0],np.cumsum(np.diff(T['s'])/(0.5*(T['v'][1:]+T['v'][:-1])))))
	T['s']=T['s']-T['s'][0]
	T['duration']=float(T['t'][-1]-T['t'][0]);T['mean_drift']=float((T['nu'][-1]-T['nu'][0])/T['duration'])
	T['beta'],T['beta_C'],T['beta_A']=fit_powerlaw(T['nu'],T['t'],nu_ref);T['nu_ref']=nu_ref
	return T

def fit_path_grid(s,ne,B1,T_MK,B0s,modes,obs,nu_grid,relation='nup',harmonic=1.0,score='chi2',drift_tol=0.25,speed_kw=None):
	"""Fit the observed burst drift with progenitors moving along one path, scanning B0 for every MHD mode.
	s [Mm] in the direction of motion; ne [cm^-3] and B1 (|B| for B0=1, any normalisation) on s;
	T_MK: temperature [MK], a scalar (isothermal) or an array on s (T(h) profile);
	B0s: B0 grid [G]; modes: names from stellar_atmos.MODES ('constant' fits the best constant speed).
	obs: observed burst-drift dict (observed_t); nu_grid: frequencies from nu_start to nu_end.
	score: 'chi2' = mean ((t_model-t_obs)/sigma)^2 over nu_grid;
	       'drift_beta' = sqrt(((drift-drift_obs)/drift_tol)^2+((beta-beta_obs)/beta_err)^2).
	speed_kw: mu, mu_e, rho_ratio, B_ratio, eta for stellar_atmos.mode_speed.
	Returns None if nu_grid is not covered (for any B0), else dict with path info and, per mode,
	score, chi2, B0, B0_ok (B0 range with score<=1), edge (best B0 on the grid edge), v_med, t (on nu_grid), and on the
	emitting segment at the best B0: B_emit (min, median, max |B| [G]), VA_med [Mm/s], nupnuB (min, median, max nu_p/nu_B)
	('constant' with 'nup': B does not enter, so B0, B0_ok, edge and these are NaN);
	for relation 'nup' also v_req (speed the observed burst drift needs) and the fast-mode shock limits B0_crit (v_fast =
	sqrt(v_A^2+c_s^2)) and B0_crit_par (v_fast = max(v_A, c_s)); T on nu_grid."""
	kw=dict(mu=0.60,mu_e=1.18);kw.update(speed_kw or {})
	t_obs=observed_t(nu_grid,obs);sig=observed_sigma(nu_grid,obs)
	d_obs=(obs['nu_end']-obs['nu_start'])/(obs['t_end']-obs['t_start'])
	Tarr=np.ndim(T_MK)>0
	def on_grid(nu):  # s, ne, B1, T at nu_grid; None if nu along the path does not cover it monotonically
		lo,hi=min(nu_grid[0],nu_grid[-1]),max(nu_grid[0],nu_grid[-1])
		i0=_crossing(nu,nu_grid[0]);i1=_crossing(nu,nu_grid[-1])
		if i0 is None or i1 is None:return None
		a,b=i0[0],i1[0]+2;seg=nu[a:b]
		if b-a<2 or not(np.all(np.diff(seg)>0)or np.all(np.diff(seg)<0)):return None
		o=np.argsort(seg);g=lambda y:np.interp(nu_grid,seg[o],y[a:b][o])
		return g(s),g(ne),g(B1),(g(np.asarray(T_MK,float)) if Tarr else T_MK)
	def chi(tm):return np.mean(((tm-t_obs)/sig)**2,axis=-1)
	def db(tm,nug):
		b=fit_powerlaw(nug,tm,obs['nu_ref'])[0];d=(nug[-1]-nug[0])/(tm[-1]-tm[0])
		return float(np.hypot((d-d_obs)/drift_tol,(b-obs['beta'])/obs['beta_err'])) if np.isfinite(b) else np.inf
	out={}
	if relation=='nup':
		G=on_grid(emitted_frequency(ne,0,'nup',harmonic))
		if G is None:return None
		Sg=np.tile(G[0],(len(B0s),1));NEg=np.tile(G[1],(len(B0s),1));B1g=G[2];Tg=G[3]
	else:
		rows=[on_grid(emitted_frequency(ne,B0*B1,relation,harmonic)) for B0 in B0s]
		if any(r is None for r in rows):return None
		Sg=np.array([r[0] for r in rows]);NEg=np.array([r[1] for r in rows]);B1g=np.array([r[2] for r in rows]);Tg=np.array([r[3] for r in rows])
	Bg=B0s[:,None]*B1g;TG=np.broadcast_to(np.asarray(Tg,float),Bg.shape)
	dS=Sg-Sg[:,:1]
	out['path_Mm']=float(np.median(dS[:,-1]))
	for m in modes:
		if m=='constant':
			w=1/sig**2;k=np.sum(w*dS*(t_obs-t_obs[0]),axis=1)/np.sum(w*dS**2,axis=1)  # 1/v per B0
			if score=='drift_beta':k=(obs['t_end']-obs['t_start'])/dS[:,-1]
			tm=t_obs[0]+k[:,None]*dS
		else:
			v=mode_speed(m,Bg,NEg,TG,**kw);vm=0.5*(v[:,1:]+v[:,:-1])
			tm=t_obs[0]+np.concatenate([np.zeros((len(B0s),1)),np.cumsum(np.diff(Sg,axis=1)/vm,axis=1)],axis=1)
		c2=chi(tm);sc=c2 if score=='chi2' else np.array([db(t,nu_grid) for t in tm])
		j=int(np.argmin(sc));ok=B0s[sc<=1];Bj=np.abs(Bg[j]);r=nu_p(NEg[j])/np.where(Bj>0,nu_B(Bj),np.nan)
		out[m]=dict(score=float(sc[j]),chi2=float(c2[j]),B0=float(B0s[j]),t=tm[j],edge=bool(m!='constant' and len(B0s)>1 and j in (0,len(B0s)-1)),
			B0_ok=(float(ok.min()),float(ok.max())) if len(ok) else (np.nan,np.nan),
			v_med=float(np.median(dS[j,-1]/(tm[j,-1]-tm[j,0]) if m=='constant' else mode_speed(m,Bg[j],NEg[j],TG[j],**kw))),
			B_emit=(float(Bj.min()),float(np.median(Bj)),float(Bj.max())),VA_med=float(np.median(mode_speed('alfven',Bg[j],NEg[j],TG[j],**kw))),
			nupnuB=(float(np.nanmin(r)),float(np.nanmedian(r)),float(np.nanmax(r))))
		if m=='constant' and relation=='nup':out[m].update(B0=np.nan,B0_ok=(np.nan,np.nan),edge=np.nan,B_emit=(np.nan,)*3,VA_med=np.nan,nupnuB=(np.nan,)*3)
	out['nu']=nu_grid;out['t_obs']=t_obs;out['sigma']=sig;out['s']=Sg[0];out['ne']=NEg[0];out['B1']=B1g if B1g.ndim==1 else B1g[0];out['T']=TG[0]
	if relation=='nup':  # speed needed by the observed burst drift and the fast-mode shock limit
		v_req=np.gradient(G[0],t_obs);cs=mode_speed('fast',0*G[1],G[1],G[3],**kw)
		out['v_req']=v_req
		k=1e6*np.sqrt(mu0*kw['mu_e']*mp*G[1]*1e6)*1e4/G[2]  # B0 per unit v_A [G s/Mm]
		out['B0_crit']=float(np.min(np.sqrt(v_req**2-cs**2)*k)) if np.all(v_req>cs) else 0.0  # M_f >= 1 with v_fast = sqrt(v_A^2+c_s^2)
		out['B0_crit_par']=float(np.min(v_req*k)) if np.all(v_req>=cs) else 0.0  # M_f >= 1 with v_fast = max(v_A, c_s)
	return out

FIT_KEYS=['score','chi2','B0','B0_lo','B0_hi','vmed','B0_at_edge','B_emit_min','B_emit_med','B_emit_max','VA_emit_med','nup_nuB_min','nup_nuB_med','nup_nuB_max']

def mode_columns(q,m):
	"""Per-mode fit result q (fit_path_grid output[m]) -> dict of the internal columns <m>_<key> (keys FIT_KEYS)."""
	return {m+'_'+k:v for k,v in zip(FIT_KEYS,[q['score'],q['chi2'],q['B0'],*q['B0_ok'],q['v_med'],q['edge'],*q['B_emit'],q['VA_med'],*q['nupnuB']])}

def wide_names(d,modes):
	"""Rename the internal per-mode columns <m>_<key> of a DataFrame or dict to the saved names <m>-mode_<key>."""
	R={m+'_'+k:m+'-mode_'+k for m in modes for k in FIT_KEYS}
	return d.rename(columns=R) if isinstance(d,pd.DataFrame) else {R.get(k,k):v for k,v in d.items()}

def split_fits(df,modes,outdir,frac=0.1):
	"""Search table df (one row per grid point, per-mode columns <mode>_score, ...) -> long table, one row per grid point
	x mode, ranked by score (best first). The best frac of the rows that cover the band go to outdir/relevant_fits.csv, the
	rest (also the rows that do not cover the band) to outdir/irrelevant_fits.csv. Returns the long table; its columns
	'row' (index in df) and 'relevant' are not saved."""
	K=FIT_KEYS;base=df.drop(columns=[m+'_'+k for m in modes for k in K],errors='ignore')
	L=pd.concat([pd.DataFrame({'progen_mode':m,**{k:df.get(m+'_'+k) for k in K}},index=df.index).join(base).assign(row=df.index) for m in modes],ignore_index=True)
	L=L.sort_values('score',na_position='last',kind='stable').reset_index(drop=True);n=int(np.ceil(frac*L.score.notna().sum()));L['relevant']=L.index<n
	L.iloc[:n].drop(columns=['row','relevant']).to_csv(os.path.join(outdir,'relevant_fits.csv'),index=False)
	L.iloc[n:].drop(columns=['row','relevant']).to_csv(os.path.join(outdir,'irrelevant_fits.csv'),index=False)
	print('relevant_fits.csv: best %d of %d band-covering fits (x modes); irrelevant_fits.csv: %d'%(n,L.score.notna().sum(),len(L)-n))
	return L
