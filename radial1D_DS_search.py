"""1D radial dynamic-spectrum search: best corona + radial B(h) + strand tilt for an observed drifting ridge.

For every radial field model ('open','dipole','powerlaw','open_closed','multipole','user') and its shape (L_B, alpha,
K1/K2), corona (T, n0, AR fraction), harmonic and strand tilt cos(theta)
(dh = ds cos(theta)), the progenitor track is fitted to the observed ridge t = C + A (nu/nu_ref)^beta between
(obs_nu_start, obs_t_start) and (obs_nu_end, obs_t_end), scanning B0 for each progenitor mode (constant: best speed).
Scores: 'drift_beta' (mean drift + power-law index, as stellar_MHD_par_search.py, Nov 8 2026) or 'chi2' (whole ridge).

Saves in basedir/outdir: all_fits.csv (every combination; per-mode score, chi2, best B0, B0 range with score<=1),
best_per_mode.csv, best_per_cos_theta.csv, best_score_vs_cos_theta.png, and for the plotted models
<pick>_DS.png, _profiles.png, _speeds_mach.png ('nup'), _radial.png, _radial_UH.png, _model.json.
Settings: a parameter file (param_file below); defaults and guide in inputs/radial1D_DS_search_inputs.py.
Requires numpy, scipy, pandas, matplotlib. Importable: run_search(P), plot_pick(P,row,tag).
"""
import sys,os,json,itertools
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)
import numpy as np
import pandas as pd
from load_params import load_params
from stellar_atmos import ne_profile,emitted_frequency,mode_speed,B_radial_1D,B_label,temperature,T_setup,T_label
from drift_track import grid,obs_from_settings,fit_path_grid,path_track
from ds_plots import plot_track_DS,plot_key,plot_speeds_mach,plot_path_profiles,plot_radial_diagnostics
from radial1D_DS_model import radial_path
import matplotlib.pyplot as plt
from plot_style import fonts,finish

#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/radial1D_DS_search_inputs.py, holds every setting and the parameter guide.
#     Copy it for other setups; settings a copy leaves out keep the values in inputs/.
#     An unknown name stops the run. A path on the command line replaces it:
#     python radial1D_DS_search.py my_settings.py
param_file='inputs/radial1D_DS_search_inputs.py'
#############################################################################

def _ctx(P):
	obs=obs_from_settings(P)
	return dict(star=dict(Mstar=P['Mstar'],Rstar=P['Rstar'],mu=P['mu']),skw=dict(mu=P['mu'],mu_e=P['mu_e'],rho_ratio=P['rho_ratio'],B_ratio=P['B_ratio'],eta=P['eta']),
		obs=obs,nu=np.linspace(obs['nu_start'],obs['nu_end'],int(P['n_nu'])),Rmm=P['Rstar']*695.7,B0s=grid(P['B0_grid'],log=True))

def field_specs(P):
	"""(B_model, L_B, alpha, open_closed_ratio) to scan; a shape parameter a model does not use is None."""
	out=[]
	for bm in P['B_models']:
		if bm in('user','open'):out.append((bm,None,None,None));continue
		al=grid(P['alpha_grid']) if bm in('powerlaw','open_closed') else [None];rr=grid(P['open_closed_ratio_grid']) if bm=='open_closed' else [None]
		out+=[(bm,LB,a,r) for LB in grid(P['L_B_grid']) for a in al for r in rr]
	return out

def field_for_fit(spec,h,B0s,P):
	"""(B1, B0 grid) for fit_path_grid: B1 = |B| for B0=1; for 'user' B_user(h) with the one B0 = 1."""
	if spec[0]=='user':return B_radial_1D('user',h,None,None,B_func=P['B_user']),np.array([1.0])
	return B_radial_1D(spec[0],h,1.0,spec[1],spec[2],spec[3],P['multipole_coeff']),B0s

def run_search(P):
	"""Full grid search. Returns the DataFrame of all fits (also saved as all_fits.csv)."""
	C=_ctx(P);rows=[];Tf=T_setup(P)
	combos=list(itertools.product(field_specs(P),grid(P['T_grid']) if Tf is None else ['user'],grid(P['n0_grid'],log=True),grid(P['ppf_grid']),grid(P['harmonics']),grid(P['cos_theta_grid'])))
	print('%d combinations x %d B0 values, modes %s'%(len(combos),len(C['B0s']),P['modes']))
	for spec,T,n0,ppf,harm,cth in combos:
		h,s=radial_path(P['h_min'],P['h_max'],P['dh'],cth,P['direction'],C['Rmm'])
		Th=T if Tf is None else temperature(h,T_func=Tf)
		ne=ne_profile(h,T,n0,ppf,**C['star'],T_func=Tf);B1,B0s=field_for_fit(spec,h,C['B0s'],P)
		f=fit_path_grid(s,ne,B1,Th,B0s,P['modes'],C['obs'],C['nu'],P['relation'],harm,P['score'],P['drift_tol'],C['skw'])
		r=dict(B_model=spec[0],L_B=spec[1],alpha=spec[2],open_closed_ratio=spec[3],T_MK=T,n0=n0,ppf=ppf,harm=harm,cos_theta=cth,theta_deg=float(np.degrees(np.arccos(cth))),covers_band=f is not None)
		if f is not None:
			r.update(path_Mm=f['path_Mm'],h_start=float(np.interp(f['s'][0],s,h)),h_end=float(np.interp(f['s'][-1],s,h)))
			if 'v_req' in f:r.update(vreq_med=np.median(f['v_req']),B0_crit_shock=f['B0_crit'],B0_crit_shock_par=f['B0_crit_par'])
			for m in P['modes']:
				q=f[m];r.update({m+'_score':q['score'],m+'_chi2':q['chi2'],m+'_B0':q['B0'],m+'_B0_lo':q['B0_ok'][0],m+'_B0_hi':q['B0_ok'][1],m+'_vmed':q['v_med'],m+'_B0_at_edge':q['edge']})
		rows.append(r)
	df=pd.DataFrame(rows)
	if P['best_mode']+'_score' in df:df=df.sort_values(P['best_mode']+'_score',na_position='last').reset_index(drop=True)
	df.to_csv(os.path.join(P['outdir'],'all_fits.csv'),index=False);return df

@fonts
def _plot_score(bc,m,P):
	"""Best score of mode m versus cos(theta); saves best_score_vs_cos_theta.png in P['outdir']."""
	fig,ax=plt.subplots(figsize=(7.5,4.8));ax.plot(bc.cos_theta,bc[m+'_score'],'o-');ax.set_xlabel(r'$\cos\theta$');ax.set_ylabel('best %s score (%s)'%(m,P['score']))
	ax.set_yscale('log');ax.grid(alpha=0.25);ax.set_title('Best score versus strand tilt');finish(fig);fig.savefig(os.path.join(P['outdir'],'best_score_vs_cos_theta.png'),dpi=120);plt.close(fig)

def plot_pick(P,row,tag,title_prefix=''):
	"""Recompute one model on the full height grid, plot it and save its JSON. Returns the summary dict."""
	C=_ctx(P);m=P['best_mode'];T=row['T_MK'];h,s=radial_path(P['h_min'],P['h_max'],P['dh'],row['cos_theta'],P['direction'],C['Rmm'])
	Tf=T_setup(P);Th=temperature(h,T if Tf is None else None,Tf)
	spec=(row['B_model'],row['L_B'],row['alpha'],row['open_closed_ratio']);ne=ne_profile(h,T,row['n0'],row['ppf'],**C['star'],T_func=Tf);B1,B0s=field_for_fit(spec,h,C['B0s'],P)
	f=fit_path_grid(s,ne,B1,Th,B0s,P['modes'],C['obs'],C['nu'],P['relation'],row['harm'],P['score'],P['drift_tol'],C['skw'])
	B0=row[m+'_B0'] if m!='constant' else B0s[0];cv=f['constant']['v_med'] if 'constant' in f else None
	B=B0*B1;user=spec[0]=='user'
	v=mode_speed(m,B,ne,Th,const_v=cv,**C['skw'])
	tr=path_track(s,emitted_frequency(ne,B,P['relation'],row['harm']),v,C['obs']['nu_start'],C['obs']['nu_end'],C['obs']['t_start'],P['nu_ref'],extra=dict(h=h,ne=ne,B=B,T=Th))
	ttl=(title_prefix+f"{P['star_name']}: 1D {B_label(*spec)}, cos$\\theta$={row['cos_theta']:g}; {T_label(T,Th)}, $n_{{e,0}}$={row['n0']:.2e} cm$^{{-3}}$, AR fraction {row['ppf']:g}, "
		f"{row['harm']:g}x{P['relation']}\n{m}"+(f" {cv:.2f} Mm/s" if m=='constant' else '' if user else f" B$_0$={B0:.0f} G")+f", {P['score']}={row[m+'_score']:.3f}")
	o=os.path.join(P['outdir'],tag)
	plot_track_DS([(m,tr)],C['obs'],o+'_DS.png',ttl,P['ridge_fwhm_s'])
	plot_key(dict(h=h,s=s,ne=ne,B=B,T=Th,v=v),tr,C['obs'],o+'_key.png',ttl,row['harm'],P['relation'],C['skw'],m)
	if 'v_req' in f and not user:plot_speeds_mach(f,m if m!='constant' else 'fast',Th,o+'_speeds_mach.png',C['skw'])
	lo,hi=(row[m+'_B0_lo'],row[m+'_B0_hi']) if m!='constant' and not user and np.isfinite(row[m+'_B0_lo']) else (B0,B0)
	if P['extra_plots']:
		plot_path_profiles(tr,Th,o+'_profiles.png',ttl,C['skw'],C['Rmm'])
		plot_radial_diagnostics(h,ne,B1,lo,hi,(tr['h'][0],tr['h'][-1]),C['obs'],o+'_radial.png',o+'_radial_UH.png',ttl,row['B_model'],C['Rmm'],row['harm'])
	S={k:(v.item() if hasattr(v,'item') else v) for k,v in row.items()};S.update(track_beta=tr['beta'],track_mean_drift=tr['mean_drift'],track_duration_s=tr['duration'])
	json.dump(S,open(o+'_model.json','w'),indent=1,default=str);return S

def summarize(df,P):
	"""Best-per-mode and best-per-cos(theta) tables, score-vs-cos(theta) plot; returns {tag: (row, title prefix)} to plot."""
	ok=df[df.covers_band.astype(bool)];m=P['best_mode'];print('combinations: %d, cover band: %d'%(len(df),len(ok)))
	if not len(ok):print('No model crosses the band.');return {}
	bp=pd.DataFrame([dict(ok.loc[ok[x+'_score'].idxmin()],mode=x) for x in P['modes']]);bp.to_csv(os.path.join(P['outdir'],'best_per_mode.csv'),index=False)
	bc=ok.loc[ok.groupby('cos_theta')[m+'_score'].idxmin()].sort_values('cos_theta');bc.to_csv(os.path.join(P['outdir'],'best_per_cos_theta.csv'),index=False)
	cols=[c for c in ['B_model','L_B','alpha','open_closed_ratio','T_MK','n0','ppf','harm','cos_theta',m+'_score',m+'_chi2',m+'_B0',m+'_B0_lo',m+'_B0_hi',m+'_vmed','B0_crit_shock','B0_crit_shock_par'] if c in ok]
	print('Best per mode:');print(bp[['mode']+cols].to_string(index=False));print('Best %s model per cos(theta):'%m);print(bc[cols].to_string(index=False))
	_plot_score(bc,m,P)
	picks={'best_%02d'%(i+1):(r,'Rank %d: '%(i+1)) for i,(_,r) in enumerate(ok.sort_values(m+'_score').head(P['n_best_plots']).iterrows())}
	if P['plot_best_per_cos_theta']:picks.update({'best_costheta_%.2f'%r.cos_theta:(r,'Best for cos theta=%.2f: '%r.cos_theta) for _,r in bc.iterrows()})
	return picks

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	P=load_params(_here/'inputs'/'radial1D_DS_search_inputs.py',_pf);print('Settings:',_pf)
	if str(P['basedir']).startswith('/path/to'):raise ValueError('Set basedir in the parameter file first.')
	cwd=os.getcwd();os.chdir(P['basedir'])
	try:
		os.makedirs(P['outdir'],exist_ok=True);df=run_search(P)
		for tag,(row,pre) in summarize(df,P).items():plot_pick(P,row,tag,pre)
		print('Saved in',os.path.abspath(P['outdir']))
	finally:os.chdir(cwd)
