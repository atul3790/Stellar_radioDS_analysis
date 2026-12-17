"""1D radial dynamic-spectrum search: best corona + radial B(h) + strand tilt for an observed burst drift.

For every radial field model ('open','dipole','powerlaw','open_closed','multipole','user') and its shape (L_B, alpha,
K1/K2), corona (T, n0, AR fraction), harmonic and strand tilt cos(theta)
(dh = ds cos(theta)), the progenitor track is fitted to the observed burst drift t = C + A (nu/nu_ref)^beta between
(obs_nu_start, obs_t_start) and (obs_nu_end, obs_t_end), scanning B0 for each progenitor mode (constant: best speed).
Scores: 'drift_beta' (mean drift + power-law index, as stellar_MHD_par_search.py, Nov 8 2026) or 'chi2' (whole burst drift).

Several B_models: each is searched in turn into basedir/outdir/<B_model>/, and outdir gets the combined
relevant_fits.csv (ranked together) and best_per_progen-mode.csv.
Saves in basedir/outdir: relevant_fits.csv (one row per grid point x mode, ranked by score: the best relevant_frac of
the fits that cover the band; score, chi2, best B0, B0 range with score<=1), irrelevant_fits.csv (all the others),
best_per_progen-mode.csv, best_per_cos_theta.csv, best_score_vs_cos_theta.png, and for the plotted models
<pick>_DS.png (best scores of any mode, or of best_mode if set), _key.png, _profiles.png, _speeds_mach.png ('nup'), _radial.png, _radial_UH.png,
_model.json. Columns: progen_mode in the long tables, <mode>-mode_<key> in the wide ones (README, 'Output tables').
Settings: a parameter file (param_file below); defaults and guide in inputs/radial1D_DS_search_inputs.py.
Requires numpy, scipy, pandas, matplotlib. Importable: run_search(P), plot_pick(P,row,tag,mode).
"""
import sys,os,json,itertools
import multiprocessing as mp
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)
import numpy as np
import pandas as pd
from load_params import load_params
from stellar_atmos import ne_profile,emitted_frequency,mode_speed,B_radial_1D,B_label,temperature,T_setup,T_label
from drift_track import grid,obs_from_settings,fit_path_grid,path_track,split_fits,mode_columns,wide_names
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

def _fit1(combo):
	"""One 1D grid point (spec, T, n0, ppf, harm, cos_theta) -> search-table row; settings from _W (set by run_search)."""
	P,C,Tf=_W;spec,T,n0,ppf,harm,cth=combo
	h,s=radial_path(P['h_min'],P['h_max'],P['dh'],cth,P['direction'],C['Rmm'])
	Th=T if Tf is None else temperature(h,T_func=Tf)
	ne=ne_profile(h,T,n0,ppf,**C['star'],T_func=Tf);B1,B0s=field_for_fit(spec,h,C['B0s'],P)
	f=fit_path_grid(s,ne,B1,Th,B0s,P['modes'],C['obs'],C['nu'],P['relation'],harm,P['score'],P['drift_tol'],C['skw'])
	r=dict(B_model=spec[0],L_B=spec[1],alpha=spec[2],open_closed_ratio=spec[3],T_MK=T,n0=n0,ppf=ppf,harm=harm,cos_theta=cth,theta_deg=float(np.degrees(np.arccos(cth))),covers_band=f is not None)
	if f is not None:
		r.update(path_Mm=f['path_Mm'],h_start=float(np.interp(f['s'][0],s,h)),h_end=float(np.interp(f['s'][-1],s,h)))
		if 'v_req' in f:r.update(vreq_med=np.median(f['v_req']),B0_crit_shock=f['B0_crit'],B0_crit_shock_par=f['B0_crit_par'])
		for m in P['modes']:
			r.update(mode_columns(f[m],m))
	return r

def run_search(P):
	"""Full grid search, on n_proc processes. Returns the DataFrame of all fits (one row per grid point)."""
	global _W;C=_ctx(P);Tf=T_setup(P);_W=(P,C,Tf)
	combos=list(itertools.product(field_specs(P),grid(P['T_grid']) if Tf is None else ['user'],grid(P['n0_grid'],log=True),grid(P['ppf_grid']),grid(P['harmonics']),grid(P['cos_theta_grid'])))
	print('%d combinations x %d B0 values, modes %s, %s processes'%(len(combos),len(C['B0s']),P['modes'],P['n_proc'] or 'all'))
	if P['n_proc']==1:rows=list(map(_fit1,combos))
	else:
		with mp.get_context('fork').Pool(P['n_proc']) as pool:rows=pool.map(_fit1,combos,chunksize=max(1,len(combos)//(8*(P['n_proc'] or mp.cpu_count()))))
	return pd.DataFrame(rows)

@fonts
def _plot_score(bc,P):
	"""Best score versus cos(theta) (bc: long-table rows); saves best_score_vs_cos_theta.png in P['outdir']."""
	fig,ax=plt.subplots(figsize=(7.5,4.8));ax.plot(bc.cos_theta,bc.score,'o-');ax.set_xlabel(r'$\cos\theta$');ax.set_ylabel('best %sscore (%s)'%(P['best_mode']+' ' if P['best_mode'] else '',P['score']))
	ax.set_yscale('log');ax.grid(alpha=0.25);ax.set_title('Best score versus strand tilt');finish(fig);fig.savefig(os.path.join(P['outdir'],'best_score_vs_cos_theta.png'),dpi=120);plt.close(fig)

def plot_pick(P,row,tag,m,title_prefix=''):
	"""Recompute one model (grid row, progenitor mode m) on the full height grid, plot it and save its JSON. For 'constant'
	with 'nup' B does not enter the fit: the B-dependent curves are drawn over the explored B0 range. Returns the summary dict."""
	C=_ctx(P);T=row['T_MK'];h,s=radial_path(P['h_min'],P['h_max'],P['dh'],row['cos_theta'],P['direction'],C['Rmm'])
	Tf=T_setup(P);Th=temperature(h,T if Tf is None else None,Tf)
	spec=(row['B_model'],row['L_B'],row['alpha'],row['open_closed_ratio']);ne=ne_profile(h,T,row['n0'],row['ppf'],**C['star'],T_func=Tf);B1,B0s=field_for_fit(spec,h,C['B0s'],P)
	f=fit_path_grid(s,ne,B1,Th,B0s,P['modes'],C['obs'],C['nu'],P['relation'],row['harm'],P['score'],P['drift_tol'],C['skw'])
	user=spec[0]=='user';rng=m=='constant' and P['relation']=='nup' and not user
	B0=1.0 if rng or user else f[m]['B0'];cv=f['constant']['v_med'] if 'constant' in f else None
	B=B0*B1;Br=(B0s.min(),B0s.max()) if rng else None
	v=mode_speed(m,B,ne,Th,const_v=cv,**C['skw'])
	tr=path_track(s,emitted_frequency(ne,B,P['relation'],row['harm']),v,C['obs']['nu_start'],C['obs']['nu_end'],C['obs']['t_start'],P['nu_ref'],extra=dict(h=h,ne=ne,B=B,T=Th))
	ttl=(title_prefix+f"{P['star_name']}: 1D {B_label(*spec)}, cos$\\theta$={row['cos_theta']:g}; {T_label(T,Th)}, $n_{{e,0}}$={row['n0']:.2e} cm$^{{-3}}$, AR fraction {row['ppf']:g}, "
		f"{row['harm']:g}x{P['relation']}\n{m}"+(f" {cv:.2f} Mm/s" if m=='constant' else '')+('' if user else f", B$_0$ not constrained (explored {B0s.min():.0f}-{B0s.max():.0f} G)" if rng else f", B$_0$={B0:.0f} G")+f", {P['score']}={f[m]['score']:.3f}")
	o=os.path.join(P['outdir'],tag)
	plot_track_DS([(m,tr)],C['obs'],o+'_DS.png',ttl,P['ridge_fwhm_s'])
	plot_key(dict(h=h,s=s,ne=ne,B=B,T=Th,v=v),tr,C['obs'],o+'_key.png',ttl,row['harm'],P['relation'],C['skw'],m,B_range=Br)
	if 'v_req' in f and not user:plot_speeds_mach(f,m if m!='constant' else 'fast',Th,o+'_speeds_mach.png',C['skw'],B_range=Br)
	lo,hi=Br if rng else f[m]['B0_ok'] if not user and np.isfinite(f[m]['B0_ok'][0]) else (B0,B0)
	if P['extra_plots']:
		plot_path_profiles(tr,Th,o+'_profiles.png',ttl,C['skw'],C['Rmm'])
		plot_radial_diagnostics(h,ne,B1,lo,hi,(tr['h'][0],tr['h'][-1]),C['obs'],o+'_radial.png',o+'_radial_UH.png',ttl,row['B_model'],C['Rmm'],row['harm'])
	S={k:(v.item() if hasattr(v,'item') else v) for k,v in row.items()};q=f[m]
	S.update(progen_mode=m,score=q['score'],B0=None if rng else B0,B0_explored_G=[float(B0s.min()),float(B0s.max())],B_emit_G=None if rng else list(q['B_emit']),VA_emit_med=None if rng else q['VA_med'],
		nup_nuB_emit=None if rng else list(q['nupnuB']),track_beta=tr['beta'],track_mean_drift=tr['mean_drift'],track_duration_s=tr['duration'])
	S=wide_names(S,P['modes']);json.dump(S,open(o+'_model.json','w'),indent=1,default=str);return S

def summarize(df,L,P):
	"""Best-per-mode and best-per-cos(theta) tables, score-vs-cos(theta) plot (best score of any mode, or of best_mode).
	L: long table from split_fits. Returns {tag: (row, mode, title prefix)} to plot."""
	ok=df[df.covers_band.astype(bool)];print('combinations: %d, cover band: %d'%(len(df),len(ok)))
	if not len(ok):print('No model crosses the band.');return {}
	bp=pd.DataFrame([dict(ok.loc[ok[x+'_score'].idxmin()],progen_mode=x) for x in P['modes']]);wide_names(bp,P['modes']).to_csv(os.path.join(P['outdir'],'best_per_progen-mode.csv'),index=False)
	G=L[L.score.notna()];G=G[G['progen_mode']==P['best_mode']] if P['best_mode'] else G
	bc=G.loc[G.groupby('cos_theta').score.idxmin()].sort_values('cos_theta');bc.drop(columns=['row','relevant']).to_csv(os.path.join(P['outdir'],'best_per_cos_theta.csv'),index=False)
	cols=[c for c in ['progen_mode','B_model','L_B','alpha','open_closed_ratio','T_MK','n0','ppf','harm','cos_theta','score','chi2','B0','B0_lo','B0_hi','vmed','B0_crit_shock','B0_crit_shock_par'] if c in G]
	print('Best per mode:');print(bp[[c for c in ['progen_mode','B_model','L_B','alpha','T_MK','n0','ppf','harm','cos_theta'] if c in bp]+[x+'_score' for x in P['modes']]].to_string(index=False))
	print('Best model per cos(theta):');print(bc[cols].to_string(index=False));_plot_score(bc,P)
	picks={'best_%02d'%(i+1):(df.loc[r.row],r['progen_mode'],'Rank %d: '%(i+1)) for i,(_,r) in enumerate(G.head(P['n_best_plots']).iterrows())}
	if P['plot_best_per_cos_theta']:picks.update({'best_costheta_%.2f'%r.cos_theta:(df.loc[r.row],r['progen_mode'],'Best for cos theta=%.2f: '%r.cos_theta) for _,r in bc.iterrows()})
	return picks

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	P=load_params(_here/'inputs'/'radial1D_DS_search_inputs.py',_pf);print('Settings:',_pf)
	if str(P['basedir']).startswith('/path/to'):raise ValueError('Set basedir in the parameter file first.')
	cwd=os.getcwd();os.chdir(P['basedir'])
	try:
		BM=list(P['B_models'])
		for bm in BM:  # several field models: one subfolder each, plus combined tables in outdir
			Q=dict(P,B_models=[bm],outdir=os.path.join(P['outdir'],bm) if len(BM)>1 else P['outdir']);os.makedirs(Q['outdir'],exist_ok=True)
			print('== B_model',bm);df=run_search(Q);L=split_fits(df,Q['modes'],Q['outdir'],Q['relevant_frac'])
			for tag,(row,m,pre) in summarize(df,L,Q).items():plot_pick(Q,row,tag,m,pre)
		if len(BM)>1:
			for f in ['relevant_fits.csv','best_per_progen-mode.csv']:
				A=[os.path.join(P['outdir'],bm,f) for bm in BM];A=[pd.read_csv(x) for x in A if os.path.exists(x)]
				if not A:continue
				A=pd.concat(A);(A.sort_values('score',kind='stable') if 'score' in A else A).to_csv(os.path.join(P['outdir'],f),index=False)
		print('Saved in',os.path.abspath(P['outdir']))
	finally:os.chdir(cwd)
