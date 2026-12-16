"""3D loop dynamic-spectrum search: best loop + corona + B0 for an observed drifting ridge.

For every loop geometry (footpoint separation, aspect; VCA3 depth and twist) on a 'dipole' or 'VCA3' field, every
footpoint of a 'user' field, or every expansion index q of an 'open' flux tube (core/loop3d.py) and every corona (T, n0, AR fraction, harmonic) the emitting path along the strand is fitted to the
observed ridge t = C + A (nu/nu_ref)^beta between (obs_nu_start, obs_t_start) and (obs_nu_end, obs_t_end), scanning
B0 for each progenitor mode (constant speed: best speed). AR placements (lat, lon, tilt) are scanned for what the
observer receives from the emitting segment: occultation by the star (min_visible_frac) and, as a diagnostic only, the
fractions a beam along or perpendicular to the motion would reach the observer (beam_deg). The drift itself does not
depend on them (spherically symmetric corona).
For relation 'nup' it also gives the speed the observed ridge needs, v_req(nu), and the fast-mode shock limit B0_crit
(M_f = v_req/v_fast > 1 over the band needs B0 < B0_crit; B0_crit_par for v_fast = max(v_A, c_s) along B).

Saves in basedir/outdir: all_fits.csv (every combination), best_per_mode.csv, shock_check.csv (per T), and for the
best model(s): <pick>_DS.png, likely<...>_emiss-reg_3D.png and _emiss-reg_2Dproj.png, _speeds_mach.png ('nup'), _profiles.png, _radial.png, _radial_UH.png,
_Bfield.png (field_lines > 0), _model.json and _arrays.npz. The plotted track is recomputed on the full-resolution path.
Settings: a parameter file (param_file below); defaults and guide in inputs/loop3D_DS_search_inputs.py.
Requires numpy, scipy, pandas, matplotlib. Importable: run_search(P), plot_pick(P,row,tag).
"""
import sys,os,json,itertools,time
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)
import numpy as np
import pandas as pd
from load_params import load_params
from stellar_atmos import ne_profile,emitted_frequency,mode_speed,temperature,T_setup,T_label
from drift_track import grid,obs_from_settings,fit_path_grid,path_track
from loop3d import build_loop,loop_path,observability,plot_loop3d,plot_field_structure
from ds_plots import plot_track_DS,plot_key,plot_speeds_mach,plot_path_profiles,plot_radial_diagnostics
import matplotlib.pyplot as plt

#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/loop3D_DS_search_inputs.py, holds every setting and the parameter guide.
#     Copy it for other setups; settings a copy leaves out keep the values in inputs/.
#     An unknown name stops the run. A path on the command line replaces it:
#     python loop3D_DS_search.py my_settings.py
param_file='inputs/loop3D_DS_search_inputs.py'
#############################################################################

def _ctx(P):
	"""Common objects from settings: star kwargs, speed kwargs, obs dict, nu grid, Rstar [Mm]."""
	obs=obs_from_settings(P)
	return dict(star=dict(Mstar=P['Mstar'],Rstar=P['Rstar'],mu=P['mu']),skw=dict(mu=P['mu'],mu_e=P['mu_e'],rho_ratio=P['rho_ratio'],B_ratio=P['B_ratio'],eta=P['eta']),
		obs=obs,nu=np.linspace(obs['nu_start'],obs['nu_end'],int(P['n_nu'])),Rmm=P['Rstar']*695.7)

def _geoms(P):
	"""Loop geometries: dicts diam, aspect, depth, twist, q (depth/twist None for 'dipole'; one empty geometry for 'user',
	whose loop is traced from the field; one per open_q for 'open')."""
	if P['field_model']=='user':return [dict(diam=np.nan,aspect=np.nan,depth=None,twist=None)]
	if P['field_model']=='open':return [dict(diam=np.nan,aspect=np.nan,depth=None,twist=None,q=float(q)) for q in grid(P['open_q_grid'])]
	G=[]
	for d,a in itertools.product(grid(P['diam_grid']),grid(P['aspect_grid'])):
		if P['field_model']=='dipole':G.append(dict(diam=float(d),aspect=float(a),depth=None,twist=None))
		else:G+=[dict(diam=float(d),aspect=float(a),depth=min(float(f)*d,P['depth_max']),twist=None if t is None else float(t)) for f in grid(P['depth_frac']) for t in grid(P['twist_grid'])]
	return G

def _open_kw(P,q):
	"""build_loop keywords of the open tube (strand: offset from the axis in Mm only, as it must fit every placement)."""
	if P['field_model']=='open' and np.ndim(P['open_strand'])!=0:raise ValueError("search: open_strand must be an offset from the axis [Mm], not a (lat, lon) point.")
	return dict(open_diam_Mm=P['open_diam_Mm'],open_q=np.nan if q is None else q,open_strand=P['open_strand'],Rstar_Mm=P['Rstar']*695.7)

def run_search(P):
	"""Full grid search. Returns the DataFrame of all fits (also saved as all_fits.csv)."""
	C=_ctx(P);B0s=grid(P['B0_grid'],log=True);n0s=grid(P['n0_grid'],log=True)
	places=list(itertools.product(grid(P['lat_grid']),grid(P['lon_grid']),grid(P['tilt_grid']) if P['field_model'] not in('user','open') else [0.0]))
	Tf=T_setup(P)
	atms=list(itertools.product(grid(P['T_grid']) if Tf is None else ['user'],n0s,grid(P['ppf_grid']),grid(P['harmonics'])))
	# spherically symmetric corona: one fit per geometry serves all placements (for 'open' too: the strand's offset
	# toward the observer turns it but keeps |B|(h)); a user field's line changes with the placement, so there every
	# placement is fitted on its own
	jobs=[(g,places) for g in _geoms(P)] if P['field_model']!='user' else [(_geoms(P)[0],[p]) for p in places]
	rows=[];t0=time.time()
	print('%d loop fits x %d coronae (%d placements), %d B0 values, modes %s'%(len(jobs),len(atms),len(places),len(B0s),P['modes']))
	for gi,(g,places) in enumerate(jobs):
		try:loops=[build_loop(P['field_model'],la,lo,ti,g['diam'],g['aspect'],1.0,g['depth'],g['twist'],P['n_loop'],near_leg=P['direction'],view=(P['view_lat_deg'],P['view_lon_deg']),Bfuncs=(P['Br'],P['Bth'],P['Bph']),trace_ds=P['trace_ds'],trace_rmax=P['trace_rmax'],**_open_kw(P,g.get('q'))) for la,lo,ti in places]
		except ValueError as e:print('skip',g,places if P['field_model']=='user' else '',e);continue
		pa=[loop_path(L,P['direction'],C['Rmm']) for L in loops];p0=pa[0];L0=loops[0]
		VL=[observability(p['xyz'],p['tangent'],P['view_lat_deg'],P['view_lon_deg'],P['beam_deg']) for p in pa]
		mis=float(np.median(L0['misalign']))
		base0=dict(field_model=P['field_model'],diam=L0['diam'],aspect=L0['aspect'],depth=L0['depth'],b=L0['b'],closed=L0['closed'],
			open_q=L0['open_q'],twist='' if P['field_model'] in('dipole','user','open') else ('default' if g['twist'] is None else g['twist']),apex_h=float(L0['h'].max()),misalign_med=mis)
		for T,n0,ppf,harm in atms:
			Tp=T if Tf is None else temperature(p0['h'],T_func=Tf)
			ne=ne_profile(p0['h'],T,n0,ppf,**C['star'],T_func=Tf)
			f=fit_path_grid(p0['s'],ne,p0['Bmag'],Tp,B0s,P['modes'],C['obs'],C['nu'],P['relation'],harm,P['score'],P['drift_tol'],C['skw'])
			atm=dict(T_MK=T,n0=n0,ppf=ppf,harm=harm)
			if f is None:
				rows+=[dict(base0,**atm,lat=la,lon=lo,tilt=ti,covers_band=False) for la,lo,ti in places];continue
			sl,sh=f['s'].min(),f['s'].max()
			r=dict(base0,**atm,covers_band=True,path_Mm=f['path_Mm'],h_start=float(np.interp(f['s'][0],p0['s'],p0['h'])),h_end=float(np.interp(f['s'][-1],p0['s'],p0['h'])))
			if 'v_req' in f:r.update(vreq_min=f['v_req'].min(),vreq_med=np.median(f['v_req']),vreq_max=f['v_req'].max(),B0_crit_shock=f['B0_crit'],B0_crit_shock_par=f['B0_crit_par'])
			for m in P['modes']:
				q=f[m];r.update({m+'_score':q['score'],m+'_chi2':q['chi2'],m+'_B0':q['B0'],m+'_B0_lo':q['B0_ok'][0],m+'_B0_hi':q['B0_ok'][1],m+'_vmed':q['v_med'],m+'_B0_at_edge':q['edge']})
			for (la,lo,ti),ob,p,Lp in zip(places,VL,pa,loops):  # emitting range from each placement's own path (apex index may shift by one)
				em=(p['s']>=sl)&(p['s']<=sh);fr=lambda k:float(ob[k][em].mean())
				bf=lambda k:np.nan if ob[k] is None else float((ob[k]&ob['unocculted'])[em].mean())
				rows.append(dict(r,lat=la,lon=lo,tilt=ti,tilt_baseline=Lp['tilt_baseline'],visible_frac=fr('unocculted'),beam_par_frac=bf('par'),beam_perp_frac=bf('perp'),
					los_med_deg=float(np.median(ob['los_deg'][em])),beam_angle_med_deg=float(np.median(ob['beam_angle_deg'][em]))))
		if (gi+1)%max(1,len(jobs)//10)==0:print('  %d/%d loop fits, %.0f s'%(gi+1,len(jobs),time.time()-t0))
	df=pd.DataFrame(rows);df.to_csv(os.path.join(P['outdir'],'all_fits.csv'),index=False)
	return df

def _ok(df,P,misalign=True):
	"""Rows that cover the band, are visible enough (visible_frac: not behind the star) and (VCA3, misalign=True) are field-aligned."""
	m=df.covers_band.astype(bool)&(df.visible_frac.fillna(0)>=P['min_visible_frac'])
	if misalign and P['field_model']=='VCA3':m&=df.misalign_med<=P['max_misalign']
	return df[m]

def plot_pick(P,row,tag):
	"""Recompute one model on the full-resolution path, plot it and save the JSON and arrays. Returns the summary dict."""
	C=_ctx(P);mode=P['best_mode'];B0=float(row[mode+'_B0']) if mode!='constant' else 1.0
	tw=None if row['twist'] in ('default','',None) or (isinstance(row['twist'],float) and np.isnan(row['twist'])) else float(row['twist'])
	L=build_loop(P['field_model'],row['lat'],row['lon'],row['tilt'],row['diam'],row['aspect'],B0,None if P['field_model']=='dipole' else row['depth'],tw,P['n_loop'],near_leg=P['direction'],view=(P['view_lat_deg'],P['view_lon_deg']),Bfuncs=(P['Br'],P['Bth'],P['Bph']),trace_ds=P['trace_ds'],trace_rmax=P['trace_rmax'],**_open_kw(P,row.get('open_q')))
	pa=loop_path(L,P['direction'],C['Rmm']);T=row['T_MK'];Tf=T_setup(P);Tp=temperature(pa['h'],T if Tf is None else None,Tf)
	ne=ne_profile(pa['h'],T,row['n0'],row['ppf'],**C['star'],T_func=Tf);nu=emitted_frequency(ne,pa['Bmag'],P['relation'],row['harm'])
	f=fit_path_grid(pa['s'],ne,pa['Bmag']/B0,Tp,grid(P['B0_grid'],log=True),P['modes'],C['obs'],C['nu'],P['relation'],row['harm'],P['score'],P['drift_tol'],C['skw'])
	cv=f['constant']['v_med'] if 'constant' in f else None
	v=mode_speed(mode,pa['Bmag'],ne,Tp,const_v=cv,**C['skw'])
	tr=path_track(pa['s'],nu,v,C['obs']['nu_start'],C['obs']['nu_end'],C['obs']['t_start'],P['nu_ref'],extra=dict(h=pa['h'],ne=ne,B=pa['Bmag'],T=Tp,idx=pa['idx']))
	ii=np.clip(np.rint(tr['idx']).astype(int),0,len(L['h'])-1);tr['seen']=observability(L['xyz'][ii],L['tangent'][ii],P['view_lat_deg'],P['view_lon_deg'])['unocculted']
	if P['field_model']=='open':
		geo=f"open tube at lat {row['lat']:g}, lon {row['lon']:g}: foot diam {P['open_diam_Mm']:g} Mm, A $\\propto$ r$^{{{row['open_q']:g}}}$, strand {L['open_offset_Mm']:.3g} Mm from the axis, to r={P['trace_rmax']:g} R$_\\star$"
	elif P['field_model']=='user':
		geo=f"user B(r,$\\theta$,$\\phi$) field line from lat {row['lat']:g}, lon {row['lon']:g} ("+(f"closed: sep {L['diam']:.3g} R$_\\star$, aspect {L['aspect']:.3g}" if L['closed'] else f"open to r={P['trace_rmax']:g} R$_\\star$")+")"
	else:
		fl='%s%s'%(P['field_model'],(' d=%.2f R$_\\star$ b=%.3g'%(L['depth'],L['b'])) if P['field_model']=='VCA3' else ' depth %.3f R$_\\star$'%L['depth'])
		geo=f"{fl}; sep {row['diam']:g} R$_\\star$ ({np.degrees(row['diam']):.0f}$^\\circ$), aspect {row['aspect']:g}, misalign {row['misalign_med']:.0f}$^\\circ$; AR lat {row['lat']:g} lon {row['lon']:g} tilt {row['tilt']:g} (near leg)"
	ttl=(f"{P['star_name']}: {geo}\n"
		f"{T_label(T,Tp)}, $n_{{e,0}}$={row['n0']:.2e} cm$^{{-3}}$, AR fraction {row['ppf']:g}, {row['harm']:g}x{P['relation']}; {mode} B$_0$={B0:.0f} G, {P['score']}={row[mode+'_score']:.3f}")
	o=os.path.join(P['outdir'],tag);ol=os.path.join(P['outdir'],tag.replace('best','likely',1))  # emission-region figures: 'likely', the search covers only the given placements
	plot_track_DS([(mode+' (B0=%.0f G)'%B0 if mode!='constant' else 'constant %.2f Mm/s'%cv,tr)],C['obs'],o+'_DS.png',ttl,P['ridge_fwhm_s'])
	plt.close(plot_loop3d(L,tr['idx'][1:-1].astype(int),P['view_lat_deg'],P['view_lon_deg'],ttl,ol+'_emiss-reg_2Dproj.png',beam_deg=P['beam_deg'],cam=P['cam_view'],savepath_3d=ol+'_emiss-reg_3D.png'))
	if P['field_lines']:plt.close(plot_field_structure(L,P['field_lines'],P['view_lat_deg'],P['view_lon_deg'],ttl,o+'_Bfield.png',cam=P['cam_view'],emit_idx=tr['idx'][1:-1].astype(int)))
	if 'v_req' in f:plot_speeds_mach(f,mode if mode!='constant' else 'fast',Tp,o+'_speeds_mach.png',C['skw'])
	plot_key(dict(h=pa['h'],s=pa['s'],ne=ne,B=pa['Bmag'],T=Tp,v=v),tr,C['obs'],o+'_key.png',ttl,row['harm'],P['relation'],C['skw'],mode)
	lo,hi=(row[mode+'_B0_lo'],row[mode+'_B0_hi']) if mode!='constant' and np.isfinite(row[mode+'_B0_lo']) else (B0,B0)
	if P['extra_plots']:
		plot_path_profiles(tr,Tp,o+'_profiles.png',ttl,C['skw'],C['Rmm'])
		plot_radial_diagnostics(pa['h'],ne,pa['Bmag']/B0,lo,hi,(tr['h'][0],tr['h'][-1]),C['obs'],o+'_radial.png',o+'_radial_UH.png',ttl,P['field_model'],C['Rmm'],row['harm'])
	S={k:(v.item() if hasattr(v,'item') else v) for k,v in row.items()}
	S.update(track_beta=tr['beta'],track_mean_drift=tr['mean_drift'],track_duration_s=tr['duration'],B_emission_range_G=[float(tr['B'].min()),float(tr['B'].max())])
	json.dump(S,open(o+'_model.json','w'),indent=1,default=str)
	np.savez(o+'_arrays.npz',**{'track_'+k:tr[k] for k in ('t','nu','s','h','ne','B','T','v')},fit_nu=f['nu'],fit_t_obs=f['t_obs'],fit_sigma=f['sigma'],
		**{'fit_t_'+m:f[m]['t'] for m in P['modes']},**({'fit_v_req':f['v_req']} if 'v_req' in f else {}))
	return S

def summarize(df,P):
	"""Best per mode, shock check per T, picks to plot; prints and saves the tables. Returns {tag: row}."""
	ok=_ok(df,P);print('combinations: %d, cover band: %d, visible%s: %d'%(len(df),df.covers_band.sum(),' + misalignment' if P['field_model']=='VCA3' else '',len(ok)))
	if not len(ok):print('No acceptable model.');return {}
	bp=pd.DataFrame([dict(ok.loc[ok[m+'_score'].idxmin()],mode=m) for m in P['modes']]);bp.to_csv(os.path.join(P['outdir'],'best_per_mode.csv'),index=False)
	cols=[c for c in ['mode','open_q','diam','aspect','depth','twist','T_MK','n0','harm','ppf','lat','lon','tilt','misalign_med','visible_frac','beam_par_frac','beam_perp_frac']+[m+'_score' for m in P['modes']]+[m+'_B0' for m in P['modes'] if m!='constant']+['constant_vmed','B0_crit_shock','B0_crit_shock_par'] if c in bp]
	print(bp[cols].to_string())
	if 'B0_crit_shock' in ok:
		sh=ok.groupby('T_MK').agg(n=('B0_crit_shock','size'),B0crit_med=('B0_crit_shock','median'),B0crit_max=('B0_crit_shock','max'),B0crit_par_med=('B0_crit_shock_par','median'),B0crit_par_max=('B0_crit_shock_par','max'),vreq_med=('vreq_med','median')).reset_index()
		sh.to_csv(os.path.join(P['outdir'],'shock_check.csv'),index=False);print(sh.to_string())
	m=P['best_mode'];edge=(lambda d:d[~d[m+'_B0_at_edge'].astype(bool)]) if m!='constant' else (lambda d:d)
	g=edge(ok);picks={'best':df.loc[g[m+'_score'].idxmin()]} if len(g) else {}
	anyfit=edge(_ok(df,P,misalign=False))
	for T in grid(P['plot_T_extra']) if P['plot_T_extra'] and P['T_profile']=='isothermal' else []:
		gT=anyfit[anyfit.T_MK==T]
		if len(gT):picks['best_T%g'%T]=df.loc[gT[m+'_score'].idxmin()]
	return picks

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	P=load_params(_here/'inputs'/'loop3D_DS_search_inputs.py',_pf);print('Settings:',_pf)
	if str(P['basedir']).startswith('/path/to'):raise ValueError('Set basedir in the parameter file first.')
	cwd=os.getcwd();os.chdir(P['basedir'])
	try:
		os.makedirs(P['outdir'],exist_ok=True)
		df=run_search(P)
		for tag,row in summarize(df,P).items():
			S=plot_pick(P,row,tag);print(tag,json.dumps({k:S[k] for k in ['open_q','diam','aspect','depth','T_MK','n0','ppf','harm','lat','lon','tilt','misalign_med',P['best_mode']+'_score',P['best_mode']+'_B0','track_beta','track_mean_drift']},indent=1,default=str))
		print('Saved in',os.path.abspath(P['outdir']))
	finally:os.chdir(cwd)
