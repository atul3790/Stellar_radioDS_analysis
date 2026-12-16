"""3D loop dynamic-spectrum search: best loop + corona + B0 for an observed drifting ridge.

For every loop geometry (footpoint separation, aspect; VCA3 depth and twist) on a 'dipole' or 'VCA3' field, every
footpoint of a 'user' field, or every expansion index q of an 'open' flux tube (core/loop3d.py) and every corona (T, n0, AR fraction, harmonic) the emitting path along the strand is fitted to the
observed ridge t = C + A (nu/nu_ref)^beta between (obs_nu_start, obs_t_start) and (obs_nu_end, obs_t_end), scanning
B0 for each progenitor mode (constant speed: best speed). Two layers:
  1 emission: the fit, which does not depend on the AR placement (spherically symmetric corona; for 'user' the traced
    line does, so there each placement is its own fit): relevant_fits.csv / irrelevant_fits.csv, one row per fit x mode;
  2 observability: each band-covering fit at every placement (lat, lon, tilt): obs_seg_frac = fraction of the emitting
    segment that reaches the observer (not behind the star and, with beam_direction 'par'/'perp', inside a beam of
    half-width beam_deg along / perpendicular to the motion); seen = obs_seg_frac >= min_obs_seg_frac:
    relevant_obs[_<pattern>].csv / irrelevant_obs[_<pattern>].csv. beam_direction='both' runs 'par' and 'perp' as two
    separate studies in outdir/par/ and outdir/perp/ (same layer 1).
The plotted picks are the best-ranked fits (of best_mode if set; B0 not at the grid edge) that are seen at one placement
at least and, for VCA3, have a median strand-field misalignment <= max_misalign; their figures use the placement with the
largest obs_seg_frac.
For relation 'nup' it also gives the speed the observed ridge needs, v_req(nu), and the fast-mode shock limit B0_crit
(M_f = v_req/v_fast > 1 over the band needs B0 < B0_crit; B0_crit_par for v_fast = max(v_A, c_s) along B).

field_model may be a list: each model is searched in turn into basedir/outdir/<field_model>/, and outdir gets the
combined relevant_fits.csv (all models, ranked together) and best_per_progen-mode.csv (one row per model and mode).
Saves in basedir/outdir: relevant_fits.csv (one row per fit x mode, with fit_id, ranked by score: the best relevant_frac
of the fits that cover the band), irrelevant_fits.csv (all the others), the layer-2 tables, and per study
best_per_progen-mode.csv (best seen fit per mode with its best placement), shock_check.csv (per T),
and for the best model(s) (best score of any mode, or of best_mode if set): <pick>_DS.png, likely<...>_emiss-reg_3D.png and _emiss-reg_2Dproj.png, _speeds_mach.png ('nup'), _profiles.png, _radial.png, _radial_UH.png,
_Bfield.png (field_lines > 0), _model.json and _arrays.npz. The plotted track is recomputed on the full-resolution path.
Settings: a parameter file (param_file below); defaults and guide in inputs/loop3D_DS_search_inputs.py.
Requires numpy, scipy, pandas, matplotlib. Importable: run_search(P) -> (fits, obs), write_obs(obs,L,P,b), summarize(fits,L,T,P), plot_pick(P,row,tag,mode).
"""
import sys,os,json,itertools,time
import multiprocessing as mp
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)
import numpy as np
import pandas as pd
from load_params import load_params
from stellar_atmos import ne_profile,emitted_frequency,mode_speed,temperature,T_setup,T_label
from drift_track import grid,obs_from_settings,fit_path_grid,path_track,split_fits
from loop3d import build_loop,loop_path,observability,beam_patterns,plot_loop3d,plot_field_structure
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

def _fit_job(job):
	"""Layer 1 and 2 for one loop geometry: its fits (one per corona; for 'user' per placement) and, for the fits that
	cover the band, what reaches the observer at each placement (obs_seg_frac[_<pattern>]). Settings from _W."""
	P,C,atms,B0s,Tf,pats=_W;g,places=job;F=[];O=[]
	try:loops=[build_loop(P['field_model'],la,lo,ti,g['diam'],g['aspect'],1.0,g['depth'],g['twist'],P['n_loop'],near_leg=P['direction'],view=(P['view_lat_deg'],P['view_lon_deg']),Bfuncs=(P['Br'],P['Bth'],P['Bph']),trace_ds=P['trace_ds'],trace_rmax=P['trace_rmax'],**_open_kw(P,g.get('q'))) for la,lo,ti in places]
	except ValueError as e:print('skip',g,places if P['field_model']=='user' else '',e);return [],[]
	pa=[loop_path(L,P['direction'],C['Rmm']) for L in loops];p0=pa[0];L0=loops[0]
	VL=[observability(p['xyz'],p['tangent'],P['view_lat_deg'],P['view_lon_deg'],P['beam_deg'] if pats else None) for p in pa]
	base0=dict(field_model=P['field_model'],diam=L0['diam'],aspect=L0['aspect'],depth=L0['depth'],b=L0['b'],closed=L0['closed'],open_q=L0['open_q'],
		twist='' if P['field_model'] in('dipole','user','open') else ('default' if g['twist'] is None else g['twist']),apex_h=float(L0['h'].max()),misalign_med=float(np.median(L0['misalign'])))
	if P['field_model']=='user':base0.update(lat=places[0][0],lon=places[0][1],tilt=places[0][2])  # the traced line depends on the placement
	for T,n0,ppf,harm in atms:
		Tp=T if Tf is None else temperature(p0['h'],T_func=Tf)
		ne=ne_profile(p0['h'],T,n0,ppf,**C['star'],T_func=Tf)
		f=fit_path_grid(p0['s'],ne,p0['Bmag'],Tp,B0s,P['modes'],C['obs'],C['nu'],P['relation'],harm,P['score'],P['drift_tol'],C['skw'])
		r=dict(base0,T_MK=T,n0=n0,ppf=ppf,harm=harm,covers_band=f is not None);F.append(r)
		if f is None:continue
		sl,sh=f['s'].min(),f['s'].max()
		r.update(path_Mm=f['path_Mm'],h_start=float(np.interp(f['s'][0],p0['s'],p0['h'])),h_end=float(np.interp(f['s'][-1],p0['s'],p0['h'])))
		if 'v_req' in f:r.update(vreq_min=f['v_req'].min(),vreq_med=np.median(f['v_req']),vreq_max=f['v_req'].max(),B0_crit_shock=f['B0_crit'],B0_crit_shock_par=f['B0_crit_par'])
		for m in P['modes']:
			q=f[m];r.update({m+'_score':q['score'],m+'_chi2':q['chi2'],m+'_B0':q['B0'],m+'_B0_lo':q['B0_ok'][0],m+'_B0_hi':q['B0_ok'][1],m+'_vmed':q['v_med'],m+'_B0_at_edge':q['edge']})
		for (la,lo,ti),ob,p,Lp in zip(places,VL,pa,loops):  # emitting range from each placement's own path (apex index may shift by one)
			em=(p['s']>=sl)&(p['s']<=sh)
			O.append(dict(k=len(F)-1,lat=la,lon=lo,tilt=ti,tilt_baseline=Lp['tilt_baseline'],los_med_deg=float(np.median(ob['los_deg'][em])),beam_angle_med_deg=float(np.median(ob['beam_angle_deg'][em])),
				**{'obs_seg_frac'+('_'+b if b else ''):float((ob['unocculted']&(ob[b] if b else True))[em].mean()) for b in (pats or [None])}))
	return F,O

def run_search(P):
	"""Full grid search, one loop geometry per job on n_proc processes. Returns (fits, obs): layer 1, one row per fit
	(fit_id = row index), and layer 2, one row per band-covering fit x placement (fit_id, obs_seg_frac[_<pattern>], ...)."""
	global _W
	pats=beam_patterns(P['beam_direction'],P['beam_deg'])
	C=_ctx(P);B0s=grid(P['B0_grid'],log=True);n0s=grid(P['n0_grid'],log=True)
	places=list(itertools.product(grid(P['lat_grid']),grid(P['lon_grid']),grid(P['tilt_grid']) if P['field_model'] not in('user','open') else [0.0]))
	Tf=T_setup(P)
	atms=list(itertools.product(grid(P['T_grid']) if Tf is None else ['user'],n0s,grid(P['ppf_grid']),grid(P['harmonics'])))
	# spherically symmetric corona: one fit per geometry serves all placements (for 'open' too: the strand's offset
	# toward the observer turns it but keeps |B|(h)); a user field's line changes with the placement, so there every
	# placement is fitted on its own
	jobs=[(g,places) for g in _geoms(P)] if P['field_model']!='user' else [(_geoms(P)[0],[p]) for p in places]
	if P['field_model']!='user' and len(places)>1:print('NOTE: lat/lon/tilt do not change the fit, only what reaches the observer (occultation%s); a rigid turn about the line of sight is degenerate (on the limb meridian: lat alone).'%(', beaming' if pats else ''))
	_W=(P,C,atms,B0s,Tf,pats);F=[];O=[];t0=time.time()
	print('%d loop fits x %d coronae (%d placements), %d B0 values, modes %s, beams %s, %s processes'%(len(jobs),len(atms),len(places),len(B0s),P['modes'],pats or 'off',P['n_proc'] or 'all'))
	pool=None if P['n_proc']==1 else mp.get_context('fork').Pool(P['n_proc'])
	for gi,(Fi,Oi) in enumerate(map(_fit_job,jobs) if pool is None else pool.imap(_fit_job,jobs)):
		for o in Oi:o['fit_id']=o.pop('k')+len(F)
		F+=Fi;O+=Oi
		if (gi+1)%max(1,len(jobs)//10)==0:print('  %d/%d loop fits, %.0f s'%(gi+1,len(jobs),time.time()-t0))
	if pool:pool.close();pool.join()
	fits=pd.DataFrame(F);fits.insert(0,'fit_id',fits.index)
	return fits,pd.DataFrame(O)

def write_obs(obs,L,P,b):
	"""Layer-2 tables of one beam pattern b (None = occultation only) in P['outdir']: relevant_obs[_b].csv (placements of
	the fits in relevant_fits.csv, best fit first) and irrelevant_obs[_b].csv. Returns the table (seen = obs_seg_frac >=
	min_obs_seg_frac)."""
	sf='_'+b if b else '';rk=L.drop_duplicates('row').set_index('row').index
	T=obs.rename(columns={'obs_seg_frac'+sf:'obs_seg_frac'})[['fit_id','lat','lon','tilt','tilt_baseline','obs_seg_frac','los_med_deg','beam_angle_med_deg']].copy()
	T['seen']=T.obs_seg_frac>=P['min_obs_seg_frac'];T.insert(1,'fit_rank',T.fit_id.map(pd.Series(np.arange(len(rk)),index=rk)))
	T=T.sort_values(['fit_rank','obs_seg_frac'],ascending=[True,False],kind='stable');rel=T.fit_id.isin(L.row[L.relevant])
	T[rel].to_csv(os.path.join(P['outdir'],'relevant_obs%s.csv'%sf),index=False);T[~rel].to_csv(os.path.join(P['outdir'],'irrelevant_obs%s.csv'%sf),index=False)
	return T

def plot_pick(P,row,tag,mode):
	"""Recompute one model (grid row, progenitor mode) on the full-resolution path, plot it and save the JSON and arrays. Returns the summary dict."""
	C=_ctx(P);B0=float(row[mode+'_B0']) if mode!='constant' else 1.0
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
	plt.close(plot_loop3d(L,tr['idx'][1:-1].astype(int),P['view_lat_deg'],P['view_lon_deg'],ttl,ol+'_emiss-reg_2Dproj.png',beam_deg=P['beam_deg'],beams=beam_patterns(P['beam_direction'],P['beam_deg']),cam=P['cam_view'],savepath_3d=ol+'_emiss-reg_3D.png'))
	if P['field_lines']:plt.close(plot_field_structure(L,P['field_lines'],P['view_lat_deg'],P['view_lon_deg'],ttl,o+'_Bfield.png',cam=P['cam_view'],emit_idx=tr['idx'][1:-1].astype(int)))
	if 'v_req' in f:plot_speeds_mach(f,mode if mode!='constant' else 'fast',Tp,o+'_speeds_mach.png',C['skw'])
	plot_key(dict(h=pa['h'],s=pa['s'],ne=ne,B=pa['Bmag'],T=Tp,v=v),tr,C['obs'],o+'_key.png',ttl,row['harm'],P['relation'],C['skw'],mode)
	lo,hi=(row[mode+'_B0_lo'],row[mode+'_B0_hi']) if mode!='constant' and np.isfinite(row[mode+'_B0_lo']) else (B0,B0)
	if P['extra_plots']:
		plot_path_profiles(tr,Tp,o+'_profiles.png',ttl,C['skw'],C['Rmm'])
		plot_radial_diagnostics(pa['h'],ne,pa['Bmag']/B0,lo,hi,(tr['h'][0],tr['h'][-1]),C['obs'],o+'_radial.png',o+'_radial_UH.png',ttl,P['field_model'],C['Rmm'],row['harm'])
	S={k:(v.item() if hasattr(v,'item') else v) for k,v in row.items()}
	S.update(mode=mode,score=row[mode+'_score'],B0=B0,track_beta=tr['beta'],track_mean_drift=tr['mean_drift'],track_duration_s=tr['duration'],B_emission_range_G=[float(tr['B'].min()),float(tr['B'].max())])
	json.dump(S,open(o+'_model.json','w'),indent=1,default=str)
	np.savez(o+'_arrays.npz',**{'track_'+k:tr[k] for k in ('t','nu','s','h','ne','B','T','v')},fit_nu=f['nu'],fit_t_obs=f['t_obs'],fit_sigma=f['sigma'],
		**{'fit_t_'+m:f[m]['t'] for m in P['modes']},**({'fit_v_req':f['v_req']} if 'v_req' in f else {}))
	return S

def summarize(fits,L,T,P):
	"""One study (beam pattern): best per mode, shock check per T, picks to plot (best score of any mode, or of
	best_mode, among the fits seen at some placement and, for VCA3, field-aligned). L: long table from split_fits; T: layer
	2 from write_obs. Saves the tables in P['outdir']; returns {tag: (row, mode)}, row = fit + its best placement."""
	cov=fits.covers_band.astype(bool)
	if not cov.any():print('No model covers the band.');return {}
	seen=fits.fit_id.isin(T.fit_id[T.seen]);al=(fits.misalign_med<=P['max_misalign']) if P['field_model']=='VCA3' else True
	ok=fits[cov&seen&al];print('fits: %d, cover band: %d, seen%s%s: %d'%(len(fits),cov.sum(),' (%s beam)'%P['beam_direction'] if P['beam_direction'] else '',' + aligned' if P['field_model']=='VCA3' else '',len(ok)))
	if not len(ok):print('No acceptable model.');return {}
	def full(i):  # fit row + its placement with the largest obs_seg_frac
		r=fits.loc[i]
		if P['field_model']=='user':return r
		return pd.concat([r,T[(T.fit_id==i)&T.seen].iloc[0][['lat','lon','tilt','tilt_baseline','obs_seg_frac']]])
	bp=pd.DataFrame([dict(full(ok[m+'_score'].idxmin()),mode=m) for m in P['modes']]);bp.to_csv(os.path.join(P['outdir'],'best_per_progen-mode.csv'),index=False)
	cols=[c for c in ['mode','open_q','diam','aspect','depth','twist','T_MK','n0','harm','ppf','lat','lon','tilt','misalign_med','obs_seg_frac']+[m+'_score' for m in P['modes']]+[m+'_B0' for m in P['modes'] if m!='constant']+['constant_vmed','B0_crit_shock','B0_crit_shock_par'] if c in bp]
	print(bp[cols].to_string())
	if 'B0_crit_shock' in ok:
		sh=ok.groupby('T_MK').agg(n=('B0_crit_shock','size'),B0crit_med=('B0_crit_shock','median'),B0crit_max=('B0_crit_shock','max'),B0crit_par_med=('B0_crit_shock_par','median'),B0crit_par_max=('B0_crit_shock_par','max'),vreq_med=('vreq_med','median')).reset_index()
		sh.to_csv(os.path.join(P['outdir'],'shock_check.csv'),index=False);print(sh.to_string())
	G=L[L.score.notna()];G=G[G['mode']==P['best_mode']] if P['best_mode'] else G;G=G[(G['mode']=='constant')|~G.B0_at_edge.astype(bool)]  # ranked, no B0 at the grid edge
	g=G[G.row.isin(ok.index)];picks={'best':(full(g.row.iloc[0]),g['mode'].iloc[0])} if len(g) else {}
	anyfit=G[G.row.isin(fits.index[cov&seen])]  # extra temperatures: misalignment ignored
	for t in grid(P['plot_T_extra']) if P['plot_T_extra'] and P['T_profile']=='isothermal' else []:
		gT=anyfit[anyfit.T_MK==t]
		if len(gT):picks['best_T%g'%t]=(full(gT.row.iloc[0]),gT['mode'].iloc[0])
	return picks

def _plot_job(i):
	"""Plot pick i of _J (set in __main__; forked workers inherit it). Returns (tag, summary dict)."""
	Q,row,tag,mode=_J[i];return Q['outdir'],tag,plot_pick(Q,row,tag,mode)

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	P=load_params(_here/'inputs'/'loop3D_DS_search_inputs.py',_pf);print('Settings:',_pf)
	if str(P['basedir']).startswith('/path/to'):raise ValueError('Set basedir in the parameter file first.')
	cwd=os.getcwd();os.chdir(P['basedir'])
	try:
		FM=list(P['field_model']) if isinstance(P['field_model'],(list,tuple)) else [P['field_model']]
		pats=beam_patterns(P['beam_direction'],P['beam_deg']);ST=pats if len(pats)>1 else [P['beam_direction']]  # studies: 'both' -> par and perp
		sub=lambda b:b if len(ST)>1 else '';_J=[]
		for fm in FM:  # several field models: one subfolder each, plus combined tables in outdir
			Q=dict(P,field_model=fm,outdir=os.path.join(P['outdir'],fm) if len(FM)>1 else P['outdir']);os.makedirs(Q['outdir'],exist_ok=True)
			print('== field_model',fm);fits,obs=run_search(Q);L=split_fits(fits,Q['modes'],Q['outdir'],Q['relevant_frac'])
			for b in ST:  # layer 2 and picks per beam pattern, each in its own subfolder for 'both'
				S=dict(Q,outdir=os.path.join(Q['outdir'],sub(b)),beam_direction=b);os.makedirs(S['outdir'],exist_ok=True)
				print('-- observer study: %s'%(b or 'occultation only'));T=write_obs(obs,L,S,b)
				_J+=[(S,row,tag,mode) for tag,(row,mode) in summarize(fits,L,T,S).items()]
		pool=None if P['n_proc']==1 or len(_J)<2 else mp.get_context('fork').Pool(P['n_proc'])
		for d,tag,R in (map(_plot_job,range(len(_J))) if pool is None else pool.imap(_plot_job,range(len(_J)))):
			print(os.path.join(d,tag),json.dumps({k:R.get(k) for k in ['open_q','diam','aspect','depth','T_MK','n0','ppf','harm','lat','lon','tilt','misalign_med','obs_seg_frac','mode','score','B0','track_beta','track_mean_drift']},indent=1,default=str))
		if pool:pool.close();pool.join()
		if len(FM)>1:
			pd.concat([pd.read_csv(os.path.join(P['outdir'],fm,'relevant_fits.csv')) for fm in FM]).sort_values('score',kind='stable').to_csv(os.path.join(P['outdir'],'relevant_fits.csv'),index=False)
			for b in ST:
				B=[os.path.join(P['outdir'],fm,sub(b),'best_per_progen-mode.csv') for fm in FM];B=[pd.read_csv(f) for f in B if os.path.exists(f)]
				if B:os.makedirs(os.path.join(P['outdir'],sub(b)),exist_ok=True);pd.concat(B).to_csv(os.path.join(P['outdir'],sub(b),'best_per_progen-mode.csv'),index=False)
		print('Saved in',os.path.abspath(P['outdir']))
	finally:os.chdir(cwd)
