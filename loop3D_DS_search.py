"""3D loop dynamic-spectrum search: best loop + corona + B0 for an observed burst drift.

For every loop geometry (footpoint separation; aspect for 'classic'; VCA3 depth and twist N_twist; strand 'classic' or patch-sampled 'traced') on a 'dipole' or 'VCA3' field, every
footpoint of a 'user' field, or every expansion index q of an 'open' flux tube (strand open_strand, or 'traced': one footpoint per cell of the foot-circle grid) (core/loop3d.py) and every corona (T, n0, AR fraction, harmonic) the emitting path along the strand is fitted to the
observed burst drift t = C + A (nu/nu_ref)^beta between (obs_nu_start, obs_t_start) and (obs_nu_end, obs_t_end), scanning
B0 for each progenitor mode (constant speed: best speed). Two layers:
  1 emission: the fit, which does not depend on the AR placement (spherically symmetric corona; for 'user' the traced
    line does, so there each placement is its own fit): relevant_fits.csv / irrelevant_fits.csv, one row per fit x mode;
  2 observability: each band-covering fit at every placement (lat, lon, tilt): obs_seg_frac = fraction of the emitting
    segment that reaches the observer (not behind the star and, with beam_direction 'par'/'perp', inside a beam of
    half-width beam_deg along / perpendicular to the motion); seen = obs_seg_frac >= min_obs_seg_frac:
    relevant_obs[_<pattern>].csv / irrelevant_obs[_<pattern>].csv. beam_direction='both' runs 'par' and 'perp' as two
    separate studies in outdir/par/ and outdir/perp/ (same layer 1).
strand='traced': the footpoint patch (dipole, VCA3: radius patch_frac*L_B around footpoint 1; open: the foot circle) is
covered by an m x m grid, m = ceil(sqrt(max(n_strands, 9))); per cell the centre, then the 4 points halfway to the corners,
are tried and the first line that closes inside the footpoint-2 patch with an aspect in the range aspect_grid = (lo, hi)
(None: any) is the cell's strand (patch_grid; open: every cell). Aspect is a result; layer 1 keeps the best-scoring strand,
layer 2 picks at each placement the most visible strand within strand_dchi2 of it (strand_phi_deg, strand_rho).
The plotted picks are the best-ranked fits (of best_mode if set; B0 not at the grid edge) that are seen at one placement
at least and, for VCA3 'classic', have a median strand-field misalignment <= max_misalign; their figures use the placement with the
largest obs_seg_frac.
For relation 'nup' it also gives the speed the observed burst drift needs, v_req(nu), and the fast-mode shock limit B0_crit
(M_f = v_req/v_fast > 1 over the band needs B0 < B0_crit; B0_crit_par for v_fast = max(v_A, c_s) along B).

field_model may be a list: each model is searched in turn into basedir/outdir/<field_model>/, and outdir gets the
combined relevant_fits.csv (all models, ranked together) and best_per_progen-mode.csv (one row per model and mode).
Saves in basedir/outdir: relevant_fits.csv (one row per fit x mode, with fit_id, ranked by score: the best relevant_frac
of the fits that cover the band), irrelevant_fits.csv (all the others), the layer-2 tables, and per study
best_per_progen-mode.csv (best seen fit per mode with its best placement), shock_check.csv (per T),
and for the best model(s) (best score of any mode, or of best_mode if set): <pick>_DS.png, likely<...>_emiss-reg_3D.png and _emiss-reg_2Dproj.png, _speeds_mach.png ('nup'), _profiles.png, _radial.png, _radial_UH.png,
_Bfield.png (field_lines > 0), _model.json and _arrays.npz. The plotted track is recomputed on the full-resolution path.
Settings: a parameter file (param_file below); defaults and guide in inputs/loop3D_DS_search_inputs.py.
Requires numpy, scipy, pandas, matplotlib. Importable: run_search(P) -> (fits, obs), aspect_range(spec), write_obs(obs,L,P,b), summarize(fits,L,T,P), plot_pick(P,row,tag,mode).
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
from drift_track import grid,obs_from_settings,fit_path_grid,path_track,split_fits,mode_columns,wide_names
from loop3d import build_loop,loop_path,observability,beam_patterns,plot_loop3d,plot_field_structure,grid_cells,patch_grid,vca3_b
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
	"""Loop geometries: dicts diam, aspect, depth, twist (N_twist), q (depth/twist None for 'dipole'; one empty geometry for
	'user', whose loop is traced from the field; one per open_q for 'open'). strand='traced': no aspect (a result of the
	traced strand, NaN here), dipole depth = diam."""
	if P['field_model']=='user':return [dict(diam=np.nan,aspect=np.nan,depth=None,twist=None)]
	if P['field_model']=='open':return [dict(diam=np.nan,aspect=np.nan,depth=None,twist=None,q=float(q)) for q in grid(P['open_q_grid'])]
	G=[]
	for d,a in itertools.product(grid(P['diam_grid']),[np.nan] if P['strand']=='traced' else grid(P['aspect_grid'])):
		if P['field_model']=='dipole':G.append(dict(diam=float(d),aspect=float(a),depth=float(d) if P['strand']=='traced' else None,twist=None))
		else:G+=[dict(diam=float(d),aspect=float(a),depth=min(float(f)*d,P['depth_max']),twist=None if t is None else float(t)) for f in grid(P['depth_frac']) for t in grid(P['Ntwist_grid'])]
	return G

def aspect_range(spec):
	"""Aspect cut of traced strands from aspect_grid: None -> any; (lo, hi) with None for an open end; else min..max."""
	if spec is None:return (-np.inf,np.inf)
	a=list(spec) if isinstance(spec,(list,tuple)) else [spec]
	if len(a)==2 and None in a:return (-np.inf if a[0] is None else float(a[0]),np.inf if a[1] is None else float(a[1]))
	v=grid(spec).astype(float);return (float(v.min()),float(v.max()))

def _family_job(key):
	"""patch_grid strands of one traced geometry (diam, depth, N_twist): [(phi_deg, rho, aspect), ...]."""
	P=_W[0];d,D,t=key;b=vca3_b(t,d,D) if P['field_model']=='VCA3' else 0.0
	return patch_grid(P['field_model'],d,D,b,P['n_strands'],aspect_range(P['aspect_grid']),P['patch_frac'],P['trace_ds'],P['trace_rmax'])

def _open_kw(P,q):
	"""build_loop keywords of the open tube (strand: offset from the axis in Mm only, as it must fit every placement)."""
	if P['field_model']=='open' and np.ndim(P['open_strand'])!=0:raise ValueError("search: open_strand must be an offset from the axis [Mm], not a (lat, lon) point.")
	return dict(open_diam_Mm=P['open_diam_Mm'],open_q=np.nan if q is None else q,open_strand=P['open_strand'],Rstar_Mm=P['Rstar']*695.7)

def _loop_kw(P,g):
	return dict(near_leg=P['direction'],view=(P['view_lat_deg'],P['view_lon_deg']),Bfuncs=(P['Br'],P['Bth'],P['Bph']),trace_ds=P['trace_ds'],trace_rmax=P['trace_rmax'],
		strand=P['strand'],patch_frac=P['patch_frac'],n_sep_min=P['n_sep_min'],**_open_kw(P,g.get('q')))

def _seeded(P):
	return P['strand']=='traced' and P['field_model'] in('dipole','VCA3','open')

def _latlon(x):
	x=np.asarray(x,float);return float(np.degrees(np.arcsin(x[2]/np.linalg.norm(x)))),float(np.degrees(np.arctan2(x[1],x[0])))

OBS_KEYS=['obs_seg_frac','los_med_deg','beam_angle_med_deg','strand_phi_deg','strand_rho','strand_score','foot1_lat','foot1_lon','foot2_lat','foot2_lon']

def _fit_job(job):
	"""Layer 1 and 2 for one loop geometry. Each strand (strand='traced': the patch-grid seeds; else the one strand) is
	fitted for every corona; layer 1 keeps the best-scoring strand (best mode), layer 2 picks at each placement and beam
	pattern, among the strands within strand_dchi2 of it, the one with the largest obs_seg_frac. Settings from _W."""
	P,C,atms,B0s,Tf,pats=_W;g,places=job;F=[];O=[];kw=_loop_kw(P,g);ST=[]
	for sd in (g.get('seeds') or [None]):
		try:Ls=[build_loop(P['field_model'],la,lo,ti,g['diam'],g['aspect'],1.0,g['depth'],g['twist'],P['n_loop'],strand_seed=sd,**kw) for la,lo,ti in places]
		except ValueError as e:print('skip',{k:v for k,v in g.items() if k!='seeds'},sd if sd else '',places if P['field_model']=='user' else '',e);continue
		pa=[loop_path(L,P['direction'],C['Rmm']) for L in Ls]
		ST.append((Ls,pa,[observability(p['xyz'],p['tangent'],P['view_lat_deg'],P['view_lon_deg'],P['beam_deg'] if pats else None) for p in pa]))
	if not ST:return [],[]
	def base(Ls):
		L0=Ls[0];r=dict(field_model=P['field_model'],strand=L0['strand'],diam=L0['diam'],aspect=L0['aspect'],depth=L0['depth'],b=L0['b'],closed=L0['closed'],open_q=L0['open_q'],
			N_twist='' if P['field_model']!='VCA3' else ('default' if g['twist'] is None else g['twist']),Ntwist_strand=L0['Ntwist_strand'],apex_h=float(L0['h'].max()),misalign_med=float(np.median(L0['misalign'])))
		if _seeded(P):r.update(strand_phi_deg=L0['strand_phi_deg'],strand_rho=L0['strand_rho'])
		if P['field_model']=='user':r.update(lat=places[0][0],lon=places[0][1],tilt=places[0][2])  # the traced line depends on the placement
		return r
	for T,n0,ppf,harm in atms:
		fs=[]
		for Ls,pa,_ in ST:
			p0=pa[0];Tp=T if Tf is None else temperature(p0['h'],T_func=Tf);ne=ne_profile(p0['h'],T,n0,ppf,**C['star'],T_func=Tf)
			fs.append(fit_path_grid(p0['s'],ne,p0['Bmag'],Tp,B0s,P['modes'],C['obs'],C['nu'],P['relation'],harm,P['score'],P['drift_tol'],C['skw']))
		sc=np.array([np.nanmin([f[m]['score'] for m in P['modes']]) if f else np.inf for f in fs]);kb=int(np.argmin(sc));f=fs[kb];Ls,pa,_=ST[kb]
		r=dict(base(Ls),T_MK=T,n0=n0,ppf=ppf,harm=harm,covers_band=f is not None);F.append(r)
		if f is None:continue
		p0=pa[0];r.update(path_Mm=f['path_Mm'],h_start=float(np.interp(f['s'][0],p0['s'],p0['h'])),h_end=float(np.interp(f['s'][-1],p0['s'],p0['h'])))
		if 'v_req' in f:r.update(vreq_min=f['v_req'].min(),vreq_med=np.median(f['v_req']),vreq_max=f['v_req'].max(),B0_crit_shock=f['B0_crit'],B0_crit_shock_par=f['B0_crit_par'])
		for m in P['modes']:r.update(mode_columns(f[m],m))
		ok=[k for k in range(len(ST)) if fs[k] is not None and sc[k]<=sc[kb]+P['strand_dchi2']]
		for pi,(la,lo,ti) in enumerate(places):
			o=dict(k=len(F)-1,lat=la,lon=lo,tilt=ti,tilt_baseline=ST[kb][0][pi]['tilt_baseline'])
			for b in (pats or [None]):
				best=None
				for k in ok:  # emitting range from each placement's own path (apex index may shift by one)
					p=ST[k][1][pi];ob=ST[k][2][pi];em=(p['s']>=fs[k]['s'].min())&(p['s']<=fs[k]['s'].max())
					fr=float((ob['unocculted']&(ob[b] if b else True))[em].mean())
					if best is None or (fr,-sc[k])>(best[0],-best[1]):best=(fr,sc[k],k,em,ob)
				fr,sk,k,em,ob=best;Lk=ST[k][0][pi];ft=[_latlon(x) for x in Lk['feet']]+[(np.nan,np.nan)]
				o.update({kk+('_'+b if b else ''):v for kk,v in zip(OBS_KEYS,[fr,float(np.median(ob['los_deg'][em])),float(np.median(ob['beam_angle_deg'][em])),Lk['strand_phi_deg'],Lk['strand_rho'],float(sk),*ft[0],*ft[1]])})
			O.append(o)
	return F,O

def run_search(P):
	"""Full grid search, one loop geometry per job on n_proc processes. Returns (fits, obs): layer 1, one row per fit
	(fit_id = row index), and layer 2, one row per band-covering fit x placement (fit_id, obs_seg_frac[_<pattern>], ...).
	strand='traced' (dipole, VCA3): the patch strands of every (diam, depth, N_twist) are found first (patch_grid)."""
	global _W
	pats=beam_patterns(P['beam_direction'],P['beam_deg'])
	C=_ctx(P);B0s=grid(P['B0_grid'],log=True);n0s=grid(P['n0_grid'],log=True)
	places=list(itertools.product(grid(P['lat_grid']),grid(P['lon_grid']),grid(P['tilt_grid']) if P['field_model'] not in('user','open') else [0.0]))
	Tf=T_setup(P)
	atms=list(itertools.product(grid(P['T_grid']) if Tf is None else ['user'],n0s,grid(P['ppf_grid']),grid(P['harmonics'])))
	# spherically symmetric corona: one fit per geometry serves all placements (for 'open' too: the strand's offset
	# toward the observer turns it but keeps |B|(h)); a user field's line changes with the placement, so there every
	# placement is fitted on its own
	G=_geoms(P);_W=(P,C,atms,B0s,Tf,pats);t0=time.time()
	pool=None if P['n_proc']==1 else mp.get_context('fork').Pool(P['n_proc'])
	if P['strand']=='traced' and P['field_model'] in('dipole','VCA3'):
		key=lambda g:(g['diam'],g['depth'],g['twist']);kk=[key(g) for g in G]
		if P['field_model']=='VCA3':
			bad=[k for k in kk if k[0]<P['n_sep_min']*k[1]];kk=[k for k in kk if k not in bad]
			if bad:print('n_sep_min: %d of %d (diam, depth, N_twist) geometries skipped (diam < %g x depth: the source patches merge)'%(len(bad),len(G),P['n_sep_min']))
		fam=dict(zip(kk,map(_family_job,kk) if pool is None else pool.map(_family_job,kk)));lo,hi=aspect_range(P['aspect_grid'])
		print('traced strands: %d grid cells per patch, aspect range %g..%g, %.0f s'%(len(grid_cells(P['n_strands'])),lo,hi,time.time()-t0))
		for k in kk:
			f=fam[k];print('  diam %g depth %.3g N_twist %s: %d strands'%(k[0],k[1],k[2],len(f))+(', aspect %.2f-%.2f'%(min(x[2] for x in f),max(x[2] for x in f)) if f else ''))
		for g in G:g['seeds']=[x[:2] for x in fam.get(key(g),[])]
		n0=len(G);G=[g for g in G if g['seeds']];print('  %d of %d geometries have a strand'%(len(G),n0))
	if P['strand']=='traced' and P['field_model']=='open':  # the same footpoints for every q; cells with y < 0 mirror those with y > 0 across the plane of the LOS and the axis (ALGORITHM Appendix A)
		sd=[c[0] for c in grid_cells(P['n_strands']) if c[0][0]<=180]
		for g in G:g['seeds']=sd
		print('traced open strands: %d footpoints, one per grid cell of the foot circle with y >= 0 (the y < 0 cells mirror them across the plane of the axis and the line of sight; phi from the observer direction, rho / foot radius): %s'%(len(sd),', '.join('(%.0f, %.2f)'%x for x in sd)))
	jobs=[(g,places) for g in G] if P['field_model']!='user' else [(G[0],[p]) for p in places]
	if P['field_model']!='user' and len(places)>1:print('NOTE: lat/lon/tilt do not change the fit, only what reaches the observer (occultation%s); a rigid turn about the line of sight is degenerate (on the limb meridian: lat alone).'%(', beaming' if pats else ''))
	F=[];O=[]
	print('%d loop fits x %d coronae (%d placements), %d B0 values, modes %s, beams %s, %s processes'%(len(jobs),len(atms),len(places),len(B0s),P['modes'],pats or 'off',P['n_proc'] or 'all'))
	for gi,(Fi,Oi) in enumerate(map(_fit_job,jobs) if pool is None else pool.imap(_fit_job,jobs)):
		for o in Oi:o['fit_id']=o.pop('k')+len(F)
		F+=Fi;O+=Oi
		if (gi+1)%max(1,len(jobs)//10)==0:print('  %d/%d loop fits, %.0f s'%(gi+1,len(jobs),time.time()-t0))
	if pool:pool.close();pool.join()
	fits=pd.DataFrame(F);fits.insert(0,'fit_id',fits.index)
	cols=['fit_id','lat','lon','tilt','tilt_baseline']+[k+('_'+b if b else '') for b in (pats or [None]) for k in OBS_KEYS]
	return fits,pd.DataFrame(O,columns=cols)  # columns kept if nothing covers the band

def write_obs(obs,L,P,b):
	"""Layer-2 tables of one beam pattern b (None = occultation only) in P['outdir']: relevant_obs[_b].csv (placements of
	the fits in relevant_fits.csv, best fit first) and irrelevant_obs[_b].csv. Returns the table (seen = obs_seg_frac >=
	min_obs_seg_frac). Strand columns only for strand='traced'."""
	sf='_'+b if b else '';rk=L.drop_duplicates('row').set_index('row').index;K=[k for k in OBS_KEYS if P['strand']=='traced' or not k.startswith('strand_')]
	T=obs.rename(columns={k+sf:k for k in OBS_KEYS})[['fit_id','lat','lon','tilt','tilt_baseline']+K].copy()
	T['seen']=T.obs_seg_frac>=P['min_obs_seg_frac'];T.insert(1,'fit_rank',T.fit_id.map(pd.Series(np.arange(len(rk)),index=rk)))
	T=T.sort_values(['fit_rank','obs_seg_frac'],ascending=[True,False],kind='stable');rel=T.fit_id.isin(L.row[L.relevant])
	T[rel].to_csv(os.path.join(P['outdir'],'relevant_obs%s.csv'%sf),index=False);T[~rel].to_csv(os.path.join(P['outdir'],'irrelevant_obs%s.csv'%sf),index=False)
	return T

def plot_pick(P,row,tag,mode):
	"""Recompute one model (fit row + its placement and strand, progenitor mode) on the full-resolution path, plot it and
	save the JSON and arrays. B0 is refitted on this strand; for 'constant' with 'nup' B does not enter the fit, so the
	B-dependent curves are drawn over the explored B0 range. Returns the summary dict."""
	C=_ctx(P);B0s=grid(P['B0_grid'],log=True);rng=mode=='constant' and P['relation']=='nup'
	tw=None if row['N_twist'] in ('default','',None) or (isinstance(row['N_twist'],float) and np.isnan(row['N_twist'])) else float(row['N_twist'])
	sd=(row['strand_phi_deg'],row['strand_rho']) if _seeded(P) else None
	g=dict(q=row.get('open_q'))
	L=build_loop(P['field_model'],row['lat'],row['lon'],row['tilt'],row['diam'],row['aspect'],1.0,None if P['field_model']=='dipole' and P['strand']!='traced' else row['depth'],tw,P['n_loop'],strand_seed=sd,**_loop_kw(P,g))
	pa=loop_path(L,P['direction'],C['Rmm']);T=row['T_MK'];Tf=T_setup(P);Tp=temperature(pa['h'],T if Tf is None else None,Tf)
	ne=ne_profile(pa['h'],T,row['n0'],row['ppf'],**C['star'],T_func=Tf)
	f=fit_path_grid(pa['s'],ne,pa['Bmag'],Tp,B0s,P['modes'],C['obs'],C['nu'],P['relation'],row['harm'],P['score'],P['drift_tol'],C['skw'])
	B0=1.0 if rng else f[mode]['B0'];Bc1=L['Bc'];L.update(B=L['B']*B0,Bmag=L['Bmag']*B0,Bc=lambda x:B0*Bc1(x));pa['Bmag']=pa['Bmag']*B0
	cv=f['constant']['v_med'] if 'constant' in f else None;nu=emitted_frequency(ne,pa['Bmag'],P['relation'],row['harm'])
	v=mode_speed(mode,pa['Bmag'],ne,Tp,const_v=cv,**C['skw'])
	tr=path_track(pa['s'],nu,v,C['obs']['nu_start'],C['obs']['nu_end'],C['obs']['t_start'],P['nu_ref'],extra=dict(h=pa['h'],ne=ne,B=pa['Bmag'],T=Tp,idx=pa['idx']))
	ii=np.clip(np.rint(tr['idx']).astype(int),0,len(L['h'])-1);tr['seen']=observability(L['xyz'][ii],L['tangent'][ii],P['view_lat_deg'],P['view_lon_deg'])['unocculted']
	if P['field_model']=='open':
		geo=f"open tube at lat {row['lat']:g}, lon {row['lon']:g}: foot diam {P['open_diam_Mm']:g} Mm, A $\\propto$ r$^{{{row['open_q']:g}}}$, strand {L['open_offset_Mm']:.3g} Mm from the axis"+(f" at $\\phi$={sd[0]:.0f}$^\\circ$" if sd else '')+f", to r={P['trace_rmax']:g} R$_\\star$"
	elif P['field_model']=='user':
		geo=f"user B(r,$\\theta$,$\\phi$) field line from lat {row['lat']:g}, lon {row['lon']:g} ("+(f"closed: sep {L['diam']:.3g} R$_\\star$, aspect {L['aspect']:.3g}" if L['closed'] else f"open to r={P['trace_rmax']:g} R$_\\star$")+")"
	else:
		fl='%s%s'%(P['field_model'],(' d=%.2f R$_\\star$ N$_{tw}$=%s'%(L['depth'],'%.3g'%tw if tw is not None else '0.1/d')) if P['field_model']=='VCA3' else ' depth %.3f R$_\\star$'%L['depth'])
		st=f"traced strand $\\phi$={sd[0]:.0f}$^\\circ$, $\\rho$={sd[1]:.2f} L$_B$" if sd else ('drawn semi-ellipse' if P['field_model']=='VCA3' else 'field line')
		geo=f"{fl}; sep {row['diam']:g} R$_\\star$ ({np.degrees(row['diam']):.0f}$^\\circ$), aspect {L['aspect']:.3g}, {st}, misalign {np.median(L['misalign']):.0f}$^\\circ$; AR lat {row['lat']:g} lon {row['lon']:g} tilt {row['tilt']:g} (near leg)"
	Bt=f"B$_0$ not constrained (explored {B0s.min():.0f}-{B0s.max():.0f} G)" if rng else f"B$_0$={B0:.0f} G"
	ttl=(f"{P['star_name']}: {geo}\n"
		f"{T_label(T,Tp)}, $n_{{e,0}}$={row['n0']:.2e} cm$^{{-3}}$, AR fraction {row['ppf']:g}, {row['harm']:g}x{P['relation']}; {mode}"+(f" {cv:.2f} Mm/s" if mode=='constant' else '')+f", {Bt}, {P['score']}={f[mode]['score']:.3f}")
	o=os.path.join(P['outdir'],tag);ol=os.path.join(P['outdir'],tag.replace('best','likely',1))  # emission-region figures: 'likely', the search covers only the given placements
	Br=(B0s.min(),B0s.max()) if rng else None;Bl='|B| / B$_0$' if rng else '|B| (G)'
	plot_track_DS([(mode+' (B0=%.0f G)'%B0 if mode!='constant' else 'constant %.2f Mm/s'%cv,tr)],C['obs'],o+'_DS.png',ttl,P['ridge_fwhm_s'])
	plt.close(plot_loop3d(L,tr['idx'][1:-1].astype(int),P['view_lat_deg'],P['view_lon_deg'],ttl,ol+'_emiss-reg_2Dproj.png',beam_deg=P['beam_deg'],beams=beam_patterns(P['beam_direction'],P['beam_deg']),cam=P['cam_view'],savepath_3d=ol+'_emiss-reg_3D.png',B_label=Bl))
	if P['field_lines']:plt.close(plot_field_structure(L,P['field_lines'],P['view_lat_deg'],P['view_lon_deg'],ttl,o+'_Bfield.png',cam=P['cam_view'],emit_idx=tr['idx'][1:-1].astype(int),B_label=Bl))
	if 'v_req' in f:plot_speeds_mach(f,mode if mode!='constant' else 'fast',Tp,o+'_speeds_mach.png',C['skw'],B_range=Br)
	plot_key(dict(h=pa['h'],s=pa['s'],ne=ne,B=pa['Bmag'],T=Tp,v=v),tr,C['obs'],o+'_key.png',ttl,row['harm'],P['relation'],C['skw'],mode,B_range=Br)
	lo,hi=Br if rng else (f[mode]['B0_ok'] if np.isfinite(f[mode]['B0_ok'][0]) else (B0,B0))
	if P['extra_plots']:
		plot_path_profiles(tr,Tp,o+'_profiles.png',ttl,C['skw'],C['Rmm'])
		plot_radial_diagnostics(pa['h'],ne,pa['Bmag']/B0,lo,hi,(tr['h'][0],tr['h'][-1]),C['obs'],o+'_radial.png',o+'_radial_UH.png',ttl,P['field_model'],C['Rmm'],row['harm'])
	S={k:(v.item() if hasattr(v,'item') else v) for k,v in row.items()};S.update(aspect=float(L['aspect']),misalign_med=float(np.median(L['misalign'])),apex_h=float(L['h'].max()))
	for m in P['modes']:S.update(mode_columns(f[m],m))
	q=f[mode];S.update(progen_mode=mode,score=q['score'],B0=None if rng else B0,B0_explored_G=[float(B0s.min()),float(B0s.max())],track_beta=tr['beta'],track_mean_drift=tr['mean_drift'],track_duration_s=tr['duration'],
		B_emit_G=None if rng else list(q['B_emit']),VA_emit_med=None if rng else q['VA_med'],nup_nuB_emit=None if rng else list(q['nupnuB']),
		foot1_latlon=_latlon(L['feet'][0]),foot2_latlon=_latlon(L['feet'][1]) if len(L['feet'])>1 else None)
	S=wide_names(S,P['modes']);json.dump(S,open(o+'_model.json','w'),indent=1,default=str)
	np.savez(o+'_arrays.npz',**{'track_'+(k if not (rng and k=='B') else 'B_per_B0'):tr[k] for k in ('t','nu','s','h','ne','B','T','v')},fit_nu=f['nu'],fit_t_obs=f['t_obs'],fit_sigma=f['sigma'],
		**{'fit_t_'+m:f[m]['t'] for m in P['modes']},**({'fit_v_req':f['v_req']} if 'v_req' in f else {}))
	return S

def summarize(fits,L,T,P):
	"""One study (beam pattern): best per mode, shock check per T, picks to plot (best score of any mode, or of
	best_mode, among the fits seen at some placement and, for VCA3 'classic', field-aligned). L: long table from
	split_fits; T: layer 2 from write_obs. Saves the tables in P['outdir']; returns {tag: (row, mode)}, row = fit + its
	best placement (and strand)."""
	cov=fits.covers_band.astype(bool)
	if not cov.any():print('No model covers the band.');return {}
	seen=fits.fit_id.isin(T.fit_id[T.seen]);al=(fits.misalign_med<=P['max_misalign']) if P['field_model']=='VCA3' else True
	ok=fits[cov&seen&al];print('fits: %d, cover band: %d, seen%s%s: %d'%(len(fits),cov.sum(),' (%s beam)'%P['beam_direction'] if P['beam_direction'] else '',' + aligned' if P['field_model']=='VCA3' else '',len(ok)))
	if not len(ok):print('No acceptable model.');return {}
	def full(i):  # fit row + its placement (and strand) with the largest obs_seg_frac
		r=fits.loc[i].copy()
		if P['field_model']!='user':
			t=T[(T.fit_id==i)&T.seen].iloc[0]
			for k in ['lat','lon','tilt','tilt_baseline','obs_seg_frac','strand_phi_deg','strand_rho']:
				if k in t:r[k]=t[k]
		return r
	bp=pd.DataFrame([dict(full(ok[m+'_score'].idxmin()),progen_mode=m) for m in P['modes']]);wide_names(bp,P['modes']).to_csv(os.path.join(P['outdir'],'best_per_progen-mode.csv'),index=False)
	cols=[c for c in ['progen_mode','open_q','diam','aspect','depth','N_twist','strand_phi_deg','T_MK','n0','harm','ppf','lat','lon','tilt','misalign_med','obs_seg_frac']+[m+'_score' for m in P['modes']]+[m+'_B0' for m in P['modes'] if m!='constant']+['constant_vmed','B0_crit_shock','B0_crit_shock_par'] if c in bp]
	print(wide_names(bp[cols],P['modes']).to_string())
	if 'B0_crit_shock' in ok:
		sh=ok.groupby('T_MK').agg(n=('B0_crit_shock','size'),B0crit_med=('B0_crit_shock','median'),B0crit_max=('B0_crit_shock','max'),B0crit_par_med=('B0_crit_shock_par','median'),B0crit_par_max=('B0_crit_shock_par','max'),vreq_med=('vreq_med','median')).reset_index()
		sh.to_csv(os.path.join(P['outdir'],'shock_check.csv'),index=False);print(sh.to_string())
	G=L[L.score.notna()];G=G[G['progen_mode']==P['best_mode']] if P['best_mode'] else G;G=G[(G['progen_mode']=='constant')|~G.B0_at_edge.astype(bool)]  # ranked, no B0 at the grid edge
	g=G[G.row.isin(ok.index)];picks={'best':(full(g.row.iloc[0]),g['progen_mode'].iloc[0])} if len(g) else {}
	anyfit=G[G.row.isin(fits.index[cov&seen])]  # extra temperatures: misalignment ignored
	for t in grid(P['plot_T_extra']) if P['plot_T_extra'] and P['T_profile']=='isothermal' else []:
		gT=anyfit[anyfit.T_MK==t]
		if len(gT):picks['best_T%g'%t]=(full(gT.row.iloc[0]),gT['progen_mode'].iloc[0])
	return picks

def _plot_job(i):
	"""Plot pick i of _J (set in __main__; forked workers inherit it). Returns (outdir, tag, summary dict)."""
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
			print(os.path.join(d,tag),json.dumps({k:R.get(k) for k in ['open_q','diam','aspect','depth','N_twist','strand_phi_deg','strand_rho','T_MK','n0','ppf','harm','lat','lon','tilt','misalign_med','obs_seg_frac','progen_mode','score','B0','B_emit_G','nup_nuB_emit','track_beta','track_mean_drift']},indent=1,default=str))
		if pool:pool.close();pool.join()
		if len(FM)>1:
			pd.concat([pd.read_csv(os.path.join(P['outdir'],fm,'relevant_fits.csv')) for fm in FM]).sort_values('score',kind='stable').to_csv(os.path.join(P['outdir'],'relevant_fits.csv'),index=False)
			for b in ST:
				B=[os.path.join(P['outdir'],fm,sub(b),'best_per_progen-mode.csv') for fm in FM];B=[pd.read_csv(f) for f in B if os.path.exists(f)]
				if B:os.makedirs(os.path.join(P['outdir'],sub(b)),exist_ok=True);pd.concat(B).to_csv(os.path.join(P['outdir'],sub(b),'best_per_progen-mode.csv'),index=False)
		print('Saved in',os.path.abspath(P['outdir']))
	finally:os.chdir(cwd)
