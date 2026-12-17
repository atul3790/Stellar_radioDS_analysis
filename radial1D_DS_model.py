"""1D radial dynamic-spectrum model: radial n_e(h), B(h) and a tilted strand, one progenitor, its tracks.

The corona is the two-component hydrostatic n_e(h) with a radial |B|(h): 'open', 'dipole', 'powerlaw', 'open_closed',
'multipole' or the user's B_user(h) (core/stellar_atmos.py, B_radial_1D). The progenitor moves along a strand tilted by theta from the radial direction:
moving ds along the strand covers dh = ds cos(theta), so t = integral R* |dh| / (cos(theta) v), with v a constant
speed or a local MHD speed. The emitted frequency harmonic x (nu_p | nu_B | nu_UH) gives the track, compared with the
observed power-law burst drift. (Successor of stellar_modDS_with_obs.py, Nov 8 2026.)

Saves in basedir/outdir: <tag>_DS.png (tracks + synthetic dynamic spectrum), <tag>_key.png, <tag>_profiles.png (extra_plots),
<tag>_tracks.csv and <tag>_summary.json. With several B models or B0 values, outdir keeps the combined _DS, _tracks.csv and
_summary.json, and each model gets a subfolder <B model>_<B0> with its own _DS, _key and _profiles.
Settings: a parameter file (param_file below); defaults and guide in inputs/radial1D_DS_model_inputs.py.
Requires numpy, scipy, pandas, matplotlib. Importable: radial_path(P,B_model,B0), run_model(P).
"""
import sys,os,json,re
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)
import numpy as np
import pandas as pd
from load_params import load_params
from stellar_atmos import ne_profile,emitted_frequency,mode_speed,B_radial_1D,B_label,temperature,T_setup,T_label
from drift_track import path_track,obs_from_settings
from ds_plots import plot_track_DS,plot_key,plot_path_profiles

#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/radial1D_DS_model_inputs.py, holds every setting and the parameter guide.
#     Copy it for other setups; settings a copy leaves out keep the values in inputs/.
#     An unknown name stops the run. A path on the command line replaces it:
#     python radial1D_DS_model.py my_settings.py
param_file='inputs/radial1D_DS_model_inputs.py'
#############################################################################

def radial_path(h_min,h_max,dh,cos_theta,direction,Rstar_Mm):
	"""Heights [R*] in the order of motion and the strand coordinate s = R* |h-h_0| / cos(theta) [Mm]."""
	if not 0<cos_theta<=1:raise ValueError('cos_theta must satisfy 0 < cos_theta <= 1.')
	h=np.arange(h_min,h_max+0.5*dh,dh)
	if direction=='down':h=h[::-1]
	elif direction!='up':raise ValueError("direction must be 'down' or 'up'.")
	return h,Rstar_Mm*np.abs(h-h[0])/cos_theta

def run_model(P):
	"""Tracks for every (B model, B0) of settings P; saves the outputs. Returns list of (label, track)."""
	os.makedirs(P['outdir'],exist_ok=True);tag=os.path.join(P['outdir'],P['out_tag']);obs=obs_from_settings(P)
	star=dict(Mstar=P['Mstar'],Rstar=P['Rstar'],mu=P['mu']);skw=dict(mu=P['mu'],mu_e=P['mu_e'],rho_ratio=P['rho_ratio'],B_ratio=P['B_ratio'],eta=P['eta'])
	Rmm=P['Rstar']*695.7;h,s=radial_path(P['h_min'],P['h_max'],P['dh'],P['cos_theta'],P['direction'],Rmm)
	Tf=T_setup(P);Th=temperature(h,P['T_MK'],Tf);TM=P['T_MK'] if Tf is None else 'user'
	ne=ne_profile(h,P['T_MK'],P['n0'],P['ppf'],**star,T_func=Tf)
	ns=P['nu_start'] if P['nu_start'] is not None else obs['nu_start']
	nE=P['nu_end'] if P['nu_end'] is not None else (obs['nu_end'] if P['show_obs'] else None)
	t0=P['t_start'] if P['t_start'] is not None else obs['t_start']
	tracks=[];paths=[];rows=[];summ={}
	for bm in P['B_models']:
		for B0 in ([None] if bm=='user' else P['B0_list']):  # 'user': B_user(h) as written, B0_list not used
			B=B_radial_1D(bm,h,B0,P['L_B'],P['alpha'],P['open_closed_ratio'],P['multipole_coeff'],P['B_user']);nu=emitted_frequency(ne,B,P['relation'],P['harmonic'])
			v=mode_speed(P['mode'],B,ne,Th,const_v=P['const_speed'],**skw)
			tr=path_track(s,nu,v,ns,nE,t0,P['nu_ref'],extra=dict(h=h,ne=ne,B=B,T=Th))
			lab=B_label(bm,P['L_B'],P['alpha'],P['open_closed_ratio'])+('' if B0 is None else ' B0=%g G'%B0)
			if tr is None:print('Skipping %s: the emitted frequency (%.0f-%.0f MHz) never spans %s-%s MHz.'%(lab,nu.min(),nu.max(),ns,nE));continue
			tracks.append((lab,tr));paths.append(dict(h=h,s=s,ne=ne,B=B,T=Th,v=v));rows.append(pd.DataFrame(dict(model=lab,t_s=tr['t'],nu_MHz=tr['nu'],s_Mm=tr['s'],h_Rstar=tr['h'],ne_cm3=tr['ne'],B_G=tr['B'],T_MK=tr['T'],v_Mm_s=tr['v'])))
			summ[lab]=dict(h_start_Rstar=float(tr['h'][0]),h_end_Rstar=float(tr['h'][-1]),duration_s=tr['duration'],mean_drift_MHz_s=tr['mean_drift'],beta=tr['beta'],
				path_Mm=float(tr['s'][-1]),T_range_MK=[float(tr['T'].min()),float(tr['T'].max())],v_med_Mm_s=float(np.median(tr['v'])),v_radial_med_Mm_s=float(np.median(tr['v'])*P['cos_theta']))
	if not tracks:raise RuntimeError('No track spans the requested band.')
	ttl=(f"{P['star_name']}: 1D radial model, {P['mode']} progenitor"+(f" ({P['const_speed']:g} Mm/s)" if P['mode']=='constant' else '')+f", cos$\\theta$={P['cos_theta']:g}, {P['direction']}; {P['harmonic']:g}x{P['relation']}\n"
		f"{T_label(TM,Th)} (h={P['h_min']:g}-{P['h_max']:g}), $n_{{e,0}}$={P['n0']:.2e} cm$^{{-3}}$, AR fraction {P['ppf']:g}")
	plot_track_DS(tracks,obs if P['show_obs'] else None,tag+'_DS.png',ttl,P['ridge_fwhm_s'])
	for (lab,tr),pth in zip(tracks,paths):
		d=os.path.join(P['outdir'],re.sub(r'[^\w.]+','_',lab).strip('_')) if len(tracks)>1 else P['outdir'];os.makedirs(d,exist_ok=True);o=os.path.join(d,P['out_tag'])  # several B models / B0: one subfolder each
		if len(tracks)>1:plot_track_DS([(lab,tr)],obs if P['show_obs'] else None,o+'_DS.png',ttl+'; '+lab,P['ridge_fwhm_s'])
		plot_key(pth,tr,obs if P['show_obs'] else None,o+'_key.png',ttl+'; '+lab,P['harmonic'],P['relation'],skw,P['mode'])
		if P['extra_plots']:plot_path_profiles(tr,P['T_MK'],o+'_profiles.png',ttl+'; '+lab,skw,Rmm)
	pd.concat(rows).to_csv(tag+'_tracks.csv',index=False)
	json.dump(dict(settings={k:P[k] for k in P},tracks=summ),open(tag+'_summary.json','w'),indent=1,default=str)
	print(json.dumps(summ,indent=1));print('Saved in',os.path.abspath(P['outdir']))
	return tracks

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	P=load_params(_here/'inputs'/'radial1D_DS_model_inputs.py',_pf);print('Settings:',_pf)
	if str(P['basedir']).startswith('/path/to'):raise ValueError('Set basedir in the parameter file first.')
	cwd=os.getcwd();os.chdir(P['basedir'])
	try:run_model(P)
	finally:os.chdir(cwd)
