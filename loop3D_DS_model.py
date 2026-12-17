"""3D loop dynamic-spectrum model: one loop on the stellar sphere, one progenitor, its frequency-time track.

Builds a magnetic loop at an AR (lat, lon, tilt, footpoint separation, aspect) with a 'dipole' or 'VCA3' field, a
field line of the user's field ('user') or a strand of an open flux tube ('open') (core/loop3d.py), fills it with the isothermal hydrostatic n_e(h) and lets a progenitor run along the strand
(apex -> footpoint or footpoint -> apex) at a constant speed or a local MHD speed. The emitted frequency
harmonic x (nu_p | nu_B | nu_UH) along the strand and t = integral ds/v give the track, compared with the
observed power-law burst drift t = C + A (nu/nu_ref)^beta.

Saves in basedir/outdir: <tag>_DS.png (track + synthetic dynamic spectrum), <tag>_emiss-reg_3D.png and <tag>_emiss-reg_2Dproj.png (emission region in 3D, and on the observer
views), <tag>_Bfield.png (field lines of the model, field_lines > 0), <tag>_profiles.png (h, n_e, |B|, speeds, frequencies along the path), <tag>_radial.png/_radial_UH.png,
<tag>_track.csv and <tag>_summary.json.
Settings: a parameter file (param_file below); defaults and guide in inputs/loop3D_DS_model_inputs.py.
Requires numpy, scipy, pandas, matplotlib. Importable: run_model(P) (P: settings dict).
"""
import sys,os,json
from pathlib import Path
_core=str(Path(__file__).resolve().parent/'core')
if _core not in sys.path:sys.path.insert(0,_core)
import numpy as np
import pandas as pd
from load_params import load_params
from stellar_atmos import ne_profile,emitted_frequency,mode_speed,temperature,T_setup,T_label
from drift_track import path_track,obs_from_settings
from loop3d import build_loop,loop_path,observability,beam_patterns,plot_loop3d,plot_field_structure
from ds_plots import plot_track_DS,plot_key,plot_path_profiles,plot_radial_diagnostics
import matplotlib.pyplot as plt

#################### INPUT ##################################################
# param_file: Python file of settings (name=value lines). The default,
#     inputs/loop3D_DS_model_inputs.py, holds every setting and the parameter guide.
#     Copy it for other setups; settings a copy leaves out keep the values in inputs/.
#     An unknown name stops the run. A path on the command line replaces it:
#     python loop3D_DS_model.py my_settings.py
param_file='inputs/loop3D_DS_model_inputs.py'
#############################################################################

def run_model(P):
	"""Build the loop and the track for settings P; save the outputs in P['outdir']. Returns (loop, track)."""
	os.makedirs(P['outdir'],exist_ok=True);tag=os.path.join(P['outdir'],P['out_tag'])
	star=dict(Mstar=P['Mstar'],Rstar=P['Rstar'],mu=P['mu']);skw=dict(mu=P['mu'],mu_e=P['mu_e'],rho_ratio=P['rho_ratio'],B_ratio=P['B_ratio'],eta=P['eta'])
	Rstar_Mm=P['Rstar']*695.7;obs=obs_from_settings(P)
	loop=build_loop(P['field_model'],P['lat_deg'],P['lon_deg'],P['tilt_deg'],P['diam'],P['aspect'],P['B0'],P['vca_depth'],P['vca_twist'],P['n_loop'],near_leg=P['direction'],view=(P['view_lat_deg'],P['view_lon_deg']),Bfuncs=(P['Br'],P['Bth'],P['Bph']),trace_ds=P['trace_ds'],strand=P['strand'],strand_seed=(P['strand_phi_deg'],P['strand_rho']),patch_frac=P['patch_frac'],n_sep_min=P['n_sep_min'],trace_rmax=P['trace_rmax'],open_diam_Mm=P['open_diam_Mm'],open_q=P['open_q'],open_strand=P['open_strand'],Rstar_Mm=Rstar_Mm)
	pa=loop_path(loop,P['direction'],Rstar_Mm)
	Tf=T_setup(P);Tp=temperature(pa['h'],P['T_MK'],Tf);TM=P['T_MK'] if Tf is None else 'user'
	ne=ne_profile(pa['h'],P['T_MK'],P['n0'],P['ppf'],**star,T_func=Tf);nu=emitted_frequency(ne,pa['Bmag'],P['relation'],P['harmonic'])
	v=mode_speed(P['mode'],pa['Bmag'],ne,Tp,const_v=P['const_speed'],**skw)
	ns=P['nu_start'] if P['nu_start'] is not None else obs['nu_start']
	ne_=P['nu_end'] if P['nu_end'] is not None else (obs['nu_end'] if P['show_obs'] else None)
	t0=P['t_start'] if P['t_start'] is not None else obs['t_start']
	tr=path_track(pa['s'],nu,v,ns,ne_,t0,P['nu_ref'],extra=dict(h=pa['h'],ne=ne,B=pa['Bmag'],T=Tp,idx=pa['idx']))
	if tr is None:raise RuntimeError('The emitted frequency along the path never spans %s-%s MHz (path: %.0f-%.0f MHz). Change n0, T, B0, the loop or the band.'%(ns,ne_,nu.min(),nu.max()))
	if P['field_model']=='open':
		geo=f"open tube at lat {P['lat_deg']:g}, lon {P['lon_deg']:g}: foot diam {P['open_diam_Mm']:g} Mm, A $\\propto$ r$^{{{P['open_q']:g}}}$, strand {loop['open_offset_Mm']:.3g} Mm from the axis"+(f" at $\\phi$={P['strand_phi_deg']:g}$^\\circ$" if P['strand']=='traced' else '')+f", to r={P['trace_rmax']:g} R$_\\star$, $B_0$={P['B0']:g} G"
	elif P['field_model']=='user':
		geo=f"user B(r,$\\theta$,$\\phi$) field line from lat {P['lat_deg']:g}, lon {P['lon_deg']:g} ("+(f"closed: sep {loop['diam']:.3g} R$_\\star$, aspect {loop['aspect']:.3g}" if loop['closed'] else f"open to r={P['trace_rmax']:g} R$_\\star$")+f"), $B_0$={P['B0']:g} G at the footpoint"
	else:
		fl=P['field_model']+(' (d=%.2f R$_\\star$, N$_{tw}$=%s, b=%.3g)'%(loop['depth'],'0.1/d' if P['vca_twist'] is None else '%g'%P['vca_twist'],loop['b']) if P['field_model']=='VCA3' else ' (dipole depth %.3f R$_\\star$)'%loop['depth'])
		geo=f"{fl}, AR lat {P['lat_deg']:g}, lon {P['lon_deg']:g}, tilt {P['tilt_deg']:g} deg (near leg), sep {P['diam']:g} R$_\\star$, aspect {loop['aspect']:.3g}{' (traced strand)' if P['field_model'] in ('dipole','VCA3') and P['strand']=='traced' else ''}, $B_0$={P['B0']:g} G"
	ttl=(f"{P['star_name']}: {geo}\n"
		f"{T_label(TM,Tp)}, $n_{{e,0}}$={P['n0']:.2e} cm$^{{-3}}$, AR fraction {P['ppf']:g}; {P['mode']} progenitor"+(f" ({P['const_speed']:g} Mm/s)" if P['mode']=='constant' else '')+f", {P['direction']}; {P['harmonic']:g}x{P['relation']}")
	ii=np.clip(np.rint(tr['idx']).astype(int),0,len(loop['h'])-1);bms=beam_patterns(P['beam_direction'],P['beam_deg']);ob=observability(loop['xyz'][ii],loop['tangent'][ii],P['view_lat_deg'],P['view_lon_deg'],P['beam_deg'] if bms else None)
	tr['seen']=ob['unocculted'];ei=tr['idx'][1:-1].astype(int)  # beaming is shown (_emiss-reg_2Dproj.png, obs_seg_frac), not applied to the synthetic DS
	if not tr['seen'].any():print('WARNING: the emitting segment is entirely behind the star; the synthetic DS is empty.')
	for b in bms:tr['obs_'+b]=ob[b]&tr['seen']
	plot_track_DS([(P['mode'],tr)],obs if P['show_obs'] else None,tag+'_DS.png',ttl,P['ridge_fwhm_s'])
	plt.close(plot_loop3d(loop,ei,P['view_lat_deg'],P['view_lon_deg'],ttl,tag+'_emiss-reg_2Dproj.png',beam_deg=P['beam_deg'],beams=bms,cam=P['cam_view'],savepath_3d=tag+'_emiss-reg_3D.png'))
	if P['field_lines']:plt.close(plot_field_structure(loop,P['field_lines'],P['view_lat_deg'],P['view_lon_deg'],ttl,tag+'_Bfield.png',cam=P['cam_view'],emit_idx=ei))
	plot_key(dict(h=pa['h'],s=pa['s'],ne=ne,B=pa['Bmag'],T=Tp,v=v),tr,obs if P['show_obs'] else None,tag+'_key.png',ttl,P['harmonic'],P['relation'],skw,P['mode'])
	if P['extra_plots']:
		plot_path_profiles(tr,P['T_MK'],tag+'_profiles.png',ttl,skw,Rstar_Mm)
		bnd=dict(nu_start=tr['nu'][0],nu_end=tr['nu'][-1])
		plot_radial_diagnostics(pa['h'],ne,pa['Bmag']/P['B0'],P['B0'],P['B0'],(tr['h'][0],tr['h'][-1]),bnd,tag+'_radial.png',tag+'_radial_UH.png',ttl,P['field_model'],Rstar_Mm,P['harmonic'])
	pd.DataFrame({k:tr[k] for k in ('t','nu','s','h','ne','B','T','v','seen','obs_par','obs_perp') if k in tr}).rename(columns=dict(t='t_s',nu='nu_MHz',s='s_Mm',h='h_Rstar',ne='ne_cm3',B='B_G',T='T_MK',v='v_Mm_s',seen='visible')).to_csv(tag+'_track.csv',index=False)
	summ=dict(settings={k:P[k] for k in P if k not in ('basedir',)},tilt_baseline_deg=float(loop['tilt_baseline']),T_path_range_MK=[float(tr['T'].min()),float(tr['T'].max())],loop_depth_Rstar=float(loop['depth']),loop_b=float(loop['b']) if np.isfinite(loop['b']) else None,
		apex_h_Rstar=float(loop['h'].max()),loop_length_Mm=float(loop['s'][-1]*Rstar_Mm),misalign_median_deg=float(np.median(loop['misalign'])),aspect_strand=float(loop['aspect']),strand=loop['strand'],Ntwist_strand=float(loop['Ntwist_strand']),
		duration_s=tr['duration'],mean_drift_MHz_s=tr['mean_drift'],beta=tr['beta'],h_start_Rstar=float(tr['h'][0]),h_end_Rstar=float(tr['h'][-1]),
		path_Mm=float(tr['s'][-1]),v_min_med_max_Mm_s=[float(f(tr['v'])) for f in (np.min,np.median,np.max)],B_range_G=[float(tr['B'].min()),float(tr['B'].max())],
		**{'emitting_obs_seg_frac'+('_'+b if b else ''):float((tr['obs_'+b] if b else tr['seen']).mean()) for b in [None]+bms},
		emitting_LOS_angle_med_deg=float(np.median(ob['los_deg'])),emitting_beam_angle_med_deg=float(np.median(ob['beam_angle_deg'])))
	json.dump(summ,open(tag+'_summary.json','w'),indent=1,default=str)
	print(json.dumps({k:v for k,v in summ.items() if k!='settings'},indent=1));print('Saved in',os.path.abspath(P['outdir']))
	return loop,tr

if __name__=='__main__':
	_here=Path(__file__).resolve().parent
	if len(sys.argv)>1:param_file=sys.argv[1]
	_pf=Path(param_file);_pf=(_pf if _pf.is_absolute() or _pf.exists() else _here/_pf).resolve()
	P=load_params(_here/'inputs'/'loop3D_DS_model_inputs.py',_pf);print('Settings:',_pf)
	if str(P['basedir']).startswith('/path/to'):raise ValueError('Set basedir in the parameter file first.')
	cwd=os.getcwd();os.chdir(P['basedir'])
	try:run_model(P)
	finally:os.chdir(cwd)
