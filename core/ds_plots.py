"""Figures shared by the 1D and 3D dynamic-spectrum models.

Importable:
	plot_track_DS(tracks,obs,savepath,title,...)      : t-nu tracks over the observed burst drift + synthetic dynamic spectrum
	plot_key(path,tr,obs,savepath,title,...)          : KEY FIGURE: nu_p, nu_B, nu_UH; |B|, n_e; progenitor vs V_a, V_fast, C_s
	                                                    (all vs s, with h on the top axis) and the t-nu track
	plot_path_profiles(tr,T_MK,savepath,title,...)    : h, n_e, |B|, T, speeds and frequencies along the progenitor path
	plot_speeds_mach(fit,mode,T_MK,savepath,...)      : speed the observed burst drift needs vs MHD speeds, fast Mach number
	plot_radial_diagnostics(h,ne,B1,B0lo,B0hi,h_band,obs,savepath,savepath_UH,title,field_label,Rstar_Mm,harmonic)
	                                                  : n_e, |B|, nu_p, nu_B, nu_UH, ratios and gradients vs radial height
"""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from plot_style import fonts,FS,finish
from matplotlib import ticker as mticker
from stellar_atmos import mode_speed,nu_p,gyro_MHz_G
from drift_track import observed_t,observed_sigma

@fonts
def plot_track_DS(tracks,obs,savepath,title='',ridge_fwhm_s=6.0,show_fit=True):
	"""tracks: list of (label, track dict from path_track; optional bool array seen = points the observer receives,
	unseen parts drawn faint and left out of the synthetic spectrum). obs: observed burst-drift dict or None.
	Left: t-nu tracks with their power-law fits, the observed drift (orange dashed) and its beta band (grey). Right: synthetic dynamic spectrum
	(grey scale: at each frequency a Gaussian in time of FWHM ridge_fwhm_s around the track, peak 1, arbitrary units),
	observed drift orange dashed and its +-sigma_t orange dotted if obs."""
	fig,ax=plt.subplots(1,2,figsize=(14,5.6));a,b=ax
	ends=[f(t['nu']) for _,t in tracks for f in (np.min,np.max)]+([obs['nu_start'],obs['nu_end']] if obs else []);lo,hi=min(ends),max(ends)
	nu=np.linspace(lo,hi,300);tmax=max(t['t'][-1] for _,t in tracks);tmin=min(t['t'][0] for _,t in tracks)
	if obs:
		no=np.linspace(min(obs['nu_start'],obs['nu_end']),max(obs['nu_start'],obs['nu_end']),300)
		tl,th=observed_t(no,obs,obs['beta']-obs['beta_err']),observed_t(no,obs,obs['beta']+obs['beta_err'])
		a.fill_betweenx(no,np.minimum(tl,th),np.maximum(tl,th),color='0.85')
		a.plot(observed_t(no,obs),no,'--',color='darkorange',lw=2,label=r'Observed drift: $\beta=%.2f\pm%.2f$'%(obs['beta'],obs['beta_err']));sg=observed_sigma(no,obs)
		ends=np.r_[tl,th,observed_t(no,obs)-sg,observed_t(no,obs)+sg];tmax=max(tmax,ends.max());tmin=min(tmin,ends.min())  # both panels span the whole observed band
	for i,(lab,t) in enumerate(tracks):
		sn=np.asarray(t.get('seen',np.ones(len(t['t']),bool)),bool)  # 'seen': track points the observer receives (3D: occultation + beaming)
		if not sn.all():a.plot(t['t'],t['nu'],color='C%d'%i,lw=1,alpha=0.35,label=lab+': not seen (occulted or beamed away)')
		a.plot(t['t'],np.where(sn,t['nu'],np.nan),lw=2.2,color='C%d'%i,label=lab+': '+r'$\beta$=%.2f,'%t['beta']+'\n'+r'$\langle\dot\nu\rangle$=%.2f MHz/s'%t['mean_drift'])
		if show_fit and np.isfinite(t['beta']):
			z=(t['t']-t['beta_C'])/t['beta_A'];g=z>0
			a.plot(t['t'][g],t['nu_ref']*z[g]**(1/t['beta']),':',color='C%d'%i,lw=1.3)
	a.scatter([tracks[0][1]['t'][0]],[tracks[0][1]['nu'][0]],zorder=5,c='k',s=20)
	a.set_xlabel('Time, $t$ (s)');a.set_ylabel(r'$\nu_{\rm obs}$ (MHz)');a.set_ylim(lo,hi);a.grid(alpha=0.3)
	a.legend(loc='best');a.set_title('Tracks (dotted: power-law fits)')
	pad=0.08*(tmax-tmin);tt=np.linspace(tmin-pad,tmax+pad,600);TT,NN=np.meshgrid(tt,nu)
	img=np.zeros_like(TT)
	for _,t in tracks:
		o=np.argsort(t['nu']);tc=np.interp(nu,t['nu'][o],t['t'][o],left=np.nan,right=np.nan)
		if 'seen' in t:tc[np.interp(nu,t['nu'][o],np.asarray(t['seen'],float)[o])<0.5]=np.nan
		img=np.fmax(img,np.nan_to_num(np.exp(-4*np.log(2)*((TT-tc[:,None])/ridge_fwhm_s)**2)))
	b.pcolormesh(tt,nu,img,cmap='Greys',vmin=0,vmax=1.15,shading='auto')
	if not img.any():b.text(0.5,0.5,'no emission reaches the observer\n(occulted or beamed away)',color='k',ha='center',va='center',transform=b.transAxes,fontsize=FS['annot'])
	a.set_xlim(tt[0],tt[-1]);b.set_xlim(tt[0],tt[-1])
	if obs:
		b.plot(observed_t(no,obs),no,'--',color='darkorange',lw=1.5,label='observed drift')
		b.plot(observed_t(no,obs)-sg,no,':',color='darkorange',lw=2,label=r'observed $\pm\sigma_t$');b.plot(observed_t(no,obs)+sg,no,':',color='darkorange',lw=2)
		b.legend(loc='upper left')
	b.set_xlabel('Time, $t$ (s)');b.set_ylabel(r'$\nu_{\rm obs}$ (MHz)');b.set_title('Synthetic dynamic spectrum (burst drift FWHM %g s)'%ridge_fwhm_s)
	fig.suptitle(title);finish(fig);fig.savefig(savepath,dpi=140);plt.close(fig)

def _htk(h,s2h,h2s,s,n=5,gap=0.12):
	"""Ticks for the top h axis: nice h values, dropped when closer than gap (fraction of the s range) to the last kept one."""
	c=mticker.MaxNLocator(n).tick_values(h.min(),h.max());c=c[(c>=h.min())&(c<=h.max())];kept=[]
	for t in sorted(c,key=lambda t:h2s(t)):
		if not kept or abs(h2s(t)-h2s(kept[-1]))>gap*np.ptp(s):kept.append(t)
	return kept

@fonts
def plot_key(path,tr,obs,savepath,title='',harmonic=1.0,relation='nup',speed_kw=None,prog_label='progenitor',B_range=None):
	"""Key figure along the whole progenitor path, x = path coordinate s [Mm] (bottom) and radial height h [R*] (top);
	h(s) must be monotonic (true for both 3D loop legs and the 1D strand). The emitting part (the track) is shaded.
	(a) nu_p, nu_B, nu_UH and the emitted frequency harmonic x relation, with the observed band;
	(b) n_e (left axis) and |B| (right axis); (c) progenitor speed with V_a, V_fast = sqrt(V_a^2+C_s^2) and C_s; (d) t-nu track over the observed burst drift.
	path: dict h [R*], s [Mm], ne [cm^-3], B [G], T [MK] (array or scalar), v [Mm/s] in the order of motion.
	tr: track dict from path_track, carrying h (optional bool 'seen'). obs: observed burst-drift dict or None. Saves savepath.
	B_range=(B0_lo, B0_hi): path['B'] is |B| for B0 = 1 and B is not constrained (constant speed with nu_p): every
	B-dependent curve (nu_B, nu_UH, |B|, V_a, V_fast) is drawn as a band over that B0 range."""
	kw=dict(mu=0.60,mu_e=1.18);kw.update(speed_kw or {})
	h,s,ne,B=(np.asarray(path[k],float) for k in ('h','s','ne','B'));T=np.broadcast_to(np.asarray(path['T'],float),h.shape)
	R=np.array(B_range if B_range else (1.0,1.0),float)[:,None]  # B0 scale(s): one curve, or a band over the B0 range
	fp=nu_p(ne);fB=gyro_MHz_G*np.abs(B)*R;fU=np.sqrt(fp**2+fB**2);fe=harmonic*{'nup':fp,'nuB':fB[0],'nuUH':fU[0]}[relation]
	va=mode_speed('alfven',B*R,ne,T,**kw);cs=mode_speed('fast',0*B,ne,T,**kw);oh,os_=np.argsort(h),np.argsort(s)
	def cv(ax,x,y,fmt,label,**k):  # line, or band between the B0 limits
		if B_range:ax.fill_between(x,y[0],y[1],color=k.get('color',fmt[0] if fmt[0] in 'bmkr' else 'C1'),alpha=0.3,lw=0,label=label+' ($B_0$ %.0f-%.0f G)'%tuple(B_range))
		else:ax.plot(x,y[0],fmt,label=label,**k)
	h2s=lambda x:np.interp(x,h[oh],s[oh]);s2h=lambda x:np.interp(x,s[os_],h[os_]);sb=(h2s(tr['h'][0]),h2s(tr['h'][-1]))  # track s starts at 0 (path_track): place the span by height
	fig,ax=plt.subplots(2,2,figsize=(15,11));a,b,c,d=ax.ravel()
	a.plot(s,fp,'k',lw=2,label=r'$\nu_p$');cv(a,s,fB,'b',r'$\nu_B$',lw=2);cv(a,s,fU,'m--',r'$\nu_{\rm UH}$',lw=1.6)
	if harmonic!=1 or relation!='nup':a.plot(s,fe,'r',lw=1.2,label=r'emitted: %g$\times\nu_{%s}$'%(harmonic,relation[2:]))
	if obs:a.axhspan(min(obs['nu_start'],obs['nu_end']),max(obs['nu_start'],obs['nu_end']),color='r',alpha=0.12,label='Obs. band')
	a.set_yscale('log');a.set_ylabel('Frequency (MHz)');a.set_title('(a) Characteristic frequencies',fontsize=FS['label'],pad=12)
	b.semilogy(s,ne,'k',lw=2,label='$n_e$');b.set_ylabel('$n_e$ (cm$^{-3}$)');bt=b.twinx();cv(bt,s,np.abs(B)*R,'b','|B|',lw=2);bt.set_yscale('log');bt.set_ylabel('|B| (G)',color='b');bt.tick_params(axis='y',colors='b')
	sp=b.axvspan(*sb,color='0.85',zorder=0,label='emitting segment');b.legend(handles=b.lines+bt.lines+bt.collections+[sp],loc='upper center',fontsize=FS['tick']);b.set_title('(b) Field and density',fontsize=FS['label'],pad=12)
	c.semilogy(s,path['v'],'k',lw=3,label='progenitor');cv(c,s,va,'-.','$V_a$',lw=1.5,color='C1');c.semilogy(s,cs,'C2:',lw=1.5,label='$C_s$')
	cv(c,s,np.sqrt(va**2+cs**2),'--',r'$V_{\rm fast}$',color='deepskyblue',lw=2);c.set_ylabel('Speed along strand (Mm/s)');c.set_title('(c) Progenitor and MHD speeds',fontsize=FS['label'],pad=12)
	for p in (a,b,c):
		if p is not b:p.axvspan(*sb,color='0.85',zorder=0)
		p.set_xlabel('Path coordinate s (Mm)');p.grid(alpha=0.25)
		p.set_xlim(s.min(),s.max());sx=p.secondary_xaxis('top',functions=(s2h,h2s));sx.set_xlabel('Radial height h (R$_\\star$)');sx.set_xticks(_htk(h,s2h,h2s,s))
	a.legend(loc='lower left',fontsize=FS['tick']);c.legend(loc='upper left',fontsize=FS['tick'])
	if obs:
		no=np.linspace(min(obs['nu_start'],obs['nu_end']),max(obs['nu_start'],obs['nu_end']),300);tl,th=observed_t(no,obs,obs['beta']-obs['beta_err']),observed_t(no,obs,obs['beta']+obs['beta_err'])
		d.fill_betweenx(no,np.minimum(tl,th),np.maximum(tl,th),color='0.85',label=r'Obs. $\beta=%.2f\pm%.2f$'%(obs['beta'],obs['beta_err']));d.plot(observed_t(no,obs),no,'k--',lw=2,label='Obs. power law')
	sn=np.asarray(tr.get('seen',np.ones(len(tr['t']),bool)),bool)
	if not sn.all():d.plot(tr['t'],tr['nu'],color='C0',lw=1,alpha=0.35,label='behind the star')
	d.plot(tr['t'],np.where(sn,tr['nu'],np.nan),'C0',lw=2.5,label=prog_label+r': $\beta$=%.2f, $\langle\dot\nu\rangle$=%.2f MHz/s'%(tr['beta'],tr['mean_drift']))
	d.set_xlabel('Time t (s)');d.set_ylabel(r'$\nu_{\rm obs}$ (MHz)');d.grid(alpha=0.25);d.legend(fontsize=FS['tick']);d.set_title('(d) Dynamic spectrum',fontsize=FS['label'])
	fig.suptitle(title);finish(fig);fig.savefig(savepath,dpi=130);plt.close(fig)

@fonts
def plot_path_profiles(tr,T_MK,savepath,title='',speed_kw=None,Rstar_Mm=0.96*695.7):
	"""Profiles along the progenitor path of a track (needs extra arrays h, ne, B; uses tr['T'] if present, else T_MK)."""
	kw=dict(mu=0.60,mu_e=1.18);kw.update(speed_kw or {})
	s=tr['s'];T=tr['T'] if 'T' in tr else np.full(len(s),float(T_MK));fig,ax=plt.subplots(2,2,figsize=(12,8));a,b,c,d=ax.ravel()
	a.plot(s,tr['h'],'k');a.set_ylabel('h (R$_\\star$)');a.set_title('(a) Radial height along the path');at=a.twinx();at.plot(s,tr['t'],'C3');at.set_ylabel('t (s)',color='C3')
	b.semilogy(s,tr['ne'],'k',label='$n_e$ (cm$^{-3}$)');b.semilogy(s,tr['B'],'b',label='|B| (G)');b.semilogy(s,T,'C3',label='T (MK)');b.legend();b.set_title('(b) Density, field and temperature')
	va=mode_speed('alfven',tr['B'],tr['ne'],T,**kw);cs=mode_speed('fast',0*tr['B'],tr['ne'],T,**kw)
	c.semilogy(s,tr['v'],'k',lw=3,label='progenitor');c.semilogy(s,va,'C1-.',lw=1.5,label='$V_a$');c.semilogy(s,cs,'C2:',lw=1.5,label='$C_s$')
	c.semilogy(s,np.sqrt(va**2+cs**2),'--',color='deepskyblue',lw=2,label=r'$V_{\rm fast}$')  # dashed on top: visible even when the progenitor is the fast mode
	c.set_ylabel('Speed along strand (Mm/s)');c.legend();c.set_title('(c) Speeds')
	d.plot(s,nu_p(tr['ne']),'k',label=r'$\nu_p$');d.plot(s,gyro_MHz_G*tr['B'],'b',label=r'$\nu_B$');d.plot(s,tr['nu'],'r',lw=2,label=r'$\nu_{\rm obs}$')
	d.set_yscale('log');d.set_ylabel('MHz');d.legend();d.set_title('(d) Frequencies')
	for p in (a,b,c,d):p.set_xlabel('Path coordinate s (Mm)');p.grid(alpha=0.25)
	fig.suptitle(title);finish(fig);fig.savefig(savepath,dpi=130);plt.close(fig)

@fonts
def plot_speeds_mach(fit,mode,T_MK,savepath,speed_kw=None,B_range=None):
	"""Speed the observed burst drift needs along the strand vs MHD speeds at the best B0, and the fast Mach number
	at the best B0 with v_fast = sqrt(v_A^2+c_s^2) (solid) and max(v_A, c_s) (dashed), at B0_crit (solid) and at
	B0_crit_par (dashed).
	fit: fit_path_grid output with v_req (relation 'nup'). B_range=(B0_lo, B0_hi): B not constrained (constant-speed
	pick): the MHD speeds are bands over that B0 range and the Mach panel shows only the B0_crit curves."""
	kw=dict(mu=0.60,mu_e=1.18);kw.update(speed_kw or {})
	nu,ne,B1=fit['nu'],fit['ne'],fit['B1'];T_MK=fit.get('T',T_MK);R=np.array(B_range,float)[:,None] if B_range else np.array([[fit[mode]['B0']]]);B0=R[0,0];B=R*B1
	vf=mode_speed('fast',B,ne,T_MK,**kw);va=mode_speed('alfven',B,ne,T_MK,**kw);cs=mode_speed('fast',0*B1,ne,T_MK,**kw);vp=np.maximum(va,cs)
	fig,ax=plt.subplots(1,2,figsize=(15,6.2));a,b=ax
	def cv(y,ls,color,label,lw):
		if B_range:a.fill_between(nu,y[0],y[1],color=color,alpha=0.25,lw=0,label=label)
		else:a.plot(nu,y[0],ls,color=color,lw=lw,label=label)
	a.plot(nu,fit['v_req'],'k',lw=2.2,label='req. by the DS drift');cv(vf,'--','deepskyblue',r'$V_{\rm fast}=\sqrt{V_a^2+C_s^2}$',2);cv(vp,'-','navy',r'$V_{\rm fast,||}=\max(V_a,C_s)$',1);cv(va,'-.','C1','$V_a$',1.5)
	a.plot(nu,cs,'C2:',lw=1.5,label='$C_s$ (T=%s MK)'%('%g'%np.min(T_MK) if np.ptp(T_MK)==0 else '%.3g-%.3g'%(np.min(T_MK),np.max(T_MK))))
	if 'constant' in fit:a.axhline(fit['constant']['v_med'],color='C3',ls='-.',label='best constant driver')
	a.set_yscale('log');a.set_xlabel('Emission frequency (MHz)');a.set_ylabel('Speed along strand (Mm/s)');a.grid(alpha=0.3,which='both');a.legend(loc='upper left')
	a.set_title('Speeds on the emitting path (%s)'%('$B_0$ %.0f-%.0f G explored, B not constrained'%tuple(B_range) if B_range else '$B_0$=%.0f G, %s'%(B0,mode)))
	Bc,Bp=max(fit['B0_crit'],1e-3),max(fit.get('B0_crit_par',0),1e-3)
	for B0x,m_,ls,c,lab in ([] if B_range else [(B0,'fast','-','C0',' (best fit)'),(B0,'fast_par','--','C0',' (best fit)')])+[(Bc,'fast','-','C1',r'$B_{0,crit}$ = %.0f G'),(Bp,'fast_par','--','C2',r'$B_{0,crit,||}$ = %.0f G')]:
		b.plot(nu,fit['v_req']/mode_speed(m_,B0x*B1,ne,T_MK,**kw),ls=ls,color=c,lw=2,label=('$B_0$=%.0f G'%B0x+lab+(r', $V_{\rm fast}$' if m_=='fast' else r', $V_{\rm fast,||}$')) if lab==' (best fit)' else lab%B0x)
	b.axhline(1,color='k',lw=1);b.set_xlabel('Emission frequency (MHz)');b.set_ylabel(r'$M_f=v_{req}/v_{fast}$');b.grid(alpha=0.3);b.legend(loc='upper right')
	fig.text(0.5,0.995,r'Note: $B_{0,crit}$ ($B_{0,crit,||}$) is the largest $B_0$ at which $M_f\geq1$ everywhere in the observing band,'+'\n'+r'with $V_{\rm fast}=\sqrt{V_a^2+C_s^2}$ (solid) or $V_{\rm fast,||}=\max(V_a,C_s)$, along B (dashed).',
		ha='center',va='top',fontsize=FS['annot'],color='0.35')
	b.set_title('Fast-mode Mach number of the drift source');finish(fig,rect=(0,0,1,0.92));fig.savefig(savepath,dpi=140);plt.close(fig)

@fonts
def plot_radial_diagnostics(h,ne,B1,B0lo,B0hi,h_band,obs,savepath,savepath_UH,title,field_label='loop',Rstar_Mm=0.96*695.7,harmonic=1):
	"""Radial-height diagnostics of a path (styled after stellar_nuB_nup_nuUH_driftrate.py). h [R*], ne, B1 (|B| at B0=1)
	on the path; the |B| band spans B0lo..B0hi; grey span h_band = heights emitting the observed band. Saves two PNGs."""
	h,o=np.unique(np.clip(h,0,None),return_index=True);ne=ne[o];B1=B1[o];Blo,Bhi=B0lo*B1,B0hi*B1
	nup=nu_p(ne);nuBlo,nuBhi=gyro_MHz_G*Blo,gyro_MHz_G*Bhi;nuUHlo,nuUHhi=np.hypot(nup,nuBlo),np.hypot(nup,nuBhi)
	grad=lambda y:np.gradient(y,h*Rstar_Mm);dnup,dBlo,dBhi,dUHlo,dUHhi=map(grad,(nup,nuBlo,nuBhi,nuUHlo,nuUHhi))
	h1,h2=sorted(h_band);DIP=dict(color='b',hatch='++',alpha=0.25);olo,ohi=sorted([obs['nu_start'],obs['nu_end']]);hmax=h[-1]
	ticks=np.array([0,0.1,0.25,0.5,1,1.5,2,2.5,3,4,5]);ticks=ticks[ticks<=hmax];tick_h=np.linspace(0,hmax,5);tick_nup=np.interp(tick_h,h,nup)
	def hax(ax,xl=False):
		ax.set_xscale('function',functions=(np.sqrt,np.square));ax.set_xticks(ticks);ax.xaxis.set_major_formatter(mticker.FormatStrFormatter('%g'));ax.set_xlim(0,hmax)
		ax.axvspan(h1,h2,color='0.6',alpha=0.25,lw=0)
		if xl:ax.set_xlabel(r'Radial height above photosphere, $h/R_\star$')
		ax.tick_params();ax.grid(alpha=0.2)
	def fscale(ax,ymax):
		ax.set_yscale('function',functions=(lambda v:np.sqrt(np.maximum(v,0.0)),np.square));ax.set_ylim(0,1.05*ymax)
		ax.set_yticks([t for t in [0,100,250,500,850,1500,2500,3500,5000] if t<=1.05*ymax])
	def topax(ax,lab=True):
		t=ax.twiny();t.set_xscale('function',functions=(np.sqrt,np.square));t.set_xlim(0,hmax);t.set_xticks(tick_h);t.set_xticklabels(['%.0f'%v for v in tick_nup])
		if lab:t.set_xlabel(r'$\nu_p(h)$ (MHz)')
		t.tick_params()
	fig=plt.figure(figsize=(10.5,8.4));ax=fig.add_subplot(221);ax1=fig.add_subplot(223,sharex=ax);ax2=fig.add_subplot(222,sharex=ax);ax3=fig.add_subplot(224,sharex=ax)
	ax.plot(h,ne/1e9,'k',label=r'$n_e$');ax.set_ylabel(r'$n_e$ ($10^9$ cm$^{-3}$)')
	axb=ax.twinx();axb.fill_between(h,Blo,Bhi,label='|B|: '+field_label,**DIP);axb.set_ylabel('|B| (G)')
	ax.legend(handles=list(ax.lines)+list(axb.collections),loc='upper right');ax.set_title('(a) Density and |B| along the path')
	ax1.plot(h,nup,'k',label=r'$\nu_p$');ax1.fill_between(h,nuBlo,nuBhi,label=r'$\nu_B$: '+field_label,**DIP)
	ax1.fill_between(h,olo,ohi,color='r',alpha=0.25,hatch='/',label=r'$\nu_{\rm obs}$');ax1.fill_between(h,olo/3,ohi/3,color='olive',alpha=0.25,hatch='\\',label=r'$\nu_{\rm obs}/3$')
	fscale(ax1,max(nup.max(),nuBhi.max(),ohi));ax1.set_ylabel(r'$\nu$ (MHz)');ax1.legend(ncol=2);ax1.set_title(r'(b) Plasma, gyro and observing $\nu(h)$')
	ax2.fill_between(h,nup/nuBhi,nup/nuBlo,**DIP);ax2.fill_between(h,nup/ohi,nup/olo,color='r',hatch='/',alpha=0.25);ax2.fill_between(h,3*nup/ohi,3*nup/olo,color='olive',hatch='\\',alpha=0.25)
	for v,ls in [(3,'-'),(0.3,'--'),(1.3,':')]:ax2.axhline(v,color='k',ls=ls,label=r'$\nu_p/\nu$ = %g'%v)
	ax2.axhline(1,color='g',label=r'$\nu_p/\nu$ = 1');ax2.set_ylim(0,5);ax2.set_ylabel(r'$\nu_p/\nu$');ax2.legend(loc='upper right',ncol=2);ax2.set_title('(c) Frequency ratios')
	ax3.plot(h,dnup,'k',label=r'$\nabla_h\nu_p$');ax3.fill_between(h,np.minimum(dBlo,dBhi),np.maximum(dBlo,dBhi),label=r'$\nabla_h\nu_B$: '+field_label,**DIP)
	ax3.set_yscale('symlog',linthresh=0.01);ax3.set_ylabel(r'$\nabla_h\nu$ (MHz/Mm)');ax3.legend();ax3.set_title('(d) Radial frequency gradients')
	for p in (ax,ax1,ax2,ax3):hax(p,xl=p in (ax1,ax3))
	topax(ax2);topax(ax3,False);fig.suptitle(title);finish(fig);fig.savefig(savepath,dpi=130);plt.close(fig)
	fig=plt.figure(figsize=(10.5,4.9));a=fig.add_subplot(121);b=fig.add_subplot(122,sharex=a)
	a.plot(h,nup,'k',label=r'$\nu_p$');a.fill_between(h,nuUHlo,nuUHhi,label=r'$\nu_{\rm UH}$: '+field_label,**DIP)
	a.fill_between(h,olo,ohi,color='r',alpha=0.25,hatch='/',label=r'$\nu_{\rm obs}$');a.fill_between(h,olo/2,ohi/2,color='olive',alpha=0.25,hatch='\\',label=r'$\nu_{\rm obs}/2$')
	fscale(a,max(nuUHhi.max(),ohi));a.set_ylabel(r'$\nu$ (MHz)');a.legend(ncol=2);a.set_title(r'(a) Plasma, upper-hybrid and observing $\nu(h)$')
	b.plot(h,dnup,'k',label=r'$\nabla_h\nu_p$');b.fill_between(h,np.minimum(dUHlo,dUHhi),np.maximum(dUHlo,dUHhi),label=r'$\nabla_h\nu_{\rm UH}$: '+field_label,**DIP)
	b.set_yscale('symlog',linthresh=0.01);b.set_ylabel(r'$\nabla_h\nu$ (MHz/Mm)');b.legend();b.set_title('(b) Radial frequency gradients')
	for p in (a,b):hax(p,xl=True)
	topax(b);fig.suptitle('Upper-hybrid diagnostics - '+title.split('\n')[0]);finish(fig);fig.savefig(savepath_UH,dpi=130);plt.close(fig)
