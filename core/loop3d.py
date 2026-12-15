"""3D magnetic loops on a stellar sphere (Heliographic Stonyhurst axes) and their fields.

Coordinates: Cartesian in units of R*, x toward HGS (lat=0, lon=0) (the observer for view 0,0), z north.
An active region is placed by the centre of its footpoint baseline (lat, lon), the baseline tilt (angle from
+longitude toward +latitude) and the footpoint separation 'diam' (great-circle arc length / R*).
'aspect' = loop height / half footpoint separation (apex radius = cos(diam/2) + aspect sin(diam/2)).

Three field models (field_model):
* 'dipole': a buried point dipole, B = k/r^3 (2 cos(t) r_hat + sin(t) t_hat), under the AR centre with its
  moment m along the footpoint baseline (so the tilt orients m). Its depth is solved so that the dipole field
  line through both footpoints has the requested aspect; the loop IS that field line (misalignment 0).
  B0 = |B| at the footpoints.
* 'VCA3': two buried VCA3-NLFFF sources of opposite sign under the footpoints (Aschwanden 2019, Eqs. 18-21),
  depth d (default diam/2), twist b (None -> 0.1/d; 0 -> potential). The loop is the prescribed semi-elliptical
  strand of Stellar_3Dmod_Bne_library_builder.py filled with |B|; the strand-to-field misalignment is reported.
  B0 = VCA3 source strength.
* 'user': the user's field components Br(r,th,ph), Bth(r,th,ph), Bph(r,th,ph) [any units] in star-centred spherical
  coordinates: r [R*] from the centre (1 = surface), th = colatitude from the north (z) axis [rad], ph = longitude
  [rad] (same frame as lat/lon). The loop is the field line traced from the footpoint at (lat, lon) (RK4, step ds,
  started along the outward field) until it returns to r = 1 (closed) or reaches r_max (open); misalignment 0.
  diam, aspect and tilt are not used (the traced footpoint separation and aspect are reported).
  B0 = |B| at the starting footpoint (the field is scaled).

Importable: ar_basis, dipole_loop, vca3_loop, vca_source_field, vca3_field, near_leg_tilt, user_field, trace_field_line, build_loop, loop_path,
visibility, observability, plot_loop3d.
"""
import numpy as np
import matplotlib.pyplot as plt

def ar_basis(lat_deg,lon_deg,tilt_deg):
	"""Unit vectors: c (AR centre, radial), d (baseline direction), e_lon, e_lat."""
	la,lo,t=np.radians([lat_deg,lon_deg,tilt_deg])
	c=np.array([np.cos(la)*np.cos(lo),np.cos(la)*np.sin(lo),np.sin(la)])
	e_lon=np.array([-np.sin(lo),np.cos(lo),0.0]);e_lat=np.array([-np.sin(la)*np.cos(lo),-np.sin(la)*np.sin(lo),np.cos(la)])
	return c,np.cos(t)*e_lon+np.sin(t)*e_lat,e_lon,e_lat

def _check(diam,aspect):
	hs=0.5*diam
	if not 0<hs<np.pi/2:raise ValueError('diam must be between 0 and pi R*.')
	if np.cos(hs)+aspect*np.sin(hs)<=1:raise ValueError('aspect too small: apex below the surface (need aspect > tan(diam/4)).')
	return hs

def vca3_loop(lat_deg,lon_deg,tilt_deg,diam,aspect,n=3000):
	"""Semi-elliptical reference strand (N,3) from footpoint 1 to footpoint 2, and footpoints (2,3)."""
	hs=_check(diam,aspect);c,d,_,_=ar_basis(lat_deg,lon_deg,tilt_deg)
	th=np.linspace(np.pi,0.0,n);m=c*np.cos(hs);a=np.sin(hs)
	L=m[None,:]+a*np.cos(th)[:,None]*d[None,:]+a*aspect*np.sin(th)[:,None]*c[None,:]
	return L,np.array([m-d*a,m+d*a])

def _dipole_apex_radius(D,hs):
	"""Apex radius of the dipole field line through the footpoints for a dipole at depth D below the AR centre."""
	z=np.cos(hs)-1+D;r1=np.hypot(z,np.sin(hs))  # footpoint relative to the dipole: z along c, sin(hs) along baseline
	return 1-D+r1**3/z**2

def dipole_loop(lat_deg,lon_deg,tilt_deg,diam,aspect,n=3000):
	"""Dipole field line through both footpoints with the requested aspect.
	Returns loop (N,3) from footpoint 1 to 2 (uniform in arc length), footpoints (2,3), dipole position P,
	moment unit vector mhat and depth D [R*] below the surface at the AR centre."""
	hs=_check(diam,aspect);c,d,_,_=ar_basis(lat_deg,lon_deg,tilt_deg)
	R_ap=np.cos(hs)+aspect*np.sin(hs);lo,hi=1-np.cos(hs)+1e-9,0.999
	if _dipole_apex_radius(hi,hs)>R_ap:raise ValueError('aspect too small for a dipole buried above the stellar centre.')
	for _ in range(200):  # apex radius falls monotonically with depth
		D=0.5*(lo+hi);lo,hi=(D,hi) if _dipole_apex_radius(D,hs)>R_ap else (lo,D)
	D=0.5*(lo+hi);P=(1-D)*c;mhat=-d  # m antiparallel to baseline: polar angle from mhat < 90 deg at footpoint 1
	z=np.cos(hs)-1+D;r1=np.hypot(z,np.sin(hs));th1=np.arccos(np.sin(hs)/r1);Lsh=r1/np.sin(th1)**2
	th=np.linspace(th1,np.pi-th1,20*n);r=Lsh*np.sin(th)**2
	X=P[None,:]+r[:,None]*(np.cos(th)[:,None]*mhat[None,:]+np.sin(th)[:,None]*c[None,:])
	s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]);su=np.linspace(0,s[-1],n)
	X=np.column_stack([np.interp(su,s,X[:,k]) for k in range(3)])
	return X,np.array([X[0],X[-1]]),P,mhat,D

def dipole_field(pts,P,mhat,k=1.0):
	"""Point-dipole field (N,3): k [3(m.r)r - m]/r^3 = k/r^3 (2 cos t r_hat + sin t t_hat)."""
	rv=pts-P;r=np.linalg.norm(rv,axis=1);rh=rv/r[:,None]
	return k*(3*(rh@mhat)[:,None]*rh-mhat[None,:])/r[:,None]**3

def vca_source_field(points,src_pos,axis,B0,b,d):
	"""One buried VCA3-NLFFF source (Aschwanden 2019, Eqs. 18-21); returns B (N,3) [G].
	B_r = B0 (d/r)^2/D, B_phi = B0 (d/r)^2 b r sin(t)/D, B_theta = B0 (d/r)^2 b^2 r^2 sin^3(t)/(D cos t), D = 1+b^2r^2sin^2t."""
	axis=axis/np.linalg.norm(axis);rv=points-src_pos;r=np.linalg.norm(rv,axis=1)
	if np.any(r<=0):raise ValueError('A field point coincides with a buried VCA3 source.')
	rh=rv/r[:,None];ct=np.clip(rh@axis,-1,1);st=np.sqrt(np.clip(1-ct**2,0,None));den=1+b**2*r**2*st**2
	pref=B0*d**2/r**2;Br=pref/den;Bp=pref*b*r*st/den
	cs=np.where(np.abs(ct)>=1e-8,ct,np.where(ct>=0,1e-8,-1e-8));Bt=pref*b**2*r**2*st**3/(den*cs)
	ph=np.cross(axis[None,:],rh);n=np.linalg.norm(ph,axis=1)[:,None];ph=np.divide(ph,n,out=np.zeros_like(ph),where=n>1e-12)
	th=np.cross(rh,ph);n=np.linalg.norm(th,axis=1)[:,None];th=np.divide(th,n,out=np.zeros_like(th),where=n>1e-12)
	return Br[:,None]*rh+Bp[:,None]*ph+Bt[:,None]*th

def vca3_field(pts,feet,B0,b,depth):
	"""Two opposite VCA3 sources at depth under the footpoints; B (N,3) [G]."""
	B=np.zeros_like(pts)
	for p,pol in zip(feet,(1.0,-1.0)):
		ax=p/np.linalg.norm(p);B+=vca_source_field(pts,(np.linalg.norm(p)-depth)*ax,ax,pol*B0,b,depth)
	return B

def user_field(pts,Br,Bth,Bph):
	"""Cartesian field (N,3) at points pts (N,3) [R*] from the user's spherical components Br, Bth, Bph (r, th, ph)."""
	pts=np.atleast_2d(pts);r=np.linalg.norm(pts,axis=1);th=np.arccos(np.clip(pts[:,2]/r,-1,1));ph=np.arctan2(pts[:,1],pts[:,0])
	br,bt,bp=(np.broadcast_to(np.asarray(f(r,th,ph),dtype=float),r.shape) for f in (Br,Bth,Bph))
	ct,st,cp,sp=np.cos(th),np.sin(th),np.cos(ph),np.sin(ph)
	B=(br*st*cp+bt*ct*cp-bp*sp)[:,None]*[1,0,0]+(br*st*sp+bt*ct*sp+bp*cp)[:,None]*[0,1,0]+(br*ct-bt*st)[:,None]*[0,0,1]
	if not np.all(np.isfinite(B)):raise ValueError('Br, Bth, Bph must be finite along the traced field line.')
	return B

def trace_field_line(lat_deg,lon_deg,Bfuncs,ds=2e-3,r_max=5.0,n=3000):
	"""Field line of the user field Bfuncs=(Br,Bth,Bph) from the surface point (lat, lon), started along the outward
	field (RK4, step ds [R*]), until it returns to r=1 (closed) or reaches r_max (open).
	Returns X (n,3) from the starting footpoint, uniform in arc length, and closed (bool)."""
	c=ar_basis(lat_deg,lon_deg,0.0)[0];B=user_field(c,*Bfuncs)[0];br=B@c
	if not np.isfinite(br) or br==0:raise ValueError('user field: Br = 0 at the footpoint (lat %g, lon %g); no loop starts there.'%(lat_deg,lon_deg))
	sg=np.sign(br)
	def f(x):
		b=user_field(x,*Bfuncs)[0];nb=np.linalg.norm(b)
		if nb==0:raise ValueError('user field: |B| = 0 on the traced field line.')
		return sg*b/nb
	X=[c];x=c.copy();closed=False
	for _ in range(int(20*r_max/ds)):
		k1=f(x);k2=f(x+0.5*ds*k1);k3=f(x+0.5*ds*k2);k4=f(x+ds*k3);xn=x+ds*(k1+2*k2+2*k3+k4)/6;rn=np.linalg.norm(xn)
		if rn<1:  # back at the surface: end exactly on r=1
			r0=np.linalg.norm(x);xn=x+(xn-x)*(r0-1)/(r0-rn);X.append(xn/np.linalg.norm(xn));closed=True;break
		X.append(xn);x=xn
		if rn>=r_max:break
	else:raise ValueError('user field: the field line neither closed nor reached r_max within %d steps.'%int(20*r_max/ds))
	X=np.array(X)
	if len(X)<4:raise ValueError('user field: the traced field line is shorter than 3 steps; reduce trace_ds.')
	s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]);su=np.linspace(0,s[-1],n)
	return np.column_stack([np.interp(su,s,X[:,k]) for k in range(3)]),closed

def near_leg_tilt(lat_deg,lon_deg,tilt_deg,direction,view_lat_deg=0.0,view_lon_deg=0.0):
	"""Baseline angle that puts the progenitor's path on the loop leg nearer the observer.
	tilt_deg in [-90, 90] gives only the baseline axis (angle from the latitude circle toward north). 'down' runs
	apex -> footpoint 2 and 'up' runs footpoint 1 -> apex, so footpoint 2 ('down') or footpoint 1 ('up') is put on
	the observer's side: returns tilt_deg or tilt_deg+180. ('down': the source falls toward the observer;
	'up': it rises from the near footpoint, moving away from the observer toward the loop top.)"""
	if not -90<=tilt_deg<=90:raise ValueError('tilt must be within -90..90 deg (it sets the baseline axis; the near leg is chosen automatically).')
	_,d,_,_=ar_basis(lat_deg,lon_deg,tilt_deg);o=ar_basis(view_lat_deg,view_lon_deg,0.0)[0];k=o@d
	if direction not in ('down','up'):raise ValueError("direction must be 'down' or 'up'.")
	return tilt_deg+180.0 if (k<0 if direction=='down' else k>0) else tilt_deg

def build_loop(field_model,lat_deg,lon_deg,tilt_deg,diam,aspect,B0=1.0,depth=None,twist=None,n=3000,near_leg=None,view=(0.0,0.0),
	Bfuncs=None,trace_ds=2e-3,trace_rmax=5.0):
	"""Loop strand with its field. field_model 'dipole', 'VCA3' or 'user' (module docstring; 'user' needs
	Bfuncs=(Br,Bth,Bph) and ignores tilt, diam, aspect; near_leg then orders the traced line so the path runs on the
	leg nearer the observer, or, for an open line, from r_max down ('down') or up from the footpoint ('up')).
	trace_ds [R*], trace_rmax [R*]: tracing step and outer radius ('user').
	depth, twist: VCA3 only (None -> diam/2 and 0.1/depth). near_leg: None (tilt_deg used as given, 0-360) or the
	path direction 'down'/'up': then tilt_deg (-90..90) is the baseline axis and the footpoint order is chosen so the
	path runs on the leg nearer the observer at view = (lat, lon) (near_leg_tilt). Returns dict xyz (N,3), feet (2,3),
	s [R*], h [R*], B (N,3), Bmag, tangent, misalign [deg], depth, b, field_model, the inputs and tilt_baseline [deg]."""
	tb=tilt_deg if near_leg is None or field_model=='user' else near_leg_tilt(lat_deg,lon_deg,tilt_deg,near_leg,*view)
	closed=None
	if field_model=='user':
		X,closed=trace_field_line(lat_deg,lon_deg,Bfuncs,trace_ds,trace_rmax,n);B0n=np.linalg.norm(user_field(X[0],*Bfuncs)[0])
		if near_leg is not None:
			o=ar_basis(*view,0.0)[0]
			if closed and ((o@X[-1]<o@X[0]) if near_leg=='down' else (o@X[0]<o@X[-1])):X=X[::-1]
			if not closed and near_leg=='down':X=X[::-1]
		B=user_field(X,*Bfuncs)*B0/B0n;F=np.array([X[0],X[-1]]) if closed else X[[0 if near_leg!='down' else -1]]
		P=mh=None;D=b=tb=np.nan
		if closed:
			hs=0.5*np.arccos(np.clip(F[0]@F[1],-1,1));diam=2*hs;aspect=(np.linalg.norm(X,axis=1).max()-np.cos(hs))/np.sin(hs)
		else:diam=aspect=np.nan
	elif field_model=='dipole':
		X,F,P,mh,D=dipole_loop(lat_deg,lon_deg,tb,diam,aspect,n)
		B=dipole_field(X,P,mh);B*=B0/np.linalg.norm(B[0]);b=np.nan
	elif field_model=='VCA3':
		X,F=vca3_loop(lat_deg,lon_deg,tb,diam,aspect,n)
		D=0.5*diam if depth is None else float(depth);b=0.1/D if twist is None else float(twist)
		B=vca3_field(X,F,B0,b,D);P=mh=None
	else:raise ValueError("field_model must be 'dipole', 'VCA3' or 'user'.")
	s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))])
	tg=np.gradient(X,axis=0);tg/=np.linalg.norm(tg,axis=1)[:,None]
	Bm=np.linalg.norm(B,axis=1);mis=np.degrees(np.arccos(np.clip(np.abs(np.einsum('ij,ij->i',B,tg))/np.where(Bm>0,Bm,1),0,1)))
	return dict(field_model=field_model,xyz=X,feet=F,s=s,h=np.linalg.norm(X,axis=1)-1,B=B,Bmag=Bm,tangent=tg,misalign=mis,
		depth=D,b=b,B0=B0,dipole_pos=P,mhat=mh,lat=lat_deg,lon=lon_deg,tilt=tilt_deg,tilt_baseline=tb,diam=diam,aspect=aspect,closed=closed)

def loop_path(loop,direction='down',Rstar_Mm=0.96*695.7):
	"""Progenitor path on the loop. 'down': apex -> footpoint 2; 'up': footpoint 1 -> apex.
	Returns dict idx (loop indices in order of motion), s [Mm from the path start], h [R*], Bmag, xyz, tangent
	(unit vector along increasing index = the direction of motion for both directions)."""
	ia=int(np.argmax(loop['h']))
	if direction=='down':idx=np.arange(ia,len(loop['h']))
	elif direction=='up':idx=np.arange(0,ia+1)
	else:raise ValueError("direction must be 'down' or 'up'.")
	s=(loop['s'][idx]-loop['s'][idx[0]])*Rstar_Mm
	return dict(idx=idx,s=s,h=loop['h'][idx],Bmag=loop['Bmag'][idx],xyz=loop['xyz'][idx],tangent=loop['tangent'][idx])

def visibility(xyz,view_lat_deg=0.0,view_lon_deg=0.0,tangent=None):
	"""Observer at HGS (view_lat, view_lon), infinitely far. Returns visible mask (not behind the stellar disk)
	and, if tangent is given, the angle [deg] between the strand and the line of sight."""
	o,_,_,_=ar_basis(view_lat_deg,view_lon_deg,0.0);z=xyz@o
	vis=(z>=0)|(np.linalg.norm(xyz-z[:,None]*o[None,:],axis=1)>=1.0)
	return (vis,None) if tangent is None else (vis,np.degrees(np.arccos(np.clip(np.abs(tangent@o),0,1))))

def observability(xyz,motion,view_lat_deg=0.0,view_lon_deg=0.0,beam_deg=None):
	"""What an observer at HGS (view_lat, view_lon) receives from points xyz whose source moves along the unit
	vectors motion (loop['tangent'] for both 'down' and 'up' paths). Beaming is a DIAGNOSTIC, not a filter:
	with beam_deg [deg] it tests two emission patterns of half-width beam_deg, a cone along the motion (par: angle
	between motion and line of sight <= beam_deg) and a fan perpendicular to it (perp: |angle - 90| <= beam_deg).
	Returns dict unocculted (not behind the star), par, perp (None if beam_deg is None), los_deg (strand to line of
	sight, 0-90) and beam_angle_deg (motion to the direction of the observer, 0-180)."""
	o=ar_basis(view_lat_deg,view_lon_deg,0.0)[0];vis,los=visibility(xyz,view_lat_deg,view_lon_deg,motion)
	ang=np.degrees(np.arccos(np.clip(motion@o,-1,1)))
	par,perp=(None,None) if beam_deg is None else (ang<=beam_deg,np.abs(ang-90)<=beam_deg)
	return dict(unocculted=vis,par=par,perp=perp,los_deg=los,beam_angle_deg=ang)

def plot_loop3d(loop,emit_idx=None,view_lat_deg=0.0,view_lon_deg=0.0,title='',savepath=None,grid_step=15,beam_deg=None,cam=None):
	"""Left: 3D view from the camera direction cam = (lat, lon) [deg]; None places it between the observer and the AR,
	20 deg higher and at least 40 deg in longitude from the observer, so both the loop and the observer arrow show. Loop coloured by |B|; parts behind the star for this camera are faint and dashed, the emitting segment
	is outlined in red, the blue arrow points to the observer and the black arrow gives the direction of motion.
	Right: sky plane seen by the observer (+longitude right, north up): solid = visible, dashed = behind the star,
	open circles = hidden footpoints. With beam_deg, two sky panels colour the emitting segment by whether a beam
	along the motion (b) or perpendicular to it (c) reaches the observer (red) or misses (grey).
	emit_idx: loop indices of the emitting segment. Returns the figure; saves it if savepath."""
	from mpl_toolkits.mplot3d.art3d import Line3DCollection
	from matplotlib.lines import Line2D
	X=loop['xyz'];Bm=loop['Bmag'];F=loop['feet'];E=np.asarray([] if emit_idx is None else emit_idx,int)
	if cam is None:
		dl=(loop['lon']-view_lon_deg+180)%360-180;cam=(np.clip(0.5*(view_lat_deg+loop['lat'])+20,-89,89),view_lon_deg+dl/2-40*(1-abs(dl)/180))
	ce,ca=float(cam[0]),float(cam[1]);hid=lambda Y:~visibility(Y,ce,ca)[0]
	norm=plt.matplotlib.colors.LogNorm(max(Bm.min(),1e-3),Bm.max());cm=plt.get_cmap('viridis')
	fig=plt.figure(figsize=(14.5,6.4) if beam_deg is None else (21,6.6));a=fig.add_subplot(1,2 if beam_deg is None else 3,1,projection='3d');a.computed_zorder=False
	seg=lambda Y:np.stack([Y[:-1],Y[1:]],1);lc=lambda S,z,**k:a.add_collection3d(Line3DCollection(S,zorder=z,**k)) if len(S) else None
	gl=[];t=np.radians(np.linspace(-90,90,91));t2=np.radians(np.linspace(0,360,181))
	for lo in np.radians(np.arange(-180,180,grid_step)):gl.append(seg(np.c_[np.cos(t)*np.cos(lo),np.cos(t)*np.sin(lo),np.sin(t)]))
	for la in np.radians(np.arange(-90+grid_step,90,grid_step)):gl.append(seg(np.c_[np.cos(la)*np.cos(t2),np.cos(la)*np.sin(t2),np.full_like(t2,np.sin(la))]))
	G=np.concatenate(gl);gh=hid(G.mean(1)*1.0001)
	L=seg(X);lh=hid(L.mean(1));Lc=cm(norm(0.5*(Bm[:-1]+Bm[1:])));ee=np.zeros(len(L),bool)
	if len(E):ee[E.min():E.max()]=True
	# drawn back to front: far-side grid and hidden loop parts, the sphere, then the near side
	lc(G[gh],1,colors='0.7',lw=0.3,alpha=0.5);lc(L[ee&lh],2,colors='r',lw=4,alpha=0.15);lc(L[lh],3,colors=Lc[lh],lw=1.2,alpha=0.4,linestyles='--')
	if loop['dipole_pos'] is not None:a.scatter(*loop['dipole_pos'],c='m',marker='x',s=40,zorder=4)
	u=np.linspace(0,2*np.pi,72);v=np.linspace(0,np.pi,36)
	a.plot_surface(np.outer(np.cos(u),np.sin(v)),np.outer(np.sin(u),np.sin(v)),np.outer(np.ones_like(u),np.cos(v)),color='orange',alpha=0.35,lw=0,shade=False,zorder=5)
	lc(G[~gh],6,colors='0.4',lw=0.4);lc(L[ee&~lh],7,colors='r',lw=7,alpha=0.55);lc(L[~lh],8,colors=Lc[~lh],lw=2.4)
	fh=hid(F);a.scatter(*F[~fh].T,c='k',s=30,zorder=9);a.scatter(*F[fh].T,facecolors='none',edgecolors='k',s=30,zorder=4)
	ext=max(1.15,np.linalg.norm(X,axis=1).max()*1.05);o,_,e1,e2=ar_basis(view_lat_deg,view_lon_deg,0.0)
	lim=np.cos(t2)[:,None]*e1+np.sin(t2)[:,None]*e2;lh2=hid(lim*1.0001)  # observer's limb: the great circle that bounds the hemisphere facing the observer
	a.plot(*np.where(lh2[:,None],np.nan,lim).T,'b--',lw=1.2,zorder=8);a.plot(*np.where(lh2[:,None],lim,np.nan).T,'b--',lw=0.8,alpha=0.3,zorder=1)
	a.quiver(*o,*(0.4*o),color='b',lw=2,arrow_length_ratio=0.3,zorder=10 if not hid(o[None]*1.0001)[0] else 1);a.text(*(1.6*o),'to observer',color='b',fontsize=9,zorder=10)
	m=int(E[len(E)//2]) if len(E) else int(np.argmax(loop['h']));a.quiver(*X[m],*(0.25*ext*loop['tangent'][m]),color='k',lw=2,arrow_length_ratio=0.35,zorder=10)
	a.view_init(elev=ce,azim=ca);a.set_box_aspect((1,1,1));[f(-ext,ext) for f in (a.set_xlim,a.set_ylim,a.set_zlim)]
	a.set_xlabel('x (R$_\\star$)');a.set_ylabel('y (R$_\\star$)');a.set_zlabel('z (R$_\\star$, north)')
	a.set_title('3D view (camera lat %.0f$^\\circ$, lon %.0f$^\\circ$; faint dashed = behind the star)'%(ce,ca),fontsize=10)
	a.legend(handles=[Line2D([],[],c='r',lw=6,alpha=0.55,label='emitting segment'),Line2D([],[],c='k',lw=2,label='direction of motion'),Line2D([],[],c='b',ls='--',label="observer's limb"),
		Line2D([],[],ls='',marker='o',c='k',label='footpoint (open: hidden)')]+([Line2D([],[],ls='',marker='x',c='m',label='buried dipole')] if loop['dipole_pos'] is not None else []),fontsize=8,loc='upper left')
	fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cm),ax=a,shrink=0.6,pad=0.1,label='|B| (G)')
	o,_,e1,e2=ar_basis(view_lat_deg,view_lon_deg,0.0)  # sky axes: e_lon (right), e_lat (north)
	ob=observability(X,loop['tangent'],view_lat_deg,view_lon_deg,beam_deg);vis=ob['unocculted'];px,py=X@e1,X@e2;nan=lambda k,y:np.where(k,y,np.nan)
	fv=visibility(F,view_lat_deg,view_lon_deg)[0];ext2=max(1.1,np.abs(np.r_[px,py]).max()*1.1);t=np.linspace(0,2*np.pi,300)
	panels=[('Observer view (lat %g$^\\circ$, lon %g$^\\circ$)'%(view_lat_deg,view_lon_deg),None,'emitting, visible','')] if beam_deg is None else [
		('(b) Beam along the motion ($\\leq$%g$^\\circ$)'%beam_deg,ob['par'],'beam reaches observer','beam misses observer'),
		('(c) Beam perpendicular to the motion (90$\\pm$%g$^\\circ$)'%beam_deg,ob['perp'],'beam reaches observer','beam misses observer')]
	for q,(ttl2,bm,lab1,lab2) in enumerate(panels):
		b=fig.add_subplot(1,len(panels)+1,q+2);b.fill(np.cos(t),np.sin(t),color='orange',alpha=0.25);b.plot(np.cos(t),np.sin(t),'k',lw=0.8)
		def ln(k,x,y,*arg,**kw):
			if k.any():b.plot(nan(k,x),nan(k,y),*arg,**kw)
		ln(vis,px,py,'b',lw=1.5,label='loop, visible');ln(~vis,px,py,'b--',lw=1,alpha=0.5,label='loop, behind the star')
		if len(E):
			ex,ey=px[E],py[E];v=vis[E];hit=v if bm is None else v&bm[E]
			ln(hit,ex,ey,'r',lw=3.5,label=lab1);ln(v&~hit,ex,ey,color='0.55',lw=3.5,label=lab2);ln(~v,ex,ey,'r--',lw=1.5,alpha=0.5,label='emitting, behind the star')
			b.text(0.02,0.02,('emitting segment visible: %.0f%%'%(100*v.mean())) if bm is None else ('beam reaches observer: %.0f%% of the emitting segment'%(100*hit.mean())),transform=b.transAxes,fontsize=9)
		b.scatter(F@e1,F@e2,s=30,facecolors=['k' if f else 'none' for f in fv],edgecolors='k',zorder=5,label='footpoint (open: hidden)')
		b.set_aspect('equal');b.set_xlim(-ext2,ext2);b.set_ylim(-ext2,ext2);b.grid(alpha=0.2);b.legend(fontsize=7.5,loc='upper right')
		b.set_xlabel('sky-plane x (R$_\\star$, +longitude)');b.set_ylabel('sky-plane y (R$_\\star$, north)');b.set_title(ttl2,fontsize=10)
	fig.suptitle(title,fontsize=10);fig.tight_layout()
	if savepath:fig.savefig(savepath,dpi=130)
	return fig
