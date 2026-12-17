"""3D magnetic loops on a stellar sphere (Heliographic Stonyhurst axes) and their fields.

Coordinates: Cartesian in units of R*, x toward HGS (lat=0, lon=0) (the observer for view 0,0), z north.
An active region is placed by the centre of its footpoint baseline (lat, lon), the baseline tilt (angle from
+longitude toward +latitude) and the footpoint separation 'diam' (great-circle arc length / R*).
'aspect' = loop height / half footpoint separation (apex radius = cos(diam/2) + aspect sin(diam/2)).

Four field models (field_model):
* 'dipole': a buried point dipole, B = k/r^3 (2 cos(t) r_hat + sin(t) t_hat), under the AR centre with its
  moment m along the footpoint baseline (so the tilt orients m). Its depth is solved so that the dipole field
  line through both footpoints has the requested aspect; the loop IS that field line (misalignment 0).
  B0 = |B| at the footpoints.
* 'VCA3': two buried VCA3-NLFFF sources of opposite sign under the footpoints (see Aschwanden 2019, Eqs. 18-21),
  at x_i = (1-d) xhat_i (xhat_i: footpoint unit vector), axis d_i = d xhat_i, d = source depth [R*] (default diam/2),
  twist b = 2 pi N_twist / L [1/R*] with L = pi sin(diam/2) (vca3_b; None -> 0.1/d; 0 -> potential).
  Sketch: docs/vca3_geometry.png.
  B0 = VCA3 source strength.
Strands of 'dipole' and 'VCA3' (strand): 'classic' = the line above (dipole field line / VCA3 semi-ellipse of
  Stellar_3Dmod_Bne_library_builder.py: half-width a = sin(diam/2), height aspect*a, filled with |B|, misalignment
  reported). 'traced' = a field line of the AR bundle: each footpoint has a patch of radius patch_frac*L_B (L_B = d
  for VCA3; for the dipole L_B = diam: a horizontal dipole at depth diam, whose surface B_r peaks are the footpoints);
  patch_grid covers patch 1 with grid cells (centre first, then halfway to the corners) and keeps per cell the first
  line that closes inside patch 2 with an aspect in the chosen range; aspect is a result (loop_aspect), not a target. The strand is traced once in a canonical frame (lat 0, lon 0, tilt 0) and turned rigidly to the placement.
* 'user': the user's field components Br(r,th,ph), Bth(r,th,ph), Bph(r,th,ph) [any units] in star-centred spherical
  coordinates: r [R*] from the centre (1 = surface), th = colatitude from the north (z) axis [rad], ph = longitude
  [rad] (same frame as lat/lon). The loop is the field line traced from the footpoint at (lat, lon) (RK4, step ds,
  started along the outward field) until it returns to r = 1 (closed) or reaches r_max (open); misalignment 0.
  diam, aspect and tilt are not used (the traced footpoint separation and aspect are reported).
  B0 = |B| at the starting footpoint (the field is scaled).
* 'open': a cylindrically symmetric open flux tube (circular cross-section) with a radial axis at (lat, lon) and
  footpoint diameter open_diam_Mm: B_z = B0 z^-q, B_rho = (q/2) B0 rho z^(-q-1) (z along the axis from the stellar
  centre, rho from the axis), so B A = const with A ~ z^q; field lines rho = c z^(q/2). The path follows the axis or a
  chosen field line of the tube (open_tube; strand='traced': the seed (phi_deg, rho) in the foot circle) up to
  trace_rmax. tilt, diam, aspect are not used. B0 = |B| on the axis
  at the surface.

Importable: beam_patterns, ar_basis, dipole_loop, vca3_loop, vca_source_field, vca3_field, near_leg_tilt, user_field, trace_field_line, open_tube, vca3_b, patch_seed, grid_cells, loop_aspect, patch_grid, build_loop, trace_lines, field_seeds, box3d, arrow3d, observer_arrow, sky_limits, plot_field_structure, loop_path,
visibility, observability, plot_loop3d.
"""
import os,textwrap
from functools import lru_cache
import numpy as np
import matplotlib.pyplot as plt
from plot_style import fonts,FS,FS3,FS3E,finish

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
	th=np.cross(ph,rh);n=np.linalg.norm(th,axis=1)[:,None]  # theta_hat = phi_hat x r_hat (polar angle from the axis);th=np.divide(th,n,out=np.zeros_like(th),where=n>1e-12)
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

def open_tube(lat_deg,lon_deg,diam_Mm,q,strand=0.0,Rstar_Mm=0.96*695.7,r_max=5.0,view=(0.0,0.0),n=3000,n_edge=36,phi_deg=0.0):
	"""Cylindrically symmetric open flux tube with a radial axis through the footpoint centre (lat, lon). With z the
	distance along the axis from the stellar centre [R*] and rho the distance from it: B_z = B0 z^-q,
	B_rho = (q/2) B0 rho z^(-q-1) (div B = 0 exactly), so the cross-section area grows as z^q (B A = const) and the
	field lines are rho = c z^(q/2) (q=2: straight lines from the stellar centre; q>2: super-radial).
	diam_Mm: footpoint diameter [Mm] (arc on the surface). strand: the path's field line, either its footpoint offset
	from the axis [Mm] (arc; + toward the observer at view, so the line bends toward the observer when q>2; - away;
	0 = axis), turned by phi_deg about the axis (counter-clockwise seen from above; 0 = toward the observer), or its
	footpoint (lat, lon) [deg] inside the footpoint circle. Lines end at r = r_max [R*].
	Returns X (n,3) from the footpoint up, uniform in arc length, Bfun(X) (field per unit B0), the edge field lines
	(n_edge, m, 3) and the strand offset [Mm]."""
	if q<=0:raise ValueError('open_q must be > 0.')
	a,_,e_lon,e_lat=ar_basis(lat_deg,lon_deg,0.0);p0=0.5*diam_Mm/Rstar_Mm
	if not 0<p0<np.pi/2:raise ValueError('open_diam_Mm must be between 0 and pi R*.')
	if np.ndim(strand)==0:
		ps=abs(float(strand))/Rstar_Mm;o=ar_basis(*view,0.0)[0];u=o-(o@a)*a
		u=u/np.linalg.norm(u) if np.linalg.norm(u)>1e-9 else e_lat  # observer straight above the axis: offset north
		u=u*np.sign(strand) if strand<0 else u
		if phi_deg:u=np.cos(np.radians(phi_deg))*u+np.sin(np.radians(phi_deg))*np.cross(a,u)
	else:
		pt=ar_basis(float(strand[0]),float(strand[1]),0.0)[0];ps=np.arccos(np.clip(pt@a,-1,1));u=pt-np.cos(ps)*a
		u=u/np.linalg.norm(u) if ps>1e-12 else e_lat
	if ps>p0*(1+1e-9):raise ValueError('open strand lies outside the footpoint circle (offset %.4g Mm > radius %.4g Mm).'%(ps*Rstar_Mm,p0*Rstar_Mm))
	def line(psi,uu,m):
		c=np.sin(psi)*np.cos(psi)**(-q/2);z=np.linspace(np.cos(psi),r_max,m*20);rho=c*z**(q/2);k=np.hypot(z,rho)<=r_max
		X=z[k,None]*a+rho[k,None]*uu;s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]);su=np.linspace(0,s[-1],m)
		return np.column_stack([np.interp(su,s,X[:,j]) for j in range(3)])
	def Bfun(X):
		z=X@a;R=X-z[:,None]*a;rho=np.linalg.norm(R,axis=1);rh=R/np.where(rho>0,rho,1)[:,None]
		return z[:,None]**-q*a+(0.5*q*rho*z**(-q-1))[:,None]*rh
	f=np.linspace(0,2*np.pi,n_edge,endpoint=False)
	E=np.array([line(p0,np.cos(t)*e_lon+np.sin(t)*e_lat,300) for t in f])
	return line(ps,u,n),Bfun,E,ps*Rstar_Mm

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

def vca3_b(Ntwist,diam,depth):
	"""VCA3 twist b [1/R*] from N_twist turns: b = 2 pi N_twist / L with L = pi sin(diam/2), the semicircle over the
	footpoints (so b = 2 N_twist / sin(diam/2)); None -> b = 0.1/depth (Aschwanden 2019 default), 0 -> potential."""
	return 0.1/depth if Ntwist is None else 2.0*float(Ntwist)/np.sin(0.5*diam)

def patch_seed(F0,F1,rho,phi_deg):
	"""Surface point at arc distance rho [R*] from footpoint F0, at azimuth phi_deg [deg] from the baseline direction
	pointing away from F1 (phi = 90: toward F0 x baseline, north for tilt_baseline 0)."""
	c=F0/np.linalg.norm(F0);t=-(F1-(F1@c)*c);t/=np.linalg.norm(t);n=np.cross(t,c);ph=np.radians(phi_deg)
	return np.cos(rho)*c+np.sin(rho)*(np.cos(ph)*t+np.sin(ph)*n)

def _canon(field_model,diam,depth,b):
	"""Canonical frame (AR at lat 0, lon 0, baseline along +y): patch centres F (2,3), source depth L_B [R*], field Bc
	(|B| = 1 at F[0]). VCA3: two sources at depth under F; dipole: horizontal dipole at depth L_B = diam under the AR centre
	(its surface B_r peaks lie about L_B apart, i.e. at F)."""
	F=vca3_loop(0.0,0.0,0.0,diam,1.0,3)[1]
	if field_model=='VCA3':
		f1=lambda x:vca3_field(x,F,1.0,b,depth);k=1/np.linalg.norm(f1(F[:1])[0]);return F,depth,lambda x:k*f1(x)
	D=diam;P=np.array([1-D,0,0]);mh=np.array([0,-1.0,0]);k=1/np.linalg.norm(dipole_field(F[:1],P,mh)[0])
	return F,D,lambda x:dipole_field(x,P,mh,k)

def _closed_in(X,F1,patch):
	return abs(np.linalg.norm(X[-1])-1)<1e-6 and np.arccos(np.clip(X[-1]@F1/np.linalg.norm(F1),-1,1))<=patch

N_STRAND_MIN=9  # fewest grid cells per patch ('traced'): a 3 x 3 grid

def grid_cells(n_strands):
	"""Cells of the patch grid ('traced'): m x m cells over the bounding square of the unit disc, m = ceil(sqrt(max(
	n_strands, N_STRAND_MIN))). Per cell that overlaps the disc, its tries in order: the centre, then the 4 points halfway
	from the centre to the corners, keeping those inside the disc. Returns a list of cells, each a list of (phi_deg, rho)
	(rho in units of the disc radius; phi from the x axis of the patch)."""
	m=int(np.ceil(np.sqrt(max(int(n_strands),N_STRAND_MIN))));h=1.0/m;C=[]
	for x0 in np.linspace(-1,1,m+1)[:-1]:
		for y0 in np.linspace(-1,1,m+1)[:-1]:
			if np.hypot(np.clip(0,x0,x0+2*h),np.clip(0,y0,y0+2*h))>=1:continue  # cell outside the disc
			cx,cy=x0+h,y0+h;T=[(cx,cy)]+[(cx+sx*h/2,cy+sy*h/2) for sx in(-1,1) for sy in(-1,1)]
			T=[(x,y) for x,y in np.round(T,12)+0.0 if x*x+y*y<=1]  # round off float noise (-0 -> 0)
			T=[(float(np.degrees(np.arctan2(y,x))%360),float(np.hypot(x,y))) for x,y in T]
			if T:C.append(T)
	return C

def loop_aspect(X):
	"""Aspect of a closed line X (n,3) from its own footpoints: (r_apex - cos(s/2)) / sin(s/2), s their arc separation."""
	hs=0.5*np.arccos(np.clip(X[0]@X[-1]/np.linalg.norm(X[0])/np.linalg.norm(X[-1]),-1,1))
	return float((np.linalg.norm(X,axis=1).max()-np.cos(hs))/np.sin(hs))

def patch_grid(field_model,diam,depth,b,n_strands=N_STRAND_MIN,aspect_range=(-np.inf,np.inf),patch_frac=0.5,ds=2e-3,r_max=5.0):
	"""Patch-sampled strands ('traced', dipole and VCA3): the footpoint-1 patch (radius patch_frac*L_B) is covered by the
	grid of grid_cells; in each cell the tries are traced in order and the first line that closes inside the footpoint-2
	patch with an aspect (loop_aspect) within aspect_range = (lo, hi) is the cell's strand; a cell with none is dropped.
	Returns [(phi_deg, rho [units of L_B], aspect), ...], at most one per cell."""
	F,LB,Bc=_canon(field_model,diam,depth,b);pr=patch_frac*LB;nmax=int(3*r_max/ds);lo,hi=aspect_range
	C=grid_cells(n_strands);out=[None]*len(C)
	for k in range(5):  # try k of every cell still without a strand, all traced at once
		todo=[c for c in range(len(C)) if out[c] is None and k<len(C[c])]
		if not todo:break
		Ls=trace_lines([patch_seed(F[0],F[1],C[c][k][1]*pr,C[c][k][0]) for c in todo],Bc,ds,r_max,nmax,keep_all=True)
		for c,X in zip(todo,Ls):
			if _closed_in(X,F[1],pr):
				a=loop_aspect(X)
				if lo<=a<=hi:out[c]=(C[c][k][0],C[c][k][1]*patch_frac,a)
	return [o for o in out if o is not None]

@lru_cache(maxsize=256)
def _traced(field_model,diam,depth,b,phi,rho,n,ds,r_max):
	"""Canonical traced strand (n,3) from the patch seed (phi [deg], rho [units of L_B]), uniform in arc length."""
	F,LB,Bc=_canon(field_model,diam,depth,b)
	X=trace_lines([patch_seed(F[0],F[1],rho*LB,phi)],Bc,ds,r_max,int(3*r_max/ds),keep_all=True)[0]
	if not _closed_in(X,F[1],np.inf):raise ValueError('%s: the field line from the patch seed does not return to the surface within r_max.'%field_model)
	s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]);su=np.linspace(0,s[-1],n)
	X=np.column_stack([np.interp(su,s,X[:,k]) for k in range(3)]);X.setflags(write=False);return X

def build_loop(field_model,lat_deg,lon_deg,tilt_deg,diam,aspect,B0=1.0,depth=None,Ntwist=None,n=3000,near_leg=None,view=(0.0,0.0),
	Bfuncs=None,trace_ds=2e-3,trace_rmax=5.0,open_diam_Mm=50.0,open_q=2.0,open_strand=0.0,Rstar_Mm=0.96*695.7,strand='classic',strand_seed=None,
	patch_frac=0.5,n_sep_min=3.0):
	"""Loop strand with its field. field_model 'dipole', 'VCA3', 'user' or 'open' (module docstring; 'open' uses
	open_diam_Mm, open_q, open_strand (open_tube), ends at trace_rmax and ignores tilt, diam, aspect; 'user' needs
	Bfuncs=(Br,Bth,Bph) and ignores tilt, diam, aspect; near_leg then orders the traced line so the path runs on the
	leg nearer the observer, or, for an open line, from r_max down ('down') or up from the footpoint ('up')).
	trace_ds [R*], trace_rmax [R*]: tracing step and outer radius ('user').
	depth [R*] and Ntwist (twist turns, vca3_b; None -> b = 0.1/depth, 0 -> potential): VCA3 only (depth None -> diam/2).
	strand ('dipole', 'VCA3', 'open'): 'classic' (dipole: the line through both footpoints, depth solved from aspect; VCA3: the drawn
	semi-ellipse of the given aspect) or 'traced' (the field line from the seed strand_seed = (phi_deg, rho [units of
	L_B]) in the footpoint-1 patch, see patch_grid; VCA3 needs diam >= n_sep_min * depth; dipole depth L_B = diam).
	'open': 'classic' uses open_strand; 'traced' the seed strand_seed = (phi_deg from the observer direction, rho [units of
	the foot radius, 0..1]) in the foot circle.
	patch_frac: footpoint patch radius in units of L_B (source depth). near_leg: None (tilt_deg used as given, 0-360) or the
	path direction 'down'/'up': then tilt_deg (-90..90) is the baseline axis and the footpoint order is chosen so the
	path runs on the leg nearer the observer at view = (lat, lon) (near_leg_tilt). Returns dict xyz (N,3), feet (2,3),
	s [R*], h [R*], B (N,3), Bmag, tangent, misalign [deg], depth, b, field_model, the inputs and tilt_baseline [deg],
	Bc (the model's Cartesian field [G] at any points (N,3)), L_B, patch_r [rad], patch_feet (patch centres), seed_radius [rad]
	and r_max for plot_field_structure, and (VCA3) Ntwist and Ntwist_strand = b L_strand / (2 pi)."""
	tb=tilt_deg if near_leg is None or field_model in('user','open') else near_leg_tilt(lat_deg,lon_deg,tilt_deg,near_leg,*view)
	if strand not in('classic','traced'):raise ValueError("strand must be 'classic' or 'traced'.")
	closed=None;tube=None;off=np.nan;Fp=None;seed=(np.nan,np.nan)
	if field_model=='open':
		if strand=='traced':  # seed (phi_deg from the observer direction, rho in units of the foot radius)
			if strand_seed is None:raise ValueError("strand='traced' needs strand_seed=(phi_deg, rho).")
			seed=(float(strand_seed[0]),float(strand_seed[1]));X,Bf,tube,off=open_tube(lat_deg,lon_deg,open_diam_Mm,open_q,seed[1]*0.5*open_diam_Mm,Rstar_Mm,trace_rmax,view,n,phi_deg=seed[0])
		else:X,Bf,tube,off=open_tube(lat_deg,lon_deg,open_diam_Mm,open_q,open_strand,Rstar_Mm,trace_rmax,view,n)
		if near_leg=='down':X=X[::-1]
		B=B0*Bf(X);F=X[[0 if near_leg!='down' else -1]];P=mh=None;D=b=tb=diam=aspect=np.nan;closed=False;Bc=lambda x,f=Bf:B0*f(x)
	elif field_model=='user':
		X,closed=trace_field_line(lat_deg,lon_deg,Bfuncs,trace_ds,trace_rmax,n);B0n=np.linalg.norm(user_field(X[0],*Bfuncs)[0])
		if near_leg is not None:
			o=ar_basis(*view,0.0)[0]
			if closed and ((o@X[-1]<o@X[0]) if near_leg=='down' else (o@X[0]<o@X[-1])):X=X[::-1]
			if not closed and near_leg=='down':X=X[::-1]
		B=user_field(X,*Bfuncs)*B0/B0n;Bc=lambda x:user_field(x,*Bfuncs)*B0/B0n;F=np.array([X[0],X[-1]]) if closed else X[[0 if near_leg!='down' else -1]]
		P=mh=None;D=b=tb=np.nan
		if closed:
			hs=0.5*np.arccos(np.clip(F[0]@F[1],-1,1));diam=2*hs;aspect=(np.linalg.norm(X,axis=1).max()-np.cos(hs))/np.sin(hs)
		else:diam=aspect=np.nan
	elif field_model in('dipole','VCA3') and strand=='traced':
		if strand_seed is None:raise ValueError("strand='traced' needs strand_seed=(phi_deg, rho) (see patch_grid).")
		D=(0.5*diam if depth is None else float(depth)) if field_model=='VCA3' else float(diam);b=vca3_b(Ntwist,diam,D) if field_model=='VCA3' else np.nan
		if field_model=='VCA3' and diam<n_sep_min*D:raise ValueError('VCA3: separation %.3g R* < n_sep_min x depth = %g x %.3g: the source patches merge.'%(diam,n_sep_min,D))
		seed=(float(strand_seed[0]),float(strand_seed[1]));Xc=_traced(field_model,float(diam),float(D),float(b) if field_model=='VCA3' else 0.0,*seed,int(n),float(trace_ds),float(trace_rmax))
		c,d=ar_basis(lat_deg,lon_deg,tb)[:2];R=np.column_stack([c,d,np.cross(c,d)]);X=Xc@R.T;Fp=_canon(field_model,diam,D,b)[0]@R.T  # rigid turn to the placement
		if field_model=='VCA3':Bc=lambda x,Fp=Fp:vca3_field(x,Fp,B0,b,D);P=mh=None
		else:P=(1-D)*c;mh=-d;k0=B0/np.linalg.norm(dipole_field(Fp[:1],P,mh)[0]);Bc=lambda x:dipole_field(x,P,mh,k0)
		B=Bc(X);F=np.array([X[0],X[-1]]);closed=True;aspect=loop_aspect(X)  # aspect from the line's own footpoints
	elif field_model=='dipole':
		X,F,P,mh,D=dipole_loop(lat_deg,lon_deg,tb,diam,aspect,n);closed=True
		B=dipole_field(X,P,mh);k0=B0/np.linalg.norm(B[0]);B*=k0;b=np.nan;Bc=lambda x:dipole_field(x,P,mh,k0)
	elif field_model=='VCA3':
		X,F=vca3_loop(lat_deg,lon_deg,tb,diam,aspect,n);closed=True  # F: footpoints above the sources
		D=0.5*diam if depth is None else float(depth);b=vca3_b(Ntwist,diam,D)
		P=mh=None;Bc=lambda x,F=F:vca3_field(x,F,B0,b,D);B=Bc(X)
	else:raise ValueError("field_model must be 'dipole', 'VCA3', 'user' or 'open'.")
	s=np.concatenate([[0],np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))])
	tg=np.gradient(X,axis=0);tg/=np.linalg.norm(tg,axis=1)[:,None]
	Bm=np.linalg.norm(B,axis=1);mis=np.degrees(np.arccos(np.clip(np.abs(np.einsum('ij,ij->i',B,tg))/np.where(Bm>0,Bm,1),0,1)))
	return dict(field_model=field_model,xyz=X,feet=F,s=s,h=np.linalg.norm(X,axis=1)-1,B=B,Bmag=Bm,tangent=tg,misalign=mis,
		depth=D,b=b,B0=B0,dipole_pos=P,mhat=mh,lat=lat_deg,lon=lon_deg,tilt=tilt_deg,tilt_baseline=tb,diam=diam,aspect=aspect,closed=closed,
		tube=tube,open_q=open_q if field_model=='open' else np.nan,open_offset_Mm=off,Bc=Bc,
		L_B=D,patch_r=patch_frac*D if field_model in('dipole','VCA3') else np.nan,patch_feet=Fp if Fp is not None else (F if field_model in('dipole','VCA3') else None),
		Ntwist=Ntwist if field_model=='VCA3' else np.nan,Ntwist_strand=b*s[-1]/(2*np.pi) if field_model=='VCA3' else np.nan,strand=strand if field_model in('dipole','VCA3','open') else '',
		strand_phi_deg=seed[0],strand_rho=seed[1],
		seed_radius=0.5*open_diam_Mm/Rstar_Mm if field_model=='open' else (patch_frac*D if field_model in('dipole','VCA3') else 0.6*diam/2 if closed is not False else 0.05),r_max=trace_rmax)

def trace_lines(seeds,Bc,ds=5e-3,r_max=5.0,nmax=6000,keep_all=False):
	"""Field lines of the Cartesian field Bc(pts (N,3)) -> (N,3) from surface points seeds (N,3) [R*], all traced at
	once (RK4, step ds, started along the outward field) until each returns to r = 1 or reaches r_max.
	Returns a list of (m,3) arrays (lines shorter than 3 points dropped, unless keep_all: one per seed)."""
	x=np.array(seeds,float);sg=np.sign(np.einsum('ij,ij->i',Bc(x),x));L=[[p.copy()] for p in x];act=sg!=0
	def f(y,sg):
		b=Bc(y);nb=np.linalg.norm(b,axis=1);return sg[:,None]*b/np.where(nb>0,nb,np.inf)[:,None]
	for _ in range(nmax):
		if not act.any():break
		i=np.where(act)[0];y=x[i];g=sg[i];k1=f(y,g);k2=f(y+0.5*ds*k1,g);k3=f(y+0.5*ds*k2,g);k4=f(y+ds*k3,g)
		yn=y+ds*(k1+2*k2+2*k3+k4)/6;r0,rn=np.linalg.norm(y,axis=1),np.linalg.norm(yn,axis=1)
		for j,a,b,ra,rb in zip(i,y,yn,r0,rn):
			if rb<1:p=a+(b-a)*(ra-1)/(ra-rb);L[j].append(p/np.linalg.norm(p));act[j]=False
			else:
				L[j].append(b)
				if rb>=r_max or not np.all(np.isfinite(b)):act[j]=False
		x[i]=yn
	return [np.array(l) for l in L if keep_all or len(l)>2]

def field_seeds(loop,n=30):
	"""Surface seed points for the field-structure figure: a sunflower pattern of n points in a disc of angular radius
	loop['seed_radius'] [rad] around the starting footpoint (open tube: the tube's base circle around its axis)."""
	c=ar_basis(loop['lat'],loop['lon'],0.0)[0] if loop['field_model']=='open' else loop['feet'][0]/np.linalg.norm(loop['feet'][0])
	e1=np.cross([0,0,1.0],c);e1=e1/np.linalg.norm(e1) if np.linalg.norm(e1)>1e-9 else np.array([1.0,0,0]);e2=np.cross(c,e1)
	k=np.arange(n);rad=loop['seed_radius']*np.sqrt((k+0.5)/n);ph=k*np.pi*(3-np.sqrt(5))
	return np.cos(rad)[:,None]*c+np.sin(rad)[:,None]*(np.cos(ph)[:,None]*e1+np.sin(ph)[:,None]*e2)

def box3d(a,pts,pad=0.05):
	"""Trim a 3D axes to the bounding box of pts (N,3) (+ pad of the largest span), equal scale on all axes."""
	lo,hi=pts.min(0),pts.max(0);p=pad*(hi-lo).max();lo,hi=lo-p,hi+p
	a.set_xlim(lo[0],hi[0]);a.set_ylim(lo[1],hi[1]);a.set_zlim(lo[2],hi[2]);a.set_box_aspect(hi-lo)

def arrow3d(a,start,vec,color,lw=3.5,z=10,head=0.35,radius=0.13,fill=True):
	"""3D arrow: shaft line plus a shaded cone head (head = head length / arrow length, radius = cone radius / arrow length),
	so it looks the same from any camera. fill=False: an open head (base ring + edge lines) that leaves what is behind it visible."""
	start,vec=np.asarray(start,float),np.asarray(vec,float);L=np.linalg.norm(vec);d=vec/L;hl,r=head*L,radius*L;base=start+(L-hl)*d
	a.plot(*np.c_[start,base],color=color,lw=lw,zorder=z)
	u=np.cross(d,[0,0,1.0] if abs(d[2])<0.9 else [1.0,0,0]);u/=np.linalg.norm(u);v=np.cross(d,u)
	ph,f=np.meshgrid(np.linspace(0,2*np.pi,40),np.linspace(0,1,8));C=base[:,None,None]+d[:,None,None]*hl*f+r*(1-f)*(np.cos(ph)*u[:,None,None]+np.sin(ph)*v[:,None,None])
	if fill:a.plot_surface(*C,color=color,lw=0,shade=True,zorder=z)
	else:
		a.plot(*C[:,0,:],color=color,lw=1.5,zorder=z)  # base ring
		for j in range(0,40,5):a.plot(*C[:,:,j],color=color,lw=1.5,zorder=z)  # edge lines to the tip

def observer_arrow(a,o,length,hidden=False,ha='center',fs=None):
	"""Arrow (shaft + 3D cone head) from the stellar surface toward the observer (unit vector o) of the given length [R*];
	returns the label position."""
	arrow3d(a,o,length*o,'b',lw=3.5,z=1 if hidden else 10,head=0.22,radius=0.07)
	a.text(*((1+1.2*length)*o),'Observer',color='b',fontsize=fs or FS['legend']+2,fontweight='bold',ha=ha,va='top',zorder=10);return (1+1.2*length)*o

def sky_limits(core,others,e1,e2,grow=1.25,pad=0.08):
	"""Cropped square sky-plane window: it holds the core points (N,3) (emitting segment, footpoints; a closed loop
	whole) and the parts of the other point sets (field lines, tube edges) within grow x the largest core radius of
	the stellar centre, padded by pad of the span. Returns (xlim, ylim)."""
	C=np.atleast_2d(core);rc=grow*np.linalg.norm(C,axis=1).max()
	A=np.concatenate([C]+[Y[np.linalg.norm(Y,axis=1)<=rc] for Y in others if len(Y)]);x,y=A@e1,A@e2
	c=np.array([x.min()+x.max(),y.min()+y.max()])/2;h=0.5*max(np.ptp(x),np.ptp(y),0.2)*(1+2*pad)
	return (c[0]-h,c[0]+h),(c[1]-h,c[1]+h)

@fonts
def plot_field_structure(loop,n_lines=30,view_lat_deg=0.0,view_lon_deg=0.0,title='',savepath=None,cam=None,ds=5e-3,emit_idx=None,B_label='|B| (G)'):
	"""Field structure of the chosen model: n_lines field lines traced from the surface around the path's footpoint
	(field_seeds: dipole and VCA3 inside the footpoint-1 patch of radius patch_r; only lines that close inside the
	footpoint-2 patch are drawn, and both patches are outlined), coloured by |B|, with the progenitor's strand in magenta. Left: 3D view (camera as plot_loop3d), right:
	the observer's sky plane (solid = visible, dashed = behind the star), cropped by sky_limits around the emitting
segment emit_idx (loop indices; None: the whole strand) and footpoint (closed loops: the whole loop). Returns the
figure; saves it if savepath."""
	from mpl_toolkits.mplot3d.art3d import Line3DCollection
	Ls=trace_lines(field_seeds(loop,n_lines),loop['Bc'],ds,loop['r_max']);X=loop['xyz'];pf=loop.get('patch_feet');pr=loop.get('patch_r',np.nan)
	if pf is not None and np.isfinite(pr):
		Ls=[Y for Y in Ls if _closed_in(Y,pf[1],pr)] or Ls  # the AR bundle: lines joining the two patches
		e=lambda c:(lambda u,v:np.cos(pr)*c+np.sin(pr)*(np.cos(u)[:,None]*v[0]+np.sin(u)[:,None]*v[1]))(np.linspace(0,2*np.pi,90),(lambda w:(w,np.cross(c,w)))(np.cross(c,[0,0,1.0])/np.linalg.norm(np.cross(c,[0,0,1.0]))))
		rings=[e(c/np.linalg.norm(c)) for c in pf]
	else:rings=[]
	if cam is None:
		dl=(loop['lon']-view_lon_deg+180)%360-180;cam=(np.clip(0.5*(view_lat_deg+loop['lat'])+20,-89,89),view_lon_deg+dl/2-40*(1-abs(dl)/180))
	hid=lambda Y:~visibility(Y,*cam)[0];seg=lambda Y:np.stack([Y[:-1],Y[1:]],1)
	S=np.concatenate([seg(Y) for Y in Ls]);Bm=np.linalg.norm(loop['Bc'](S.mean(1)),axis=1)
	norm=plt.matplotlib.colors.LogNorm(max(Bm.min(),1e-3),Bm.max());cm=plt.get_cmap('jet_r');sh=hid(S.mean(1));Sx=seg(X);xh=hid(Sx.mean(1))
	fig=plt.figure(figsize=(14.5,6.6));a=fig.add_subplot(1,2,1,projection='3d');a.computed_zorder=False
	lc=lambda T,z,**k:a.add_collection3d(Line3DCollection(T,zorder=z,**k)) if len(T) else None
	gl=[];t=np.radians(np.linspace(-90,90,91));t2=np.radians(np.linspace(0,360,181))  # lat/lon grid on the star, as in plot_loop3d
	for lo in np.radians(np.arange(-180,180,15)):gl.append(seg(np.c_[np.cos(t)*np.cos(lo),np.cos(t)*np.sin(lo),np.sin(t)]))
	for la in np.radians(np.arange(-75,90,15)):gl.append(seg(np.c_[np.cos(la)*np.cos(t2),np.cos(la)*np.sin(t2),np.full_like(t2,np.sin(la))]))
	G=np.concatenate(gl);gh=hid(G.mean(1)*1.0001);lc(G[gh],1,colors='0.7',lw=0.3,alpha=0.5)
	lc(S[sh],1,colors=cm(norm(Bm[sh])),lw=0.8,alpha=0.35,linestyles='--');lc(Sx[xh],2,colors='m',lw=1.5,alpha=0.35,linestyles='--')
	u=np.linspace(0,2*np.pi,72);v=np.linspace(0,np.pi,36)
	a.plot_surface(np.outer(np.cos(u),np.sin(v)),np.outer(np.sin(u),np.sin(v)),np.outer(np.ones_like(u),np.cos(v)),color='orange',alpha=0.35,lw=0,shade=False,zorder=3)
	lc(G[~gh],4,colors='0.4',lw=0.4);lc(S[~sh],4,colors=cm(norm(Bm[~sh])),lw=1.1);lc(Sx[~xh],5,colors='m',lw=2.5)
	for Q in rings:lc(seg(Q*1.002),6,colors='k',lw=1.6)  # footpoint patches
	o,_,e1,e2=ar_basis(view_lat_deg,view_lon_deg,0.0);ext=max(1.15,max(np.linalg.norm(Y,axis=1).max() for Y in Ls+[X]))
	tip=observer_arrow(a,o,max(0.8,0.3*ext),ha='left');a.view_init(elev=cam[0],azim=cam[1]);box3d(a,np.concatenate(Ls+[X,np.r_[np.eye(3),-np.eye(3)],tip[None]]))
	a.set_xlabel('x (R$_\\star$)',fontsize=FS3['label'],labelpad=12);a.set_ylabel('y (R$_\\star$)',fontsize=FS3['label'],labelpad=12);a.set_zlabel('z (R$_\\star$)',fontsize=FS3['label'],labelpad=10);a.tick_params(labelsize=FS3['tick'])
	a.set_title('%s field: %d field lines; magenta = progenitor strand\n(camera lat %.0f$^\\circ$, lon %.0f$^\\circ$; dashed = behind the star)'%(loop['field_model'],len(Ls),*cam),fontsize=FS3['title'])
	cb=fig.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cm),ax=a,shrink=0.6,pad=0.1);cb.set_label(B_label,fontsize=FS3['cbar']);cb.ax.tick_params(labelsize=FS3['cbar'])
	b=fig.add_subplot(1,2,2);t=np.linspace(0,2*np.pi,300);b.fill(np.cos(t),np.sin(t),color='orange',alpha=0.25);b.plot(np.cos(t),np.sin(t),'k',lw=0.8)
	for Y,c_,w in [(Y,'0.3',0.7) for Y in Ls]+[(X,'m',2.0)]+[(Q,'k',1.2) for Q in rings]:
		vis=visibility(Y,view_lat_deg,view_lon_deg)[0];px,py=Y@e1,Y@e2
		b.plot(np.where(vis,px,np.nan),np.where(vis,py,np.nan),color=c_,lw=w);b.plot(np.where(vis,np.nan,px),np.where(vis,np.nan,py),color=c_,lw=0.6*w,ls='--',alpha=0.4)
	E=np.asarray([] if emit_idx is None else emit_idx,int);core=np.r_[X if loop['closed'] or not len(E) else X[E],loop['feet']]
	xl,yl=sky_limits(core,Ls,e1,e2);b.set_aspect('equal');b.set_xlim(*xl);b.set_ylim(*yl);b.grid(alpha=0.2)
	b.set_xlabel('sky-plane x (R$_\\star$)',fontsize=FS['label']-1);b.set_ylabel('sky-plane y (R$_\\star$)',fontsize=FS['label']-1);b.tick_params(labelsize=FS['tick']-1);b.set_title('Observer view (lat %g$^\\circ$, lon %g$^\\circ$); dashed = behind the star'%(view_lat_deg,view_lon_deg))
	fig.suptitle(title);finish(fig)
	if savepath:fig.savefig(savepath,dpi=130)
	return fig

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

def beam_patterns(direction,beam_deg):
	"""Beam patterns of a beam_direction setting: None -> [] (occultation only), 'par'/'perp' -> [it], 'both' -> both."""
	if direction is None:return []
	if direction not in('par','perp','both'):raise ValueError("beam_direction must be None, 'par', 'perp' or 'both'.")
	if beam_deg is None:raise ValueError('beam_direction needs beam_deg (beam half-width [deg]).')
	return ['par','perp'] if direction=='both' else [direction]

def observability(xyz,motion,view_lat_deg=0.0,view_lon_deg=0.0,beam_deg=None):
	"""What an observer at HGS (view_lat, view_lon) receives from points xyz whose source moves along the unit
	vectors motion (loop['tangent'] for both 'down' and 'up' paths). With beam_deg [deg] it tests two emission patterns of half-width beam_deg, a cone along the motion (par: angle
	between motion and line of sight <= beam_deg) and a fan perpendicular to it (perp: |angle - 90| <= beam_deg).
	Returns dict unocculted (not behind the star), par, perp (None if beam_deg is None), los_deg (strand to line of
	sight, 0-90) and beam_angle_deg (motion to the direction of the observer, 0-180)."""
	o=ar_basis(view_lat_deg,view_lon_deg,0.0)[0];vis,los=visibility(xyz,view_lat_deg,view_lon_deg,motion)
	ang=np.degrees(np.arccos(np.clip(motion@o,-1,1)))
	par,perp=(None,None) if beam_deg is None else (ang<=beam_deg,np.abs(ang-90)<=beam_deg)
	return dict(unocculted=vis,par=par,perp=perp,los_deg=los,beam_angle_deg=ang)

@fonts
def plot_loop3d(loop,emit_idx=None,view_lat_deg=0.0,view_lon_deg=0.0,title='',savepath=None,grid_step=15,beam_deg=None,beams=('par','perp'),cam=None,savepath_3d=None,B_label='|B| (G)'):
	"""Two figures. 3D view of the emission region (saved as savepath_3d, default <savepath stem>_3D.png; legend below the box) from the camera direction cam = (lat, lon) [deg]; None places it between the observer and the AR,
	20 deg higher and at least 40 deg in longitude from the observer, so both the loop and the observer arrow show. Loop coloured by |B|; parts behind the star for this camera are faint and dashed, the emitting segment
	is outlined in magenta, the blue arrow points to the observer and the black arrow gives the direction of motion.
	Sky figure (savepath): the sky plane seen by the observer (+longitude right, north up; cropped by sky_limits around the emitting segment
and footpoints, a closed loop whole): solid = visible, dashed = behind the star,
	open circles = hidden footpoints. With beam_deg, one sky panel per pattern in beams ('par', 'perp') colours the emitting segment by whether a beam
	along the motion (b) or perpendicular to it (c) reaches the observer (magenta) or misses (grey).
	emit_idx: loop indices of the emitting segment. Returns the sky figure (and the 3D figure too if neither path is given)."""
	from mpl_toolkits.mplot3d.art3d import Line3DCollection
	from matplotlib.lines import Line2D
	X=loop['xyz'];Bm=loop['Bmag'];F=loop['feet'];E=np.asarray([] if emit_idx is None else emit_idx,int)
	if cam is None:
		dl=(loop['lon']-view_lon_deg+180)%360-180;cam=(np.clip(0.5*(view_lat_deg+loop['lat'])+20,-89,89),view_lon_deg+dl/2-40*(1-abs(dl)/180))
	ce,ca=float(cam[0]),float(cam[1]);hid=lambda Y:~visibility(Y,ce,ca)[0]
	norm=plt.matplotlib.colors.LogNorm(max(Bm.min(),1e-3),Bm.max());cm=plt.get_cmap('jet_r')
	wrap=lambda T,w:'\n'.join(textwrap.fill(x,w) for x in T.split('\n'))
	fig3=plt.figure(figsize=(10,10.5));a=fig3.add_subplot(projection='3d');a.computed_zorder=False
	seg=lambda Y:np.stack([Y[:-1],Y[1:]],1);lc=lambda S,z,**k:a.add_collection3d(Line3DCollection(S,zorder=z,**k)) if len(S) else None
	gl=[];t=np.radians(np.linspace(-90,90,91));t2=np.radians(np.linspace(0,360,181))
	for lo in np.radians(np.arange(-180,180,grid_step)):gl.append(seg(np.c_[np.cos(t)*np.cos(lo),np.cos(t)*np.sin(lo),np.sin(t)]))
	for la in np.radians(np.arange(-90+grid_step,90,grid_step)):gl.append(seg(np.c_[np.cos(la)*np.cos(t2),np.cos(la)*np.sin(t2),np.full_like(t2,np.sin(la))]))
	G=np.concatenate(gl);gh=hid(G.mean(1)*1.0001)
	L=seg(X);lh=hid(L.mean(1));Lc=cm(norm(0.5*(Bm[:-1]+Bm[1:])));ee=np.zeros(len(L),bool)
	if len(E):ee[E.min():E.max()]=True
	Rz=max(1.5,1.3*np.abs(X[E]).max()) if (not loop['closed'] and len(E)) else None  # open field: zoom to the star and the emitting segment
	inb=(lambda S:np.all(np.abs(S)<=Rz,axis=(1,2))) if Rz else (lambda S:np.ones(len(S),bool))
	k=inb(L);L,lh,Lc,ee=L[k],lh[k],Lc[k],ee[k]
	# drawn back to front: far-side grid and hidden loop parts, the sphere, then the near side
	lc(G[gh],1,colors='0.7',lw=0.3,alpha=0.5);lc(L[ee&lh],2,colors='m',lw=4,alpha=0.15);lc(L[lh],3,colors=Lc[lh],lw=1.2,alpha=0.4,linestyles='--')
	if loop['dipole_pos'] is not None:a.scatter(*loop['dipole_pos'],c='k',marker='x',s=40,zorder=4)
	u=np.linspace(0,2*np.pi,72);v=np.linspace(0,np.pi,36)
	a.plot_surface(np.outer(np.cos(u),np.sin(v)),np.outer(np.sin(u),np.sin(v)),np.outer(np.ones_like(u),np.cos(v)),color='orange',alpha=0.35,lw=0,shade=False,zorder=5)
	TB=loop.get('tube')
	if TB is not None:  # open tube: its edge field lines
		TS=np.concatenate([seg(Y) for Y in TB[::3]]);TS=TS[inb(TS)];th_=hid(TS.mean(1));lc(TS[th_],2,colors='0.45',lw=0.5,alpha=0.3,linestyles='--');lc(TS[~th_],6,colors='0.35',lw=0.7)
	lc(G[~gh],6,colors='0.4',lw=0.4);lc(L[ee&~lh],7,colors='m',lw=7,alpha=0.55);lc(L[~lh],8,colors=Lc[~lh],lw=2.4)
	fh=hid(F);a.scatter(*F[~fh].T,c='k',s=30,zorder=9);a.scatter(*F[fh].T,facecolors='none',edgecolors='k',s=30,zorder=4)
	ext=Rz if Rz else max(1.15,np.linalg.norm(X if loop.get('tube') is None else np.r_[X,loop['tube'].reshape(-1,3)],axis=1).max()*1.05);o,_,e1,e2=ar_basis(view_lat_deg,view_lon_deg,0.0)
	lim=np.cos(t2)[:,None]*e1+np.sin(t2)[:,None]*e2;lh2=hid(lim*1.0001)  # observer's limb: the great circle that bounds the hemisphere facing the observer
	a.plot(*np.where(lh2[:,None],np.nan,lim).T,'b--',lw=1.2,zorder=8);a.plot(*np.where(lh2[:,None],lim,np.nan).T,'b--',lw=0.8,alpha=0.3,zorder=1)
	tip=observer_arrow(a,o,max(0.8,0.3*ext),hid(o[None]*1.0001)[0],fs=FS3E['legend'])
	cv=np.array([np.cos(np.radians(ce))*np.cos(np.radians(ca)),np.cos(np.radians(ce))*np.sin(np.radians(ca)),np.sin(np.radians(ce))])  # toward the camera
	T=loop['tangent'];sl=np.r_[0,np.cumsum(np.linalg.norm(np.diff(X,axis=0),axis=1))]  # arc length along the path [R*]
	if not len(E):i0=int(np.argmax(loop['h']));i1=int(np.searchsorted(sl,sl[i0]+0.3))
	elif loop['closed']:k=len(E);i0,i1=int(E[k//10]),int(E[(7*k)//10])  # along the emitting segment
	elif np.dot(T[E.min()],X[E.min()])<0:i1=int(E.min());i0=int(np.searchsorted(sl,sl[i1]-0.12*ext))  # open, moving down: above the segment, ending at its start
	else:i0=int(E.max());i1=int(np.searchsorted(sl,sl[i0]+0.12*ext))  # open, moving up: beyond the segment end
	i0,i1=max(i0,0),min(max(i1,i0+2),len(X)-1);P=X[i0:i1+1];n=np.cross(T[i0:i1+1],cv);n/=np.maximum(np.linalg.norm(n,axis=1),1e-9)[:,None]
	P=P+0.04*ext*n  # progenitor motion: a thin curve beside the field line, following it, with a cone head along the local field
	a.plot(*P.T,color='k',lw=1.5,zorder=11);hl=0.12*min(sl[i1]-sl[i0],0.5)+0.03*ext;arrow3d(a,P[-1]-hl*T[i1],hl*T[i1],'k',z=11,head=1.0,radius=0.3)
	a.view_init(elev=ce,azim=ca);box3d(a,np.concatenate([X,F,np.r_[np.eye(3),-np.eye(3)],tip[None]]+([] if loop.get('tube') is None else [loop['tube'].reshape(-1,3)])) if Rz is None else np.r_[F,np.r_[np.eye(3),-np.eye(3)],tip[None],L.reshape(-1,3),TS.reshape(-1,3) if TB is not None else np.zeros((0,3))])
	a.set_xlabel('x (R$_\\star$)',fontsize=FS3E['label'],labelpad=14);a.set_ylabel('y (R$_\\star$)',fontsize=FS3E['label'],labelpad=14);a.set_zlabel('z (R$_\\star$)',fontsize=FS3E['label'],labelpad=12);a.tick_params(labelsize=FS3E['tick'])
	a.set_title('3D view (camera lat %.0f$^\\circ$, lon %.0f$^\\circ$); faint dashed = behind the star'%(ce,ca),fontsize=FS3E['title'])
	hd=[Line2D([],[],c='m',lw=6,alpha=0.55,label='emitting segment'),Line2D([],[],c='k',lw=2,label='progenitor motion'),Line2D([],[],c='b',ls='--',label="observer's limb"),
		Line2D([],[],ls='',marker='o',c='k',label='footpoint (open: hidden)')]+([Line2D([],[],c='0.35',lw=0.8,label='open tube edge field lines')] if TB is not None else [])+([Line2D([],[],ls='',marker='x',c='k',label='buried dipole')] if loop['dipole_pos'] is not None else [])
	a.legend(handles=hd,loc='upper center',bbox_to_anchor=(0.5,-0.08),ncol=2,fontsize=FS3E['legend'])  # legend below the 3D box
	cb=fig3.colorbar(plt.cm.ScalarMappable(norm=norm,cmap=cm),ax=a,shrink=0.55,pad=0.08);cb.set_label(B_label,fontsize=FS3E['cbar']);cb.ax.tick_params(labelsize=FS3E['cbar'])
	fig3.suptitle(wrap(title,85));finish(fig3)
	if savepath or savepath_3d:fig3.savefig(savepath_3d or os.path.splitext(savepath)[0]+'_3D.png',dpi=130,bbox_inches='tight',pad_inches=0.3);plt.close(fig3)
	if beam_deg is None:beams=()
	fig=plt.figure(figsize=(9,8.4) if len(beams)<2 else (15,8.0))
	o,_,e1,e2=ar_basis(view_lat_deg,view_lon_deg,0.0)  # sky axes: e_lon (right), e_lat (north)
	ob=observability(X,loop['tangent'],view_lat_deg,view_lon_deg,beam_deg);vis=ob['unocculted'];px,py=X@e1,X@e2;nan=lambda k,y:np.where(k,y,np.nan)
	fv=visibility(F,view_lat_deg,view_lon_deg)[0];core=np.r_[X if loop['closed'] or not len(E) else X[E],F]
	xl,yl=sky_limits(core,[] if loop.get('tube') is None else list(loop['tube']),e1,e2);t=np.linspace(0,2*np.pi,300)
	bt=dict(par='Beam along the motion ($\\leq$%g$^\\circ$)',perp='Beam perpendicular to the motion (90$\\pm$%g$^\\circ$)')
	panels=[('Observer view (lat %g$^\\circ$, lon %g$^\\circ$)'%(view_lat_deg,view_lon_deg),None,'emitting, visible','')] if not beams else [
		('(%s) '%'bc'[k]+bt[x]%beam_deg,ob[x],'beam reaches observer','beam misses observer') for k,x in enumerate(beams)]
	for q,(ttl2,bm,lab1,lab2) in enumerate(panels):
		b=fig.add_subplot(1,len(panels),q+1);b.fill(np.cos(t),np.sin(t),color='orange',alpha=0.25);b.plot(np.cos(t),np.sin(t),'k',lw=0.8)
		def ln(k,x,y,*arg,**kw):
			if k.any():b.plot(nan(k,x),nan(k,y),*arg,**kw)
		for k,Y in enumerate([] if TB is None else TB[::3]):  # open tube: edge field lines
			tv=visibility(Y,view_lat_deg,view_lon_deg)[0];ln(tv,Y@e1,Y@e2,color='0.4',lw=0.6,label='open tube edge' if k==0 else None);ln(~tv,Y@e1,Y@e2,color='0.4',ls='--',lw=0.5,alpha=0.4)
		ln(vis,px,py,color='g',lw=1.5,label='loop, visible');ln(~vis,px,py,color='g',ls='--',lw=1,alpha=0.5,label='loop, behind the star')
		if len(E):
			ex,ey=px[E],py[E];v=vis[E];hit=v if bm is None else v&bm[E]
			ln(hit,ex,ey,'m',lw=3.5,label=lab1);ln(v&~hit,ex,ey,color='0.55',lw=3.5,label=lab2);ln(~v,ex,ey,'m--',lw=1.5,alpha=0.5,label='emitting, behind the star')
			ttl2+='\n'+(('emitting segment visible: %.0f%%'%(100*v.mean())) if bm is None else ('beam reaches observer: %.0f%% of the emitting segment'%(100*hit.mean())))
		b.scatter(F@e1,F@e2,s=30,facecolors=['k' if f else 'none' for f in fv],edgecolors='k',zorder=5,label='footpoint (open: hidden)')
		b.set_aspect('equal');b.set_xlim(*xl);b.set_ylim(*yl);b.legend(loc='upper center',bbox_to_anchor=(0.5,-0.2),ncol=2,borderaxespad=0)  # legend below the panel
		b.set_xlabel('sky-plane x (R$_\\star$)');b.set_ylabel('sky-plane y (R$_\\star$)');b.set_title(ttl2)
	fig.suptitle(wrap(title,85 if len(beams)<2 else 140));finish(fig)
	if savepath:fig.savefig(savepath,dpi=130)
	return fig if (savepath or savepath_3d) else (fig,fig3)
