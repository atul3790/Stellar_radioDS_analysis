"""Common figure fonts of the pipeline (the paper-size fonts of the SGRE figures): axis labels 18, ticks 15,
panel titles 16, legends 13, figure title 14 (the long run descriptions), in-plot notes 12.
Importable: FS (sizes), FS3 and FS3E (3D-panel sizes), FONT_RC (matplotlib rc settings), fonts (decorator applying FONT_RC to a plotting function),
finish(fig) (fewer ticks on linear axes, roomy layout)."""
import functools
import numpy as np
import matplotlib.pyplot as plt
from matplotlib.ticker import MaxNLocator

FS=dict(label=18,tick=15,title=16,legend=13,sup=14,annot=12)
FS3=dict(label=15,tick=14,cbar=15,title=14)  # 3D panel of _Bfield: axis labels, ticks, colorbar, title
FS3E=dict(label=19,tick=18,cbar=19,title=16,legend=18)  # _emiss-reg_3D figure (3D view on its own)
FONT_RC={'axes.labelsize':FS['label'],'xtick.labelsize':FS['tick'],'ytick.labelsize':FS['tick'],'axes.titlesize':FS['title'],
	'legend.fontsize':FS['legend'],'legend.title_fontsize':FS['legend'],'figure.titlesize':FS['sup'],'font.size':FS['annot']}

def fonts(f):
	"""Run plotting function f (which builds and saves its figure) with FONT_RC; other plots are not affected."""
	@functools.wraps(f)
	def w(*a,**k):
		with plt.rc_context(FONT_RC):return f(*a,**k)
	return w

def _legends(ax):
	from matplotlib.legend import Legend
	L=[a for a in ax.artists if isinstance(a,Legend)];lg=ax.get_legend()
	return L+([lg] if lg is not None else [])

def _fit_legends(fig,step=0.12,itmax=25):
	"""Widen the y-limits of every 2D panel until no plotted line point lies inside its legend boxes: upper legends
	push the top limit up, lower legends the bottom limit down (log axes in log steps). Twin axes sharing the panel count."""
	for ax in fig.axes:
		if hasattr(ax,'zaxis') or ax.get_label()=='<colorbar>' or not _legends(ax):continue
		fig.canvas.draw();r=fig.canvas.get_renderer();inv=ax.transAxes.inverted()
		out=lambda e:e[0,0]>=0.99 or e[1,0]<=0.01 or e[0,1]>=0.99 or e[1,1]<=0.01
		if all(lg._bbox_to_anchor is not None and out(inv.transform(lg.get_window_extent(r))) for lg in _legends(ax)):continue  # legends outside the panel
		if ax.get_aspect()!='auto':ax.set_adjustable('datalim')  # equal-aspect (sky) panels: keep the box, zoom out
		fig.canvas.draw();r=fig.canvas.get_renderer();inv=ax.transAxes.inverted()
		for lg in _legends(ax):  # pin 'best' legends to their nearest corner so they do not chase the data
			if lg._loc==0:
				x0,y0,x1,y1=inv.transform(lg.get_window_extent(r)).ravel()
				lg.set_loc(('upper ' if (y0+y1)/2>0.5 else 'lower ')+('right' if (x0+x1)/2>0.5 else 'left'))
		owners=[a for a in fig.axes if not hasattr(a,'zaxis') and a.get_label()!='<colorbar>' and a.bbox.bounds==ax.bbox.bounds]
		for _ in range(itmax):
			fig.canvas.draw();r=fig.canvas.get_renderer();inv=ax.transAxes.inverted();hit=False
			for lg in _legends(ax):
				x0,y0,x1,y1=inv.transform(lg.get_window_extent(r)).ravel();up=(y0+y1)/2>0.5
				if x0>=0.99 or x1<=0.01 or y0>=0.99 or y1<=0.01:continue  # legend outside the axes
				for a in owners:
					P=[l.get_transform().transform(np.c_[l.get_xdata(),l.get_ydata()].astype(float)) for l in a.lines if len(l.get_xdata())>1]
					if not P:continue
					P=inv.transform(np.concatenate(P));P=P[np.all(np.isfinite(P),axis=1)]
					if not np.any((P[:,0]>x0-0.01)&(P[:,0]<x1+0.01)&(P[:,1]>y0-0.01)&(P[:,1]<y1+0.01)):continue
					hit=True;lo,hi=a.get_ylim()
					if a.get_yscale()=='log':
						f=(hi/lo)**step;a.set_ylim((lo,hi*f) if up else (lo/f,hi))
					else:
						d=step*(hi-lo);a.set_ylim((lo,hi+d) if up else (lo-d,hi))
			if not hit:break

def finish(fig,rect=None,nticks=5):
	"""Final layout: at most ~nticks major ticks on every linear axis (3D included; log axes and colorbars untouched),
	no grid lines on 2D panels, no y label repeated along a row, legends of 4+ entries in 2 columns (1 if 2 would not fit the panel; below the panel if even that is too wide), y-limits widened so legends sit in white space, and tight_layout with extra padding between and around the panels."""
	for ax in fig.axes:
		if ax.get_label()=='<colorbar>':continue  # leave colorbar ticks alone
		if not hasattr(ax,'zaxis'):ax.grid(False,which='both')  # no grids on 2D panels
		for name in (() if type(ax).__name__=='SecondaryAxis' else ('xaxis','yaxis','zaxis')):  # secondary (function) axes set their own ticks
			ax_=getattr(ax,name,None)
			if ax_ is not None and ax_.get_scale()=='linear':ax_.set_major_locator(MaxNLocator(nticks))
		lg=ax.get_legend()  # legends of 4+ entries in 2 columns (1 if 2 would not fit the panel; below the panel if even that is too wide), same place and font size
		if lg is not None and lg._bbox_to_anchor is None and len(lg.get_texts())>=4 and lg._ncols==1:  # anchored-outside legends stay as made
			H=getattr(lg,'legend_handles',None) or lg.legendHandles;L=[t.get_text() for t in lg.get_texts()];fs=lg.get_texts()[0].get_fontsize()
			l2=ax.legend(H,L,loc=lg._loc,ncol=2,fontsize=fs,columnspacing=1.2,handlelength=1.8);fig.canvas.draw()
			if l2.get_window_extent(fig.canvas.get_renderer()).width>0.97*ax.bbox.width:ax.legend(H,L,loc=lg._loc,fontsize=fs)  # too wide: 1 column
	A=sorted([a for a in fig.axes if not hasattr(a,'zaxis') and a.get_label()!='<colorbar>' and type(a).__name__!='SecondaryAxis'],key=lambda a:a.get_position().x0)
	for i,a in enumerate(A):  # a y label repeated from the panel to its left in the same row is dropped
		if any(abs(b.get_position().y0-a.get_position().y0)<0.02 and b.get_position().x0<a.get_position().x0 and b.get_ylabel()==a.get_ylabel()!='' for b in A[:i]):a.set_ylabel('')
	fig.canvas.draw();r=fig.canvas.get_renderer();bot=0.0
	for ax in fig.axes:  # a legend wider than its 2D panel becomes a figure legend across the bottom
		lg=ax.get_legend()
		if lg is None or hasattr(ax,'zaxis') or lg._bbox_to_anchor is not None or lg.get_window_extent(r).width<=0.97*ax.bbox.width:continue
		H=getattr(lg,'legend_handles',None) or lg.legendHandles;L=[t.get_text() for t in lg.get_texts()];fs=lg.get_texts()[0].get_fontsize();lg.remove()
		fl=fig.legend(H,L,loc='lower center',bbox_to_anchor=(0.5,0.005),fontsize=fs,ncol=2);fig.canvas.draw();bot=max(bot,fl.get_window_extent(r).height/fig.bbox.height+0.02)
	if bot:fig.set_figheight(fig.get_figheight()*(1+bot));bot/=1+bot  # taller figure: the panels keep their height
	rc=(0,0,1,1) if rect is None else tuple(rect);rc=(rc[0],max(rc[1],bot),rc[2],rc[3])
	tl=lambda:fig.tight_layout(pad=1.6,w_pad=3.0,h_pad=2.5,rect=rc)
	tl();_fit_legends(fig);tl()
