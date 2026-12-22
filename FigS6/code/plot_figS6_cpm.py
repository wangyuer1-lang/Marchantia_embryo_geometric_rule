import sys, numpy as np, pandas as pd, matplotlib as mpl
mpl.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Polygon, Circle, Ellipse, FancyArrowPatch
from matplotlib.legend_handler import HandlerPatch
# usage: python plot_figS6_cpm.py [cpm_csv] [output_prefix] [mode]
# defaults: ../data/cpm_area_distance_angle_16cell.csv, FigS6_cpm (current folder), pct
# mode: pct (area percentile within the cell, used for Fig. S6) or piR2 (area / pi R^2)
import os
_here=os.path.dirname(os.path.abspath(__file__))
_args=sys.argv[1:]+[None]*3
cpm_csv=_args[0] or os.path.join(_here,'..','data','cpm_area_distance_angle_16cell.csv')
out=_args[1] or 'FigS6_cpm'
mode=_args[2] or 'pct'
FS=7
mpl.rcParams.update({"font.family":"serif","font.serif":["Times New Roman"],"font.size":FS,"axes.linewidth":0.8,
 "axes.spines.top":False,"axes.spines.right":False,"pdf.fonttype":42,"svg.fonttype":"none",
 "mathtext.fontset":"custom","mathtext.rm":"Times New Roman","mathtext.it":"Times New Roman:italic"})
d=pd.read_csv(cpm_csv); d=d[d.wang_group.isin(['MP_no','MP_inner','AT_upper'])].copy()
X,Y='angle_to_real_deg','dist_min_from_real_center_over_R'
if mode=='pct':
    d['col']=d.groupby('name')['area_over_real'].rank(method='average',pct=False)
    d['col']=(d['col']-1)/(d.groupby('name')['col'].transform('max')-1)*100
    norm=mpl.colors.Normalize(0,100); TICKS=[0,25,50,75,100]; CBLAB='Area percentile within the cell (%)'
else:
    d['col']=d['area_over_real']*d.real_area_vox2/(np.pi*d.mother_R_vox**2)
    norm=mpl.colors.Normalize(0.45,1.0); TICKS=[0.5,0.6,0.7,0.8,0.9,1.0]; CBLAB='Plane area / $\\pi R^2$'
cmap=mpl.colors.LinearSegmentedColormap.from_list('plasma_cut',mpl.colormaps['plasma'](np.linspace(0.85,0.0,256)))
G=[('MP_no','$\\it{Marchantia}$ no inner/outer'),('MP_inner','$\\it{Marchantia}$ inner/outer'),('AT_upper','$\\it{Arabidopsis}$ upper tier')]
CELL_FILL, EDGE, OBS, CPM = "#EEF0F3", "#49434B", "#A6A6A6", "#000000"
W, H = 17.3, 7.4
fig=plt.figure(figsize=(W/2.54,H/2.54))
def axcm(x,y,w,h): return fig.add_axes([x/W,1-(y+h)/H,w/W,h/H])
# ---------------------------------------------------------------- cell icon (Fig. 6 style)
t_=np.linspace(-1,1,41)
CELL=np.r_[np.c_[1.15*t_,1.55+0.22*(1-t_**2)],[[0.0,0.0]]]
WC=np.array([0.0,0.95])                                          # actual plane centroid
def chord(p,deg):
    v=np.array([np.cos(np.deg2rad(deg)),np.sin(np.deg2rad(deg))]); ends=[]
    for sg in (1,-1):
        best=np.inf
        for q0,q1 in zip(CELL,np.roll(CELL,-1,0)):
            e=q1-q0; M=np.array([[sg*v[0],-e[0]],[sg*v[1],-e[1]]])
            if abs(np.linalg.det(M))<1e-12: continue
            tt,ww=np.linalg.solve(M,q0-p)
            if tt>1e-9 and -1e-9<=ww<=1+1e-9: best=min(best,tt)
        ends.append(p+sg*best*v)
    return np.array(ends)
def icon(box,cpm_point,cpm_deg,real_c=WC,real_deg=0):
    a=axcm(*box); a.axis('off'); a.set_aspect('equal'); a.set_xlim(-1.35,1.35); a.set_ylim(-0.1,2.0)
    a.add_patch(Polygon(CELL,closed=True,facecolor=CELL_FILL,edgecolor='none',zorder=1))
    a.plot(*chord(np.asarray(cpm_point,float),cpm_deg).T,color=CPM,lw=1.0,solid_capstyle='butt',zorder=3)
    a.add_patch(Polygon(CELL,closed=True,facecolor='none',edgecolor=EDGE,lw=0.6,zorder=4))
    a.add_patch(Circle(real_c,0.11,facecolor='white',edgecolor='k',lw=0.5,zorder=5))
    th=np.deg2rad(cpm_deg); v=np.array([np.cos(th),np.sin(th)]); p0=np.asarray(cpm_point,float)
    foot=p0+np.dot(CC-p0,v)*v; dv=foot-CC; dl=np.linalg.norm(dv)
    if False:                                                     # arrows removed (2026-12-07)
        u_=dv/dl
        a.add_patch(FancyArrowPatch(tuple(CC+u_*0.13),tuple(foot-u_*0.03),arrowstyle='-|>',mutation_scale=4.5,lw=0.6,
                                    color='k',shrinkA=0,shrinkB=0,zorder=6))
IW,IH=0.95,0.75
# ---------------------------------------------------------------- panels
AX0,AY,AW,AH,GAP=2.35,0.8,3.65,4.4,1.12
axs=[axcm(AX0+i*(AW+GAP),AY,AW,AH) for i in range(3)]
rows=[]
for i,(a,(g,lab)) in enumerate(zip(axs,G)):
    q=d[d.wang_group==g].sort_values('col',ascending=False)       # smallest areas drawn on top
    a.scatter(q[X],q[Y],c=q['col'],cmap=cmap,norm=norm,s=1.5,lw=0,alpha=0.75,zorder=2,rasterized=True)
    r=q.drop_duplicates('name').real_center_to_real_surface_over_R
    r=q.drop_duplicates('name').real_center_to_real_surface_over_R
    a.scatter(np.full(len(r),-2.6),r,marker='>',s=10,facecolor='k',edgecolor='w',lw=0.3,clip_on=False,zorder=8)
    a.set_title(lab,fontsize=FS,pad=4)
    a.set_xlim(0,90); a.set_ylim(0.8,0); a.set_xticks([0,30,60,90]); a.set_yticks([0,0.2,0.4,0.6,0.8])
    if i: a.set_yticklabels([])
    rows.append(q.assign(group=g)[['name','group',X,Y,'area_over_real','col']])
pd.concat(rows).to_csv(out+'_data.csv',index=False)
# x label; icons (0 and 90 degrees) under each panel
fig.text((AX0+1.5*AW+GAP)/W,1-(AY+AH+1.25)/H,'Angle to the actual division plane (°)',ha='center',va='top')
from matplotlib.path import Path as _P
_gx,_gy=np.meshgrid(np.linspace(-1.2,1.2,481),np.linspace(0,1.8,361)); _pts=np.c_[_gx.ravel(),_gy.ravel()]
_in=_P(CELL).contains_points(_pts); _tip=(_pts[_in][:,1]<WC[1]).mean()
_xs=np.sort(_pts[_in][:,0]); XSIDE=_xs[int(len(_xs)*(1-_tip))]      # 90 degree plane cutting off the same volume fraction
_ys=np.sort(_pts[_in][:,1]); YHALF=_ys[len(_ys)//2]                 # horizontal cut giving two equal halves
VC=np.array([0.0,0.9])                                              # anticlinal (no inner/outer) actual plane centroid
# per group: (actual plane centroid, actual plane direction, CPM plane at 0 deg, CPM plane at 90 deg)
CC=np.array([0.0,_pts[_in][:,1].mean()])                           # cell centre (area centroid of the icon)
WI=np.array([0.0,0.68])                                             # inner/outer actual plane centroid, inward of the cell centre
GEOM={'MP_no':(CC,90,(CC,90),(CC,0)),
      'MP_inner':(WI,0,(WI,0),(WI,90)),
      'AT_upper':(WI,0,(WI,0),(WI,90))}
for i,(g,lab) in enumerate(G):
    rc,rd,c0,c90=GEOM[g]; x0=AX0+i*(AW+GAP)
    icon((x0-0.12,AY+AH+0.38,IW,IH),*c0,rc,rd); icon((x0+AW-IW+0.12,AY+AH+0.38,IW,IH),*c90,rc,rd)
# y label and icons: distance 0 at the top, far at the bottom (plane shifted downward)
axs[0].set_ylabel('Distance from the actual division plane centroid / R',labelpad=FS*1.0+IW/2.54*72)
for i,(g,lab) in enumerate(G):
    rc,rd,c0,c90=GEOM[g]; xi=AX0+i*(AW+GAP)-(0.55 if i==0 else 0.12)-IW
    shift=(CC-rc) if rd==0 else np.array([0.5,0.0])                # periclinal: far = through the cell centre
    icon((xi,AY-IH/2,IW,IH),rc,rd,rc,rd); icon((xi,AY+AH-IH/2,IW,IH),rc+shift,rd,rc,rd)
# arrows between the paired icons, as in Fig. 5 icon rows (-|>, 0.8 pt, #4D4D4D): from the actual-plane state (0) outward
def farrow(x1,y1,x2,y2):
    fig.add_artist(FancyArrowPatch((x1/W,1-y1/H),(x2/W,1-y2/H),transform=fig.transFigure,arrowstyle='<|-|>',
                                   mutation_scale=7,lw=0.8,color='#4D4D4D'))
for i in range(3):
    x0=AX0+i*(AW+GAP); yx=AY+AH+0.38+IH/2
    farrow(x0-0.12+IW+0.1,yx,x0+AW-IW+0.12-0.1,yx)                          # x: 0 deg -> 90 deg
    xi=x0-(0.55 if i==0 else 0.12)-IW/2
    farrow(xi,AY+IH/2+0.1,xi,AY+AH-IH/2-0.1)                                 # y: 0 -> far
# colorbar
CBX,CBY,CBW,CBH=AX0+3*AW+2*GAP+0.3,AY+0.6,0.2,3.2
cax=axcm(CBX,CBY,CBW,CBH)
cb=fig.colorbar(mpl.cm.ScalarMappable(norm,cmap),cax=cax,ticks=TICKS)
cb.outline.set_linewidth(0.5); cax.invert_yaxis()                   # smallest area at the top, like the target corner
cb.set_label(CBLAB,labelpad=3)
from matplotlib.legend_handler import HandlerTuple
fig.legend(handles=[Line2D([],[],ls='',marker='>',ms=4,mfc='k',mec='none'),
                    (Line2D([],[],ls='',marker='o',ms=2,mfc='#7F7F7F',mec='none'),Line2D([],[],color=CPM,lw=1.0)),
                    Line2D([],[],ls='',marker='o',ms=4,mfc='w',mec='k',mew=0.5)],
           labels=['Actual division plane','Simulated plane','Actual division plane centroid'],
           handler_map={tuple:HandlerTuple(ndivide=None,pad=0.6)},
           loc='lower center',ncol=3,frameon=False,bbox_to_anchor=(0.5,0.0),handletextpad=0.5,columnspacing=2.0,handlelength=3.0)
fig.savefig(out+'.png',dpi=600); fig.savefig(out+'.pdf',dpi=600)
