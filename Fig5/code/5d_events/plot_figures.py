from pathlib import Path
import json,html
import numpy as np,pandas as pd
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.patches import PathPatch,FancyArrowPatch,Circle
from matplotlib.path import Path as MPath
from scipy.stats import gaussian_kde
HERE=Path('<local>/fig5-inner-20261007');ROOT=HERE.parents[1];OUT=ROOT/'outputs/Fig5_inner_outer_reanalysis_20261007';FIG=OUT/'figures';FIG.mkdir(exist_ok=True)
d=pd.read_csv(OUT/'events.csv');tests=pd.read_csv(OUT/'statistical_tests.csv')
plt.rcParams.update({'font.family':'Times New Roman','font.size':9,'axes.labelsize':9,'xtick.labelsize':8.5,'ytick.labelsize':8.5,'axes.linewidth':.65,'xtick.major.width':.6,'ytick.major.width':.6,'xtick.major.size':3,'ytick.major.size':3,'svg.fonttype':'none','pdf.fonttype':42,'savefig.facecolor':'white','text.usetex':False})
ORANGE='#D9700E';GREEN='#009E73';INK='#242424';GRAY='#D9D9D9';ORDER=['MP_no','MP_inner','AT_upper','AT_lower']
labels=['No inner\ncell','Inner cell\nformed','Upper','Lower'];colors=[ORANGE,ORANGE,GREEN,GREEN]
rng=np.random.default_rng(20261007);catalog=[]
def save(fig,stem,title,notes):
    fig.savefig(FIG/(stem+'.svg'));fig.savefig(FIG/(stem+'.png'),dpi=220);fig.savefig(FIG/(stem+'.pdf'))
    catalog.append({'stem':stem,'title':title,'notes':notes,'svg':str(FIG/(stem+'.svg'))});plt.close(fig)
def canvas(letter,title):
    f=plt.figure(figsize=(5,3.611111));f.text(.065,.91,'('+letter+')',weight='bold',fontsize=10)
    f.text(.55,.91,title,ha='center',va='center',weight='bold',fontsize=9.5)
    return f
def frame(ax):
    ax.spines[['top','right']].set_visible(False);ax.tick_params(direction='out',pad=3)
    ax.xaxis.labelpad=5;ax.yaxis.labelpad=7
def distribution(ax,y,x,color,marker='o',width=.62,points=True):
    y=np.asarray(y,float);y=y[np.isfinite(y)]
    if len(y)>2 and np.ptp(y)>0:
        grid=np.linspace(y.min(),y.max(),100);v=gaussian_kde(y)(grid);v=v/v.max()*width/2
        ax.fill_betweenx(grid,x-v,x+v,color=GRAY,edgecolor='#7C7C7C',lw=.55,zorder=1)
    ax.boxplot(y,positions=[x],widths=.13,showfliers=False,patch_artist=True,manage_ticks=False,boxprops={'facecolor':'white','edgecolor':INK,'linewidth':.7},medianprops={'color':INK,'linewidth':1},whiskerprops={'color':INK,'linewidth':.6},capprops={'color':INK,'linewidth':.6},zorder=2)
    if points:
        # Fixed random seed; spread evenly on both sides of the category center.
        jitter=rng.uniform(-.12,.12,len(y));jitter-=jitter.mean()
        ax.scatter(x+jitter,y,s=8,c=color,marker=marker,edgecolors='none',alpha=.9,zorder=3)
def count(ax,x,frame_n,frame_emb,y=1.02):
    ax.text(x,y,f'n = {frame_n}, N = {frame_emb}',transform=ax.get_xaxis_transform(),ha='center',va='bottom',fontsize=7.5)
def four(letter,title,metric,ylab,ylim,ticks,stem,notes,zero=False):
    f=canvas(letter,title);ax=f.add_axes([.17,.24,.77,.55]);frame(ax)
    for i,(group,c) in enumerate(zip(ORDER,colors),1):
        g=d[d.group==group];distribution(ax,g[metric],i,c,'o' if group=='MP_no' else '^');count(ax,i,len(g),g.specimen.nunique())
    ax.set(xlim=(.5,4.5),ylim=ylim,xticks=range(1,5),xticklabels=labels,yticks=ticks,ylabel=ylab)
    ax.text(1.5,-.24,'Marchantia',transform=ax.get_xaxis_transform(),ha='center',fontstyle='italic')
    ax.text(3.5,-.24,'Arabidopsis',transform=ax.get_xaxis_transform(),ha='center',fontstyle='italic')
    if zero:ax.axhline(0,color='#606060',ls=(0,(3,3)),lw=.6,zorder=0)
    save(f,stem,title,notes+' Gray violins show KDE clipped to observed ranges. Boxes: median, quartiles and 1.5 IQR whiskers. Points: division events. n = events, N = embryos. Inference uses embryo summaries, not independent event-level replicates.')

# Explanatory cross-sections, kept as native paths and editable labels in PPT.
f=canvas('a','Division outcome and centroid displacement');ax=f.add_axes([.05,.08,.9,.74]);ax.set(xlim=(0,10),ylim=(0,6));ax.axis('off')
def line(x,y,**kw):ax.plot(x,y,clip_on=False,**kw)
def txt(x,y,s,**kw):ax.text(x,y,s,ha='center',va='center',**kw)
def mother(cx,inner):
    verts=[(cx-1.22,4.4),(cx-1.05,5.8),(cx+1.05,5.8),(cx+1.22,4.4),(cx+1.10,2.7),(cx+.4,1.3),(cx,.95),(cx-.4,1.3),(cx-1.1,2.7),(cx-1.22,4.4)]
    codes=[MPath.MOVETO]+[MPath.CURVE4]*9
    ax.add_patch(PathPatch(MPath(verts,codes),facecolor='#F8E6D6',edgecolor='#4A4A4A',lw=.85))
    if inner:
        wall=MPath([(cx-.9804,2.9413),(cx-.4,2.62),(cx+.4,2.62),(cx+.9804,2.9413)],[MPath.MOVETO]+[MPath.CURVE4]*3)
        lower=MPath([(cx-.9804,2.9413),(cx-.4,2.62),(cx+.4,2.62),(cx+.9804,2.9413),(cx+.688,2.002),(cx+.28,1.195),(cx,.95),(cx-.28,1.195),(cx-.688,2.002),(cx-.9804,2.9413)],[MPath.MOVETO]+[MPath.CURVE4]*9)
        ax.add_patch(PathPatch(lower,facecolor='#F1BC8F',edgecolor='none'))
        c=(cx,3.55);q=(cx,2.7025)
        txt(cx+.65,3.95,'Outer',fontsize=8.5);txt(cx,1.95,'Inner',fontsize=8.5)
    else:
        wall=MPath([(cx+.16,5.445),(cx+.40,4.0),(cx+.15,2.8),(cx-.48,1.70)],[MPath.MOVETO]+[MPath.CURVE4]*3)
        c=(cx,3.55);q=(cx+.21,3.53)
        txt(cx-.63,3.05,'Outer',fontsize=8.5);txt(cx+.63,3.05,'Outer',fontsize=8.5)
    ax.add_patch(PathPatch(MPath(verts,codes),facecolor='none',edgecolor='#4A4A4A',lw=.85))
    ax.add_patch(PathPatch(wall,facecolor='none',edgecolor=ORANGE,lw=1.25))
    ax.scatter(*c,s=17,c=INK,zorder=5);ax.scatter(*q,s=19,facecolors='white',edgecolors=ORANGE,linewidths=.9,zorder=6)
    txt(c[0]-.30,c[1]+.18,'C',fontsize=9,fontstyle='italic');txt(q[0]+.3,q[1]-.13,'Q',fontsize=9,fontstyle='italic')
    line([c[0],q[0]],[c[1],q[1]],color=INK,lw=1)
    if inner:txt(cx-.25,3.10,'d',fontsize=9,fontstyle='italic')
    txt(cx,5.76,'Inner cell formed' if inner else 'No inner cell',weight='bold',fontsize=9)
mother(2,False);mother(6.1,True)
ax.annotate('',xy=(8.35,1.6),xytext=(8.35,4.7),arrowprops={'arrowstyle':'-|>','lw':.9,'color':INK})
txt(8.35,5.0,'Exterior',fontsize=8.5);txt(8.35,1.15,'Interior / tip',fontsize=8.5);txt(8.7,3.15,'u',fontsize=9,fontstyle='italic')
txt(4.2,.38,'C: mother-cell volume centroid    Q: nearest point on the division wall',fontsize=8)
save(f,'a_measurement_schematic','Division outcome and centroid displacement','Idealized two-dimensional schematic sections, not measured samples. The shared wall is allowed to be curved. C is the volume centroid of the reconstructed mother (union of daughters). Q is the nearest point on the observed triangular wall. d = ||Q - C||. u points from the external surface toward the interior/tip. Primary distance d/R, radial offset ((Q-C) dot u)/R, R=(3V/(4pi))^(1/3). Positive radial offset is inward. The surface centroid used by the flat-plane simulation is a different point; it is not substituted for Q.')

f=canvas('b','Marchantia daughter-cell volumes')
for j,group in enumerate(['MP_no','MP_inner']):
    ax=f.add_axes([.16+j*.43,.23,.33,.56]);frame(ax);g=d[d.group==group]
    columns=['smaller_volume','larger_volume'] if group=='MP_no' else ['inner_volume','outer_volume']
    for _,r in g.iterrows():ax.plot([1,2],[r[columns[0]]/1000,r[columns[1]]/1000],color='#AFAFAF',alpha=.45,lw=.4,zorder=0)
    for x,col in enumerate(columns,1):distribution(ax,g[col]/1000,x,ORANGE,'o' if group=='MP_no' else '^',width=.58)
    ax.set(xlim=(.5,2.5),ylim=(0,9),yticks=[0,2,4,6,8],xticks=[1,2],xticklabels=['Smaller\nouter','Larger\nouter'] if group=='MP_no' else ['Inner','Outer'])
    ax.set_title('No inner cell' if group=='MP_no' else 'Inner cell formed',fontsize=8.5,pad=15)
    count(ax,1.5,len(g),g.specimen.nunique())
    if j==0:ax.set_ylabel('Cell volume (10³ µm³)')
    else:ax.tick_params(labelleft=False)
save(f,'b_daughter_volumes','Marchantia daughter-cell volumes','Only Marchantia fourth-division daughter pairs are plotted. No-inner events: 60 pairs / 10 embryos, displayed as smaller outer and larger outer daughters; these labels are defined by size, so no small-vs-large hypothesis test is performed. Inner-forming events: 18 pairs / 7 embryos, paired by actual inner/outer identity, all inner daughters are smaller. Thin gray segments join sisters. Units verified from source TIFF micron calibration and mesh-to-image extents. Inference for inner-minus-outer volume uses within-embryo median paired differences (two-sided exact Wilcoxon P=0.015625).')

f=canvas('c','Marchantia daughter-volume ratio');ax=f.add_axes([.20,.23,.66,.56]);frame(ax)
for i,gp in enumerate(['MP_no','MP_inner'],1):
    g=d[d.group==gp];distribution(ax,g.volume_ratio,i,ORANGE,'o' if gp=='MP_no' else '^',width=.65);count(ax,i,len(g),g.specimen.nunique())
ax.set(xlim=(.4,2.6),ylim=(0,1.03),yticks=[0,.25,.5,.75,1],xticks=[1,2],xticklabels=['No inner cell','Inner cell formed'],ylabel='Volume ratio (smaller / larger)')
save(f,'c_volume_ratio','Marchantia daughter-volume ratio','Vsmaller/Vlarger is calculated once per sister pair, with the same definition in both outcome groups. 1 means equal volumes. This is not inner/outer for the no-inner group, because both daughters retain exterior exposure. All 18 inner daughters are the smaller daughter, so the ratio equals Vinner/Vouter for the inner-forming group. Event medians: 0.6531 without inner formation, 0.3571 with inner formation. Seven embryos contain both outcomes. Within-embryo contrast P=0.015625, Holm P=0.0625 across four Marchantia geometry/volume comparisons; evidence remains exploratory.')

four('d','Distance to the actual division wall','actual_distance_R','Centroid–wall distance / R',(0,.67),[0,.2,.4,.6],'d_actual_wall_distance','Distance is the continuous Euclidean nearest-point distance from the reconstructed mother volume centroid to the observed shared triangular wall, not to a PCA plane or the wall centroid. Independent analytical point-to-triangle calculation agreed with PyVista to <3e-15 mesh units.')
four('e','Direction of centroid displacement','radial_offset_R','Radial offset / R (+ inward)',(-.26,.56),[-.2,0,.2,.4],'e_offset_direction','Positive = toward embryo interior / tip; negative = toward external epidermal surface. This is the inward-axis projection of the vector from C to the closest wall point Q, not the sign times the full distance. It deliberately does not measure lateral displacement. Near-zero values imply little radial component, even if total centroid-to-wall distance is nonzero. Sign robustness agrees with inner/outer daughter containment for all 82 inner-forming events; 9 no-inner events switch sign under a geometric alternative axis.',zero=True)
four('f','Division-wall nonplanarity','wall_RMS_R','Wall RMS / R',(0,.19),[0,.05,.1,.15],'f_wall_nonplanarity','Area-weighted continuous RMS distance of the entire observed triangular interface from its best-fitting plane, normalized by mother equivalent-sphere radius. This describes departure from planarity, not differential mean curvature. Nonzero values can include mesh irregularity and segmentation error; no binary flat/curved threshold is imposed.')

(HERE/'figure-catalog-base.json').write_text(json.dumps(catalog,ensure_ascii=False,indent=2),encoding='utf8')
print('Rendered',len(catalog),'scientific panels.')
