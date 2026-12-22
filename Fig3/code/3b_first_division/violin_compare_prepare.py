from pathlib import Path
import csv,json,shutil,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).parent
work=root/'violin-comparison'
dest=Path(r'<local>/Fig_v5_all_single_editable.pptx')
if not (work/'before.pptx').exists():shutil.copy2(dest,work/'before.pptx')
mpfile=Path(r'<local>/Fig_angle_histogram_data_raw_2cell_G1.csv')
mprows=list(csv.DictReader(mpfile.open(encoding='utf-8-sig')))
mp=np.array([float(r['angle_to_body_axis_deg']) for r in mprows])
atrows=list(csv.DictReader((work/'apical2_preliminary_angles.csv').open()))
included=[r for r in atrows if r['included']=='True']
at=np.array([float(r['angle_deg']) for r in included])
assert len(mp)==29 and len(at)>1
plt.rcParams.update({'font.family':'Times New Roman','font.size':8,'svg.fonttype':'none','axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65})
fig=plt.figure(figsize=(5,260/72))
rng=np.random.default_rng(7)
for i,(values,color,title,stage,ylabel) in enumerate([
    (mp,'#555555','Marchantia','2-cell embryo','Angle between first-division\nplane normal and body axis (°)'),
    (at,'#009E73','Arabidopsis','Apical 2-cell embryo','Angle between zygotic and\nfirst apical division planes (°)')]):
    ax=fig.add_axes([(57+i*181)/360,57/260,93/360,153/260])
    vp=ax.violinplot([values],positions=[0],widths=.68,showmeans=False,showmedians=False,showextrema=False,points=180,bw_method='scott')
    for b in vp['bodies']:
        b.set_facecolor('#D9D9D9');b.set_edgecolor('#808080');b.set_linewidth(.65);b.set_alpha(1)
    ax.boxplot([values],positions=[.05],widths=.12,showfliers=False,whis=(0,100),patch_artist=True,
        boxprops={'facecolor':'white','linewidth':.65},medianprops={'color':'black','linewidth':.8},whiskerprops={'linewidth':.65},capprops={'linewidth':.65})
    # Keep observations separate from the white quartile box.
    jitter=rng.uniform(-.05,.05,len(values))-.1
    ax.scatter(jitter,values,s=7,c=color,linewidths=0,zorder=4)
    ax.set(xlim=(-.58,.58),ylim=(0,90),yticks=[0,30,60,90],xticks=[])
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(axis='y',length=3,pad=2)
    ax.set_ylabel(ylabel,labelpad=7)
    ax.set_xlabel(stage,labelpad=8)
    ax.set_title(title,fontsize=9,fontstyle='italic',pad=27)
    ax.text(.5,1.045,f'n = {len(values)}',ha='center',va='bottom',fontstyle='italic',transform=ax.transAxes)
fig.text(20/360,1-26/260,'(c)',weight='bold',fontsize=9)
fig.text(.5,20/260,'Arabidopsis: preliminary basal-plane estimates.',ha='center',fontsize=8,color='#555555')
fig.savefig(work/'comparison.svg')
fig.savefig(work/'comparison.png',dpi=240)
plt.close(fig)
notes='''Two separate measurements on matching 0–90 degree axes. Descriptive comparison only; no between-species significance test.
Marchantia: n=29 embryos. Angle between the fitted first-division wall NORMAL and the body axis. This preserves the existing Fig. 3c data and definition (zero means a transverse first wall). Source: '''+str(mpfile)+'''
Arabidopsis: PRELIMINARY newly computed estimates, n={len(at)} apical 2-cell embryos. Acute angle between the first apical daughter interface and the retained basal surface of the embryo proper, used as a proxy for the zygotic first wall. These are not a previously validated angle table and need biological review before publication.
Methods: calibrated 3D label voxels; area-weighted least-squares plane at the shared daughter interface; basal side identified from original fluorescence stacks (suspensor on +image Y in these samples). Central basal cap selected independently of the daughter-interface orientation, elliptical radius 0.65 of the XZ half-extents. RANSAC plane residual tolerance 0.6 micrometre, followed by least-squares fitting. Exploratory quality screen: any basal-side crop contact, basal fit support below 90 percent, or over 3 degrees variation across central-cap radii 0.5, 0.6, 0.7, 0.8 excludes the sample. These are exploratory screen choices, not a validated error threshold. Direct inspection of central XY and ZY raw sections checked the retained basal reference. A cropped base must never be interpreted as the first wall.
Violin: Gaussian KDE, Scott bandwidth, trimmed to observed minimum and maximum. Box: first and third quartiles and median; whiskers: observed range; points: all embryos. Violin widths normalized separately; point jitter is display only.
No 90-degree complement is applied. The two y-axis quantities differ and should not be treated as the same response variable.
'''
notes=notes.replace('n={len(at)}',f'n={len(at)}')
notes+='\nMarchantia raw angles (degrees): '+', '.join(f'{v:.8f}' for v in mp)
notes+='\nArabidopsis included estimates:\n'+'\n'.join(f"{r['sample']}: {float(r['angle_deg']):.8f} degrees" for r in included)
notes+='\nArabidopsis excluded:\n'+'\n'.join(f"{r['sample']}: {r['exclusion']}" for r in atrows if r['included']!='True')
notes+='\nAnalysis and diagnostic files: '+str(work)+'; scripts: '+str(root/'apical2_measure.py')
(work/'notes.txt').write_text(notes,encoding='utf8')
(work/'source_manifest.json').write_text(json.dumps({'marchantia_source':str(mpfile),'marchantia_n':len(mp),'arabidopsis_n':len(at),'arabidopsis_status':'preliminary basal reference estimates','original_pptx_sha256':hashlib.sha256((work/'before.pptx').read_bytes()).hexdigest()},indent=2),encoding='utf8')
# Reuse the established SVG-to-editable-PPT conversion used throughout this deck.
code=(root/'svg_catalog.py').read_text(encoding='utf8')
start=code.index('files={');end=code.index('\ndef vals',start)
code=code[:start]+"files={'comparison.svg':work/'comparison.svg'}"+code[end:]
code=code.replace('work=Path(__file__).parent',f'work=Path({str(work)!r})')
exec(compile(code,str(root/'svg_catalog.py'),'exec'),{'__file__':str(root/'svg_catalog.py')})
