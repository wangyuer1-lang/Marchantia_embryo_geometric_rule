from pathlib import Path
import csv,json,shutil,hashlib
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).parent
work=root/'violin-restyle';work.mkdir(exist_ok=True)
dest=Path(r'<local>/Fig_v5_all_single_editable.pptx')
if not (work/'before.pptx').exists():shutil.copy2(dest,work/'before.pptx')
mpfile=Path(r'<local>/Fig_angle_histogram_data_raw_2cell_G1.csv')
mprows=list(csv.DictReader(mpfile.open(encoding='utf-8-sig')))
raw=np.array([float(r['angle_to_body_axis_deg']) for r in mprows])
mp=90-raw
atrows=list(csv.DictReader((root/'violin-comparison/apical2_preliminary_angles.csv').open()))
included=[r for r in atrows if r['included']=='True']
at=np.array([float(r['angle_deg']) for r in included])
assert len(mp)==29 and len(at)>1 and np.allclose(mp+raw,90)
assert ((mp>=0)&(mp<=90)).all()
plt.rcParams.update({'font.family':'Times New Roman','font.size':8,'svg.fonttype':'none','axes.linewidth':.6,'xtick.major.width':.6,'ytick.major.width':.6})
fig=plt.figure(figsize=(5,260/72))
rng=np.random.default_rng(7)
for i,(values,color,xlabel,ylabel) in enumerate([
    (mp,'#555555','Marchantia\n(2-cell)','Angle to body axis (°)'),
    (at,'#009E73','Arabidopsis\n(apical 2-cell)','Angle to basal reference plane (°)')]):
    ax=fig.add_axes([(94+i*136)/360,65/260,72/360,124/260])
    vp=ax.violinplot([values],positions=[0],widths=.72,showmeans=False,showmedians=False,showextrema=False,points=180,bw_method='scott')
    for b in vp['bodies']:
        b.set_facecolor('#D9D9D9');b.set_edgecolor('#808080');b.set_linewidth(.6);b.set_alpha(1)
    ax.boxplot([values],positions=[0],widths=.13,showfliers=False,whis=(0,100),patch_artist=True,
        boxprops={'facecolor':'white','linewidth':.6},medianprops={'color':'black','linewidth':.85},whiskerprops={'linewidth':.6},capprops={'linewidth':.6})
    jitter=rng.uniform(-.05,.05,len(values))-.12
    ax.scatter(jitter,values,s=4.5,c=color,linewidths=0,zorder=4)
    ax.set(xlim=(-.6,.6),ylim=(-5,95),yticks=np.arange(0,91,15),xticks=[0],xticklabels=[xlabel])
    ax.spines[['top','right']].set_visible(False)
    ax.tick_params(axis='y',length=3,pad=2)
    ax.tick_params(axis='x',length=3,pad=3)
    ax.set_ylabel(ylabel,labelpad=5)
    ntext=f'n = {len(values)}' if i==0 else f'n = {len(values)} (estimate)'
    ax.text(.5,1.08,ntext,ha='center',va='bottom',fontstyle='italic',transform=ax.transAxes)
fig.text(58/360,1-66/260,'(c)',weight='bold',fontsize=9)
fig.savefig(work/'comparison.svg')
fig.savefig(work/'comparison.png',dpi=240)
plt.close(fig)
notes=(root/'violin-comparison/notes.txt').read_text(encoding='utf8')
notes=notes.replace('Angle between the fitted first-division wall NORMAL and the body axis. This preserves the existing Fig. 3c data and definition (zero means a transverse first wall).',
    'Angle BETWEEN the fitted first-division plane ITSELF and the body axis, obtained as 90 degrees minus the original normal-to-axis angle. Values near 90 degrees represent a transverse plane (perpendicular to the body axis); values near 0 degrees represent a longitudinal plane (containing/parallel to the body axis). Same 29 embryos as the original Fig. 3c. The original histogram and source CSV are unchanged.')
notes=notes.replace('No 90-degree complement is applied. The two y-axis quantities differ and should not be treated as the same response variable.',
    'The Marchantia angle is complemented (90 minus theta) so that large values indicate near-perpendicular orientation in both panels. Arabidopsis angles are unchanged. The reference objects STILL differ: a body-axis line versus an estimated basal plane. This harmonizes the visual direction, but does not make the quantities biologically interchangeable or justify a between-species significance test.')
notes+='\nMarchantia plotted complemented angles (degrees): '+', '.join(f'{v:.8f}' for v in mp)
(work/'notes.txt').write_text(notes,encoding='utf8')
(work/'source_manifest.json').write_text(json.dumps({'marchantia_source':str(mpfile),'marchantia_n':len(mp),'marchantia_transform':'90 - original normal-to-body-axis angle','marchantia_median_before':float(np.median(raw)),'marchantia_median_after':float(np.median(mp)),'arabidopsis_n':len(at),'arabidopsis_unchanged':True,'arabidopsis_status':'preliminary basal reference estimates','original_pptx_sha256':hashlib.sha256((work/'before.pptx').read_bytes()).hexdigest()},indent=2),encoding='utf8')
code=(root/'svg_catalog.py').read_text(encoding='utf8')
start=code.index('files={');end=code.index('\ndef vals',start)
code=code[:start]+"files={'comparison.svg':work/'comparison.svg'}"+code[end:]
code=code.replace('work=Path(__file__).parent',f'work=Path({str(work)!r})')
exec(compile(code,str(root/'svg_catalog.py'),'exec'),{'__file__':str(root/'svg_catalog.py')})
# Preserve bold panel lettering when Matplotlib uses a numeric font weight.
catalog=json.loads((work/'vectors.json').read_text(encoding='utf8'))
for r in catalog[0]['objects']:
    if r.get('text')=='(c)':r['bold']=True
(work/'vectors.json').write_text(json.dumps(catalog,ensure_ascii=False),encoding='utf8')
js=(root/'violin-comparison/build.mjs').read_text(encoding='utf8').replace('/violin-comparison','/violin-restyle')
(work/'build.mjs').write_text(js,encoding='utf8')
print('Marchantia median:',np.median(raw),'->',np.median(mp))
