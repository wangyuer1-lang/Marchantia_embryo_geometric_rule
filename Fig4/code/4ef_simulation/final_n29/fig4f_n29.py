import sys, numpy as np, pandas as pd
from pptx import Presentation
from scipy.optimize import curve_fit
from lxml import etree
A='{http://schemas.openxmlformats.org/drawingml/2006/main}'
EMU=360000
X0,W,Y0,H=9.807,6.809,21.519,4.092   # verified against the 30 original dots
def cdf(x,b):
    F=lambda t:t-np.log1p(np.exp(b*t))/b
    return (F(x)-F(0))/(F(1)-F(0))
d=pd.read_excel(r'<local>/fig4e_data.xlsx')
v=d[(d.stage=='2cell')&(d.cell_id!='2cell16')].delta.values
x=np.sort(v); e=np.arange(1,len(x)+1)/len(x)
(beta,),_=curve_fit(cdf,x,e,p0=[10],bounds=(0,np.inf)); print('beta29',beta)
def to_emu(px,py): return (X0+W*np.asarray(px))*EMU,(Y0-H*np.asarray(py))*EMU
def set_path(sh,px,py):
    ex,ey=to_emu(px,py); ox,oy=ex.min(),ey.min(); cx,cy=max(ex.max()-ox,1),max(ey.max()-oy,1)
    sp=sh._element; xf=sp.find('.//'+A+'xfrm')
    xf.find(A+'off').set('x',str(int(round(ox)))); xf.find(A+'off').set('y',str(int(round(oy))))
    xf.find(A+'ext').set('cx',str(int(round(cx)))); xf.find(A+'ext').set('cy',str(int(round(cy))))
    path=sp.find('.//'+A+'path'); path.set('w',str(int(round(cx)))); path.set('h',str(int(round(cy))))
    for c in list(path): path.remove(c)
    for i,(a,b) in enumerate(zip(ex-ox,ey-oy)):
        el=etree.SubElement(path,A+('moveTo' if i==0 else 'lnTo')); pt=etree.SubElement(el,A+'pt'); pt.set('x',str(int(round(a)))); pt.set('y',str(int(round(b))))
fn,si=sys.argv[1],int(sys.argv[2])
p=Presentation(fn); s=p.slides[si]
g=[sh for sh in s.shapes if sh.name=='Fig4 panel f'][0]
grey=[sh for sh in g.shapes if sh.width/EMU<=0.06 and str(sh.fill.fore_color.rgb)=='595959']
grey.sort(key=lambda sh:sh.left)
cxs=[((sh.left+sh.width/2)/EMU-X0)/W for sh in grey]
# drop the dot for 2cell16 (delta 0.129627)
k=int(np.argmin([abs(c-0.129627) for c in cxs])); print('drop dot at',round(cxs[k],4)); 
drop=grey.pop(k); drop._element.getparent().remove(drop._element)
assert len(grey)==29
for sh,xx,ee in zip(grey,x,e):
    ex,ey=to_emu(xx,ee); sh.left=int(round(ex-sh.width/2)); sh.top=int(round(ey-sh.height/2))
lines=[sh for sh in g.shapes if sh.width/EMU>0.06 and sh._element.find('.//'+A+'ln//'+A+'srgbClr') is not None and sh._element.find('.//'+A+'ln//'+A+'srgbClr').get('val')=='595959']
lines.sort(key=lambda sh:sh.width)   # narrow = empirical path, wide = fit curve
set_path(lines[0],np.r_[0,x],np.r_[0,e])
xm=np.linspace(0,1,400); set_path(lines[1],xm,cdf(xm,beta))
def walk(shs):
    for sh in shs:
        if sh.shape_type==6: walk(sh.shapes)
        elif sh.has_text_frame:
            for para in sh.text_frame.paragraphs:
                for r in para.runs:
                    if '10.42' in r.text: r.text=r.text.replace('10.42',f'{beta:.2f}'); print('legend ->',r.text)
walk(s.shapes)
nt=s.notes_slide.notes_text_frame
for para in nt.paragraphs:
    for r in para.runs:
        if 'At the 2-cell stage, n = 30; at the 4-cell stage, the epibasal' in r.text:
            r.text=r.text.replace('At the 2-cell stage, n = 30;','At the 2-cell stage, n = 29;'); print('notes EN fixed')
        if '2-cell n = 30, 4-cell' in r.text:
            r.text=r.text.replace('2-cell n = 30, 4-cell','2-cell n = 29, 4-cell'); print('notes fixed')
p.save(fn); print('saved',fn)
