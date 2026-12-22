import sys, numpy as np, pandas as pd
from pptx import Presentation
from lxml import etree
A='{http://schemas.openxmlformats.org/drawingml/2006/main}'; EMU=360000
X0,W,Y0,H=1.164,6.809,21.519,4.092
d=pd.read_excel(r'<local>/fig4d_data.xlsx')
def series(n):
    x=np.sort(d[(d.series==n)&(d.cell_id!='2cell16')].percentile.values); assert len(x)==29
    return np.r_[0,x,1], np.r_[0,np.arange(1,30)/29,1]
def set_path(sh,px,py):
    ex=(X0+W*px)*EMU; ey=(Y0-H*py)*EMU; ox,oy=ex.min(),ey.min(); cx,cy=ex.max()-ox,ey.max()-oy
    e=sh._element; xf=e.find('.//'+A+'xfrm')
    xf.find(A+'off').set('x',str(round(ox))); xf.find(A+'off').set('y',str(round(oy)))
    xf.find(A+'ext').set('cx',str(round(cx))); xf.find(A+'ext').set('cy',str(round(cy)))
    path=e.find('.//'+A+'path'); path.set('w',str(round(cx))); path.set('h',str(round(cy)))
    for c in list(path): path.remove(c)
    for i,(a,b) in enumerate(zip(ex-ox,ey-oy)):
        el=etree.SubElement(path,A+('moveTo' if i==0 else 'lnTo')); pt=etree.SubElement(el,A+'pt'); pt.set('x',str(round(a))); pt.set('y',str(round(b)))
fn,si=sys.argv[1],int(sys.argv[2])
p=Presentation(fn); s=p.slides[si]
g=[sh for sh in s.shapes if sh.name=='Fig4 panel e'][0]
grey=[sh for sh in g.shapes if sh._element.find('.//'+A+'ln//'+A+'srgbClr') is not None and sh._element.find('.//'+A+'ln//'+A+'srgbClr').get('val')=='595959']
solid=[sh for sh in grey if sh._element.find('.//'+A+'custDash') is None][0]
dash=[sh for sh in grey if sh._element.find('.//'+A+'custDash') is not None][0]
set_path(solid,*series('2cell_centroid')); set_path(dash,*series('2cell_nearest'))
for para in s.notes_slide.notes_text_frame.paragraphs:
    for r in para.runs:
        if 'closest to the centroid were used, respectively (n = 30)' in r.text:
            r.text=r.text.replace('respectively (n = 30)','respectively (n = 29)'); print('notes EN fixed')
        if 'Candidate plane closest to the centroid (n = 30)' in r.text:
            r.text=r.text.replace('Candidate plane closest to the centroid (n = 30)','Candidate plane closest to the centroid (n = 29)'); print('notes fixed')
p.save(fn); print('saved',fn)
