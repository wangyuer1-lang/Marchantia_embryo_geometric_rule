import os
from pptx import Presentation
d=r"<local>/assembled_20261007"
f=os.path.join(d,"AllFigs_Fig1-7.pptx")
p=Presentation(f); W=p.slide_width; E=lambda v:int(round(v*W))
def walk(shs):
    for s in shs:
        yield s
        if s.shape_type==6: yield from walk(s.shapes)
by={}
for s in walk(p.slides[6].shapes): by.setdefault(s.name,[]).append(s)
g=by['Fig8 plane icon: through cell centroid'][0]
x=g._element.grpSpPr.find('{http://schemas.openxmlformats.org/drawingml/2006/main}xfrm')
print({c.tag.split('}')[1]:dict(c.attrib) for c in x})
gfx=[c for c in g.shapes if not c.has_text_frame or not c.text_frame.text.strip()]
L=min(c.left for c in gfx); R=max(c.left+c.width for c in gfx); T=min(c.top for c in gfx); B=max(c.top+c.height for c in gfx)
cx=(L+R)/2; sx,sy=1.6,0.68
for c in gfx:
    small = c.width < 0.006*W and c.height < 0.006*W
    if small:
        mx=c.left+c.width/2; my=c.top+c.height/2
        c.left=int(cx+(mx-cx)*sx-c.width/2); c.top=int(T+(my-T)*sy-c.height/2)
    else:
        c.left=int(cx+(c.left-cx)*sx); c.top=int(T+(c.top-T)*sy); c.width=int(c.width*sx); c.height=int(c.height*sy)
newB=T+(B-T)*sy
lab=[c for c in g.shapes if c.has_text_frame and c.text_frame.text.strip()][0]
shift=lab.top-newB-E(0.004)
lab.top=int(lab.top-shift)
print('icon h',round((B-T)*sy/W,3),'label moved up',round(shift/W,3))
# lines: remove bar and old drop; each case gets a straight drop
for nm in ['Fig8 inner branch bar','Fig8 inner branch drop 14.4','Fig8 inner branch drop 16.1']:
    e=by[nm][0]._element; e.getparent().remove(e)
st=by['Fig8 inner branch stem'][0]
st.top=E(0.444); st.height=E(0.476-0.444)
import copy
e=copy.deepcopy(st._element); st._element.addnext(e)
mx=max(int(c.get('id')) for c in p.slides[6]._element.iter() if c.tag.endswith('cNvPr') and c.get('id','').isdigit())
for c in e.iter():
    if c.tag.endswith('cNvPr'): c.set('id',str(mx+1)); c.set('name','Fig8 flat branch stem')
ns=[s for s in walk(p.slides[6].shapes) if s._element is e][0]
ns.left=int(cx-ns.width/2) if ns.width>0 else int(cx)
print('flat stem x',round(ns.left/W,4),'pointed stem x',round(st.left/W,4),'icon cx',round(cx/W,4))
tmp=f+'.tmp.pptx'; p.save(tmp); os.replace(tmp,f); print('saved')
