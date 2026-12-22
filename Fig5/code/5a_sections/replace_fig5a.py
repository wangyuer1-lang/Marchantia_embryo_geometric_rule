import sys, json, copy
import numpy as np
from pptx import Presentation
from pptx.util import Emu
from pptx.dml.color import RGBColor
A='{http://schemas.openxmlformats.org/drawingml/2006/main}'
P='{http://schemas.openxmlformats.org/presentationml/2006/main}'
d=json.load(open(sys.argv[1])); inner={str(c) for c in d['inner']}
parea=lambda q: 0.5*abs(np.dot(q[:-1,0],q[1:,1])-np.dot(q[1:,0],q[:-1,1]))
polys=[(c,np.asarray(q)) for c,L in d['polys'].items() for q in L]
amax=max(parea(q) for _,q in polys)
polys=[(c,q) for c,q in polys if parea(q)>=0.02*amax]          # same sliver filter as plot_fig5.py
pts=np.vstack([q for _,q in polys]); mn,mx=pts.min(0),pts.max(0)

def fill(sp):
    sf=sp.find(P+'spPr/'+A+'solidFill'); return sf[0].get('val') if sf is not None else None

for fn in sys.argv[2:]:
    prs=Presentation(fn)
    slide=[s for s in prs.slides if any(sh.name.startswith('Fig5 (drawn') for sh in s.shapes)][0]
    g=[sh for sh in slide.shapes if sh.name.startswith('Fig5 (drawn')][0]
    old=[sh for sh in g.shapes if not (sh.has_text_frame and sh.text_frame.text)
         and 2900000<=sh.left+sh.width/2<4300000 and 200000<sh.top+sh.height/2<1580000]
    fills={fill(sh._element) for sh in old}; assert fills<= {'F9E3CE','D9700E'}, fills
    x0=min(s.left for s in old); x1=max(s.left+s.width for s in old); y0=min(s.top for s in old); y1=max(s.top+s.height for s in old)
    ln=copy.deepcopy(old[0]._element.find(P+'spPr/'+A+'ln'))
    # same box as f17: f17's larger extent -> new section's larger extent
    sc=max(x1-x0,y1-y0)/max(mx-mn); cxE,cyE=(x0+x1)/2,(y0+y1)/2; cxU,cyU=(mn+mx)/2
    anchor=old[0]._element.getprevious()
    for s in old: s._element.getparent().remove(s._element)
    pos=anchor; n=0
    for c,q in polys:
        pp=[(int(round(cxE+(x-cxU)*sc)),int(round(cyE-(y-cyU)*sc))) for x,y in q]
        b=g.shapes.build_freeform(pp[0][0],pp[0][1],scale=1.0); b.add_line_segments(pp[1:],close=True)
        s=b.convert_to_shape(); s.name=f'Fig5a 1-5 section cell {c}'
        s.fill.solid(); s.fill.fore_color.rgb=RGBColor.from_string('D9700E' if c in inner else 'F9E3CE')
        sp=s._element.find(P+'spPr'); old_ln=sp.find(A+'ln')
        if old_ln is not None: sp.remove(old_ln)
        sp.append(copy.deepcopy(ln))
        el=s._element; el.getparent().remove(el); pos.addnext(el); pos=el; n+=1
    prs.save(fn); print(fn,'removed',len(old),'added',n,'box',x0,y0,x1,y1,'scale EMU/um',round(sc))
