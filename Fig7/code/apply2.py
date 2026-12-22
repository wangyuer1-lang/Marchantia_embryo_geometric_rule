import json, os, sys, numpy as np
from shapely.geometry import Polygon
from pptx import Presentation
from pptx.util import Emu
from pptx.enum.shapes import MSO_SHAPE
from pptx.dml.color import RGBColor
D=json.load(open(r'<local>/design.json'))
f='AllFigs_Fig1-7.pptx'; p=Presentation(f); W=p.slide_width; s=p.slides[6]
for sh in list(s.shapes):
    if sh.name.startswith('Fig7 section'): sh._element.getparent().remove(sh._element)
O=np.array(D['outline']); y0,y1=0.1975*W,0.2775*W; sc=(y1-y0)/np.ptp(O[:,1])
cx=0.9025*W; ox=cx-sc*(O[:,0].min()+O[:,0].max())/2; oy=y0-sc*O[:,1].min()
def T(pts): return [(int(ox+sc*x),int(oy+sc*y)) for x,y in pts]
def ff(q,name,fill,lnc,lnw,closed=True):
    b=s.shapes.build_freeform(*q[0],scale=1.0); b.add_line_segments(q[1:],close=closed)
    sh=b.convert_to_shape(); sh.name=name
    if fill: sh.fill.solid(); sh.fill.fore_color.rgb=RGBColor.from_string(fill)
    else: sh.fill.background()
    sh.line.color.rgb=RGBColor.from_string(lnc); sh.line.width=Emu(lnw); sh.shadow.inherit=False
    return sh
names=['upper left','upper right','lower left','lower right']
for i,(k,pts) in enumerate(D['cells']):
    ff(T(pts),f'Fig7 section cell {names[i]}','FFFFFF','000000',6343)
for i,pts in enumerate(D['thick']):
    ff(T(pts),f'Fig7 section division {i+1}',None,'000000',10149,closed=False)
ff(T(D['outline']),'Fig7 section outline',None,'000000',10149)
fy=int(0.2929*W)
for idx,label,x in [(0,'flat',0.8522),(1,'pointed',0.953)]:
    from shapely.geometry import LineString as LS
    cell=Polygon(T(D['cells'][idx][1])); ol=LS(T(D['outline'])+[T(D['outline'])[0]])
    arc=cell.exterior.intersection(ol.buffer(2000))
    arcs=[g for g in getattr(arc,'geoms',[arc])]; arc=max(arcs,key=lambda g:g.length)
    m=arc.interpolate(0.5,normalized=True); m=ol.interpolate(ol.project(m)); a=(int(m.x),int(m.y))
    ff([a,(int(x*W),a[1]),(int(x*W),fy)],f'Fig7 section link {label}',None,'000000',9525,closed=False)
    r=int(0.0028*W); d=s.shapes.add_shape(MSO_SHAPE.OVAL,a[0]-r,a[1]-r,2*r,2*r)
    d.name=f'Fig7 section surface point {label}'; d.fill.solid(); d.fill.fore_color.rgb=RGBColor(0,0,0); d.line.fill.background(); d.shadow.inherit=False
p.save(f+'.tmp'); os.replace(f+'.tmp',f); print('ok')
