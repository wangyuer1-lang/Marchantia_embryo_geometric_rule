import copy, os
from pptx import Presentation
from pptx.util import Emu
from lxml import etree
A='{http://schemas.openxmlformats.org/drawingml/2006/main}'
d=r"<local>/assembled_20261007"
f=os.path.join(d,"AllFigs_Fig1-7.pptx")
old=Presentation(os.path.join(d,r"archive\old_versions_20261118\AllFigs_Fig1-7_before_fig7_flatpointed_20261118.pptx"))
p=Presentation(f); W=p.slide_width
def walk(shs):
    for s in shs:
        yield s
        if s.shape_type==6: yield from walk(s.shapes)
sl=p.slides[6]
byname={}
for s in walk(sl.shapes): byname.setdefault(s.name,[]).append(s)
grp=byname['Fig8 case icon: wall at centre'][0]
parent=grp._element.getparent()
# check parent group transform is identity
px=parent.find('.//'+A+'xfrm')
if px is not None and parent.tag.endswith('grpSp'):
    off=px.find(A+'off'); ext=px.find(A+'ext'); co=px.find(A+'chOff'); ce=px.find(A+'chExt')
    print('parent xfrm', off.attrib, co.attrib, ext.attrib, ce.attrib)
E=lambda v:int(round(v*W))
def scale_group(g, top, s):
    cx=g.left+g.width/2
    nw=g.width*s; nh=g.height*s
    g.left=int(cx-nw/2); g.top=E(top); g.width=int(nw); g.height=int(nh)
def grey(sh):
    sp=sh._element.spPr
    sf=sp.find(A+'solidFill'); c=sf.find(A+'srgbClr'); c.set('val','BFBFBF')
flat=grp; pointed=byname['Fig8 case icon: wall shifted inward'][0]
scale_group(flat,0.335,1.5); scale_group(pointed,0.335,1.5)
for sh in flat.shapes:
    if sh.shape_id==817: grey(sh)
for sh in pointed.shapes:
    if sh.shape_id==805: grey(sh)
for nm,top in [('Fig7 case text Flat 0',0.400),('Fig7 case text Pointed 0',0.400),('Fig7 case text Flat 1',0.423),('Fig7 case text Pointed 1',0.423)]:
    byname[nm][0].top=E(top)
# restore simulation branch from old deck
olds={}
for s in walk(old.slides[6].shapes): olds.setdefault(s.name,[]).append(s)
maxid=max(int(e.get('id')) for e in sl._element.iter() if e.tag.endswith('cNvPr') and e.get('id','').isdigit())
dy=0.052
geom={'Fig8 inner branch stem':(0.444,0.012),'Fig8 inner branch bar':(0.456,None),'Fig8 inner branch drop 14.4':(0.456,0.020),'Fig8 inner branch drop 16.1':(0.456,0.020)}
for nm in ['Fig8 inner branch stem','Fig8 inner branch bar','Fig8 inner branch drop 14.4','Fig8 inner branch drop 16.1','Fig8 plane icon: through cell centroid','Fig8 plane icon: through wall centre']:
    src=olds[nm][0]
    e=copy.deepcopy(src._element)
    for c in e.iter():
        if c.tag.endswith('cNvPr'):
            maxid+=1; c.set('id',str(maxid))
    parent.append(e)
    new=[s for s in walk(sl.shapes) if s._element is e][0]
    if nm in geom:
        t,h=geom[nm]; new.top=E(t)
        if h is not None: new.height=E(h)
    else:
        new.top=src.top+E(dy)
    print(nm, round(new.left/W,3), round(new.top/W,3), round(new.height/W,3))
tmp=f+'.tmp.pptx'; p.save(tmp); os.replace(tmp,f); print('saved')
