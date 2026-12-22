import os, copy, math
from pptx import Presentation
from pptx.util import Emu
from pptx.dml.color import RGBColor
from pptx.enum.dml import MSO_LINE_DASH_STYLE
f=r"<local>/AllFigs_Fig1-7.pptx"
p=Presentation(f); W=p.slide_width; sl=p.slides[6]
def walk(shs):
    for s in shs:
        yield s
        if s.shape_type==6: yield from walk(s.shapes)
allsh=list(walk(sl.shapes))
flat=[s for s in allsh if s.name=='Fig8 case icon: wall at centre'][0]
kids={c.shape_id:c for c in flat.shapes}
dot=kids[827]
for i in (817,822,823,824):
    e=kids[i]._element; e.getparent().remove(e)
P=lambda px,py:(int((3200+px)/4000*W),int((1300+py)/4000*W))
top=(207,42); bot=(213,247)
def curve(bx):
    pts=[]
    for k in range(21):
        t=k/20; x=top[0]+(bot[0]-top[0])*t; y=top[1]+(bot[1]-top[1])*t
        x+= (bx-207)*math.sin(math.pi*t)
        pts.append(P(x,y))
    return pts
L=curve(190); R=curve(225)
def ff(pts,closed=False):
    b=sl.shapes.build_freeform(pts[0][0],pts[0][1],scale=1.0)
    b.add_line_segments(pts[1:],close=closed)
    return b.convert_to_shape()
face=ff(L+R[::-1][1:],closed=True); face.name='Fig7 flat plane face'
face.fill.solid(); face.fill.fore_color.rgb=RGBColor(0xBF,0xBF,0xBF); face.line.fill.background()
le=ff(L); le.name='Fig7 flat plane edge front'; le.fill.background(); le.line.color.rgb=RGBColor(0,0,0); le.line.width=Emu(6350)
re=ff(R); re.name='Fig7 flat plane edge back'; re.fill.background(); re.line.color.rgb=RGBColor(0,0,0); re.line.width=Emu(6350); re.line.dash_style=MSO_LINE_DASH_STYLE.ROUND_DOT
# dot copy on top at rendered dot centre (205,150)
d=copy.deepcopy(dot._element); sl.shapes._spTree.append(d)
nd=[s for s in sl.shapes if s._element is d][0]
cx,cy=P(205,150); sz=int(24/4000*W)
nd.left=cx-sz//2; nd.top=cy-sz//2; nd.width=sz; nd.height=sz; nd.name='Fig7 flat centroid dot'
e=dot._element; e.getparent().remove(e)
mx=max(int(c.get('id')) for c in sl._element.iter() if c.tag.endswith('cNvPr') and c.get('id','').isdigit())
nd._element.nvSpPr.cNvPr.set('id',str(mx+1))
# 2D flat sim: open dot closer to centroid
g=[s for s in allsh if s.name=='Fig8 plane icon: through cell centroid'][0]
k2={c.shape_id:c for c in g.shapes}
od=k2[841]; od.top=int((0.4345+0.0059*0.140/0.209)*W - od.height/2)
tmp=f+'.tmp.pptx'; p.save(tmp); os.replace(tmp,f); print('ok')
