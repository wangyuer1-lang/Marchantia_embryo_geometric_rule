import os, math
from pptx import Presentation
from pptx.util import Emu
from pptx.dml.color import RGBColor
f=r"<local>/AllFigs_Fig1-7.pptx"
p=Presentation(f); W=p.slide_width; sl=p.slides[6]; E=lambda v:int(round(v*W))
for s in list(sl.shapes):
    if s.name.startswith('Fig7 section') and s.name!='Fig7 section to fork':
        s._element.getparent().remove(s._element)
cx,cy,rx,ry=0.9025,0.236,0.033,0.041
def ell(t): return (cx+rx*math.cos(t), cy+ry*math.sin(t))
def ff(pts,closed=False,name=''):
    b=sl.shapes.build_freeform(E(pts[0][0]),E(pts[0][1]),scale=1.0)
    b.add_line_segments([(E(x),E(y)) for x,y in pts[1:]],close=closed)
    s=b.convert_to_shape(); s.name=name; return s
def style(s,fill=None,lc=(0,0,0),lw=9525):
    if fill: s.fill.solid(); s.fill.fore_color.rgb=RGBColor(*fill)
    else: s.fill.background()
    if lc is None: s.line.fill.background()
    else: s.line.color.rgb=RGBColor(*lc); s.line.width=Emu(lw)
def centroid(poly):
    A=0;X=0;Y=0
    for (x0,y0),(x1,y1) in zip(poly,poly[1:]+poly[:1]):
        c=x0*y1-x1*y0; A+=c; X+=(x0+x1)*c; Y+=(y0+y1)*c
    return (X/(3*A),Y/(3*A))
def split(poly,G,ang):
    d=(math.cos(ang),math.sin(ang))
    sd=lambda P:(P[0]-G[0])*d[1]-(P[1]-G[1])*d[0]
    a=[];b=[];cuts=[]
    for i in range(len(poly)):
        P=poly[i];Q=poly[(i+1)%len(poly)]; sp=sd(P); sq=sd(Q)
        (a if sp>=0 else b).append(P)
        if sp*sq<0:
            t=sp/(sp-sq); X=(P[0]+(Q[0]-P[0])*t,P[1]+(Q[1]-P[1])*t); a.append(X); b.append(X); cuts.append(X)
    return a,b,cuts
import sys
THR=float(sys.argv[1]) if len(sys.argv)>1 else 1.3
emb=[ell(2*math.pi*k/144) for k in range(144)]
C=centroid(emb)
dots=[]
h1,h2,w1=split(emb,C,math.radians(-10))           # 1st division, tilted
walls=[(w1,'1st')]
quarters=[]
for h,t2 in ((h1,90-28),(h2,90+16)):
    G=centroid(h); q1,q2,w=split(h,G,math.radians(t2)); walls.append((w,'2nd')); quarters+= [q1,q2]
pieces=[]
for k,q in enumerate(quarters):
    G=centroid(q); dots.append(G)
    rad=math.atan2(G[1]-C[1],G[0]-C[0])
    t3=[38,6,-30,14][k]
    a,b,w=split(q,G,rad+math.radians(t3)); walls.append((w,'3rd'))
    for pc in (a,b):
        rn=[math.hypot((P[0]-cx)/rx,(P[1]-cy)/ry) for P in pc]
        depth=1-min(rn); A=abs(sum(x0*y1-x1*y0 for (x0,y0),(x1,y1) in zip(pc,pc[1:]+pc[:1])))/2
        score=depth*rx/math.sqrt(A); 
        pieces.append((pc,score))
walls4=[]; inners=[]
for k,(pc,sc) in enumerate(pieces):
    G=centroid(pc); v=min(pc,key=lambda P:math.dist(P,C))
    outer=[P for P in pc if abs(math.hypot((P[0]-cx)/rx,(P[1]-cy)/ry)-1)<1e-3]
    A0=min(outer,key=lambda P:math.atan2(P[1]-cy,P[0]-cx)) if outer else pc[0]
    A1=max(outer,key=lambda P:math.atan2(P[1]-cy,P[0]-cx)) if outer else pc[1]
    if math.dist(A0,A1)<1e-6: A0,A1=outer[0],outer[-1]
    chord=math.atan2(A1[1]-A0[1],A1[0]-A0[0])
    rad=chord+math.pi/2
    if sc>THR:   # pointed: periclinal, displaced inward
        Q=(G[0]+(v[0]-G[0])*0.35,G[1]+(v[1]-G[1])*0.35)
        a,b,w=split(pc,Q,chord)
        inn=a if any(math.dist(P,v)<1e-9 for P in a) else b
        inners.append(inn); walls4.append(w)
    else:        # flat: anticlinal through centroid
        a,b,w=split(pc,G,rad); walls4.append(w)
for k,inn in enumerate(inners):
    style(ff(inn,closed=True,name=f'Fig7 section inner cell {k}'),fill=(0xA6,0xA6,0xA6),lc=None)
style(ff(emb,closed=True,name='Fig7 section outline'),lw=12700)
for k,(w,n) in enumerate(walls):
    style(ff(w,name=f'Fig7 section wall {n} {k}'))
for k,w in enumerate(walls4):
    style(ff(w,name=f'Fig7 section wall 4th {k}'),lc=(0x6E,0x6E,0x6E),lw=12700)
for k,G in enumerate(dots):
    r=0.0017; d=sl.shapes.add_shape(9,E(G[0]-r),E(G[1]-r),E(2*r),E(2*r)); d.name=f'Fig7 section centroid {k}'; style(d,fill=(0,0,0),lw=3175)
tmp=f+'.tmp.pptx'; p.save(tmp); os.replace(tmp,f); print('ok',[len(w) for w,_ in walls])
