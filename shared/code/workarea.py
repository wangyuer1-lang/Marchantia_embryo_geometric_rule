from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from lxml import etree as E
import json,copy
D=Path(__file__).resolve().parent
ns={'p':'http://schemas.openxmlformats.org/presentationml/2006/main','a':'http://schemas.openxmlformats.org/drawingml/2006/main'}
def load(p):
 with ZipFile(p) as z:return {n:z.read(n) for n in z.namelist()}
def write(p,f):
 with ZipFile(p,'w',ZIP_DEFLATED) as z:
  for k,v in f.items():z.writestr(k,v)
def xml(r):return E.tostring(r,encoding='UTF-8',xml_declaration=True,standalone=True)
def xf(s):
 v=s.find('p:grpSpPr/a:xfrm',ns)
 return v if v is not None else s.find('p:spPr/a:xfrm',ns)
f=load(Path(r'<local>/Fig5_assembled_editable.pptx'));pres=E.fromstring(f['ppt/presentation.xml'])

ov=f.copy();rr=E.fromstring(f['ppt/slides/slide1.xml']);tt=rr.find('p:cSld/p:spTree',ns)
for s in tt:
 xx=xf(s)
 if xx is None:continue
 o=xx.find('a:off',ns);o.set('x',str(int(o.get('x'))+180*12700));o.set('y',str(int(o.get('y'))+36*12700))
frame=E.fromstring('''<p:sp xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><p:nvSpPr><p:cNvPr id="9000" name="Private preview page boundary"/><p:cNvSpPr/><p:nvPr/></p:nvSpPr><p:spPr><a:xfrm><a:off x="2286000" y="457200"/><a:ext cx="6084000" cy="7632000"/></a:xfrm><a:prstGeom prst="rect"><a:avLst/></a:prstGeom><a:solidFill><a:srgbClr val="FFFFFF"/></a:solidFill><a:ln w="6350"><a:solidFill><a:srgbClr val="A6ABB2"/></a:solidFill></a:ln></p:spPr></p:sp>''')
tt.insert(2,frame)
bg=rr.find('p:cSld/p:bg',ns)
if bg is not None:bg.getparent().remove(bg)
bg=E.fromstring('''<p:bg xmlns:p="http://schemas.openxmlformats.org/presentationml/2006/main" xmlns:a="http://schemas.openxmlformats.org/drawingml/2006/main"><p:bgPr><a:solidFill><a:srgbClr val="F2F3F4"/></a:solidFill><a:effectLst/></p:bgPr></p:bg>''');rr.find('p:cSld',ns).insert(0,bg)
ov['ppt/slides/slide1.xml']=xml(rr);ss=pres.find('p:sldSz',ns);ss.set('cx',str(700*12700));ss.set('cy',str(700*12700));ov['ppt/presentation.xml']=xml(pres);write(D/'work-area.pptx',ov)
