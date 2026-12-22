from pathlib import Path
from zipfile import ZipFile,ZIP_DEFLATED
from lxml import etree as E
import json, re, posixpath
work=Path(__file__).parent
P='http://schemas.openxmlformats.org/presentationml/2006/main';A='http://schemas.openxmlformats.org/drawingml/2006/main';R='http://schemas.openxmlformats.org/officeDocument/2006/relationships';REL='http://schemas.openxmlformats.org/package/2006/relationships';CT='http://schemas.openxmlformats.org/package/2006/content-types'
ns={'p':P,'a':A,'r':R}
def xml(e):return E.tostring(e,encoding='UTF-8',xml_declaration=True,standalone=True)
def el(local,**attrs):return E.Element('{'+A+'}'+local,{k:str(v) for k,v in attrs.items()})
with ZipFile(work/'before.pptx') as z:old={n:z.read(n) for n in z.namelist()}
with ZipFile(work/'vectors-draft.pptx') as z:new={n:z.read(n) for n in z.namelist()}
out=old.copy()
item=json.loads((work/'vectors-authored.json').read_text(encoding='utf8'))[0]
records={r['name']:r for r in item['objects']}
slide=E.fromstring(new['ppt/slides/slide1.xml'])
for shape in slide.findall('./p:cSld/p:spTree/p:sp',ns):
    r=records[shape.find('p:nvSpPr/p:cNvPr',ns).get('name')]
    if r['kind']!='path':continue
    x,y,w,h=r['bounds']
    pl=shape.find('p:spPr/a:custGeom/a:pathLst',ns)
    for e in list(pl):pl.remove(e)
    path=el('path',w=max(1,round(w*12700)),h=max(1,round(h*12700)))
    for op,pts in r['commands']:
        if op=='endPath':continue
        if op=='closePath':path.append(el('close'));continue
        tag={'moveTo':'moveTo','lineTo':'lnTo','curveTo':'cubicBezTo','qCurveTo':'quadBezTo'}[op]
        cmd=el(tag)
        for px,py in pts:cmd.append(el('pt',x=round((px-x)*12700),y=round((py-y)*12700)))
        path.append(cmd)
    pl.append(path)
    line=shape.find('p:spPr/a:ln',ns)
    if line is not None:line.set('cap','flat' if r.get('cap')=='butt' else 'rnd')
assert len(slide.findall('.//p:pic',ns))==0
pres=E.fromstring(old['ppt/presentation.xml']);lst=pres.find('p:sldIdLst',ns)
assert len(lst)==27
newnum=max(int(re.search(r'slide(\d+)\.xml$',n)[1]) for n in old if re.fullmatch(r'ppt/slides/slide\d+\.xml',n))+1
newnotes=max([int(re.search(r'notesSlide(\d+)\.xml$',n)[1]) for n in old if re.fullmatch(r'ppt/notesSlides/notesSlide\d+\.xml',n)]+[0])+1
rels=E.fromstring(old['ppt/_rels/presentation.xml.rels'])
newrid='rId'+str(max(int(e.get('Id')[3:]) for e in rels)+1)
E.SubElement(rels,'{'+REL+'}Relationship',Id=newrid,Type=R+'/slide',Target=f'slides/slide{newnum}.xml')
sid=E.Element('{'+P+'}sldId',id=str(max(int(e.get('id')) for e in lst)+1));sid.set('{'+R+'}id',newrid)
lst.insert(14,sid)
out['ppt/presentation.xml']=xml(pres);out['ppt/_rels/presentation.xml.rels']=xml(rels)
out[f'ppt/slides/slide{newnum}.xml']=xml(slide)
oldrels=E.fromstring(old['ppt/slides/_rels/slide14.xml.rels'])
layout=next(e.get('Target') for e in oldrels if e.get('Type').endswith('/slideLayout'))
srels=E.Element('{'+REL+'}Relationships',nsmap={None:REL})
E.SubElement(srels,'{'+REL+'}Relationship',Id='rId1',Type=R+'/slideLayout',Target=layout)
E.SubElement(srels,'{'+REL+'}Relationship',Id='rId2',Type=R+'/notesSlide',Target=f'../notesSlides/notesSlide{newnotes}.xml')
out[f'ppt/slides/_rels/slide{newnum}.xml.rels']=xml(srels)
out[f'ppt/notesSlides/notesSlide{newnotes}.xml']=new['ppt/notesSlides/notesSlide1.xml']
master=next(n for n in old if re.fullmatch(r'ppt/notesMasters/notesMaster\d+\.xml',n))
nrels=E.Element('{'+REL+'}Relationships',nsmap={None:REL})
E.SubElement(nrels,'{'+REL+'}Relationship',Id='rId1',Type=R+'/notesMaster',Target='../notesMasters/'+Path(master).name)
E.SubElement(nrels,'{'+REL+'}Relationship',Id='rId2',Type=R+'/slide',Target=f'../slides/slide{newnum}.xml')
out[f'ppt/notesSlides/_rels/notesSlide{newnotes}.xml.rels']=xml(nrels)
ct=E.fromstring(old['[Content_Types].xml'])
E.SubElement(ct,'{'+CT+'}Override',PartName=f'/ppt/slides/slide{newnum}.xml',ContentType='application/vnd.openxmlformats-officedocument.presentationml.slide+xml')
E.SubElement(ct,'{'+CT+'}Override',PartName=f'/ppt/notesSlides/notesSlide{newnotes}.xml',ContentType='application/vnd.openxmlformats-officedocument.presentationml.notesSlide+xml')
out['[Content_Types].xml']=xml(ct)
app=E.fromstring(old['docProps/app.xml'])
for e in app:
    if E.QName(e).localname=='Slides':e.text='28'
out['docProps/app.xml']=xml(app)
changed=[n for n in old if old[n]!=out[n]]
assert set(changed)=={'ppt/presentation.xml','ppt/_rels/presentation.xml.rels','[Content_Types].xml','docProps/app.xml'}
assert len(lst)==28 and lst[14].get('{'+R+'}id')==newrid
with ZipFile(work/'candidate.pptx','w',ZIP_DEFLATED) as z:
    for n,b in out.items():z.writestr(n,b)
(work/'insertion-check.json').write_text(json.dumps({'passed':True,'original_slide_count':27,'new_slide_count':28,'inserted_after':14,'inserted_slide_part':newnum,'all_original_slide_parts_byte_identical':True,'changed_original_parts':changed,'new_native_shapes':len(slide.findall('.//p:sp',ns))},indent=2),encoding='utf8')
print('Inserted native plot at slide 15. All original slides unchanged.')
