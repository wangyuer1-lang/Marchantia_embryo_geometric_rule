"""Fig 7 table: rows 'Shift' / 'Angle'; 4th division split into Flat and Pointed columns under the two icons."""
import os, sys, copy
from pptx import Presentation
exec(open('_fl_head.py', encoding='utf-8').read())
def settext(el, t, bold):
    ts = list(el.iter(A + 't')); ts[0].text = t
    for x in ts[1:]: x.text = ''
    for r in el.iter(A + 'rPr'): r.set('b', '1' if bold else '0')
    el.find('.//' + A + 'bodyPr').set('wrap', 'none')
    for pp in el.iter(A + 'pPr'): pp.set('algn', 'ctr')
def centre(el, cx):
    b = bbox(el); shift(el, cx - (b[0] + b[2] / 2) / CM, 0)
for f, si in [x for x in [('Fig7_assembled_editable.pptx', 0), ('AllFigs_Fig1-7.pptx', 6)] if x[0] in sys.argv[1:]]:
    p = Presentation(os.path.join(D, f)); s = p.slides[si]
    g = [sh for sh in s.shapes if sh.name == 'Fig8 | division table and selection curves'][0]._element
    K = {name(c): c for c in g.iter(P + 'sp')}
    icons = [sh for sh in s.shapes if sh.name == 'Fig8 | two cases (16-cell)'][0]._element
    I = {name(c): c for c in icons if c.tag == P + 'grpSp'}
    cF = (lambda b: (b[0] + b[2] / 2) / CM)(bbox(I['Fig8 case icon: wall at centre']))
    cP = (lambda b: (b[0] + b[2] / 2) / CM)(bbox(I['Fig8 case icon: wall shifted inward']))
    settext(K['TextBox 87 #49'], 'Shift', False)
    hF, sF, aF = K['Fig8 table head 4th division'], K['Fig8 table 4th distance'], K['Fig8 table 4th angle']
    hP, sP, aP = copy.deepcopy(hF), copy.deepcopy(sF), copy.deepcopy(aF)
    for el in (hP, sP, aP): g.append(el)
    for el, nm, t, bold, cx in [(hF, 'Fig8 table head 4th Flat', '4th, Flat', False, cF), (sF, 'Fig8 table 4th Flat shift', 'small', False, cF), (aF, 'Fig8 table 4th Flat angle', 'small', False, cF),
                                (hP, 'Fig8 table head 4th Pointed', '4th, Pointed', False, cP), (sP, 'Fig8 table 4th Pointed shift', 'large', True, cP), (aP, 'Fig8 table 4th Pointed angle', 'small', False, cP)]:
        el.find('.//' + P + 'cNvPr').set('name', nm); settext(el, t, bold); centre(el, cx)
    _tmp = os.path.join(D, f).replace('.pptx', '._tmp.pptx'); p.save(_tmp); os.replace(_tmp, os.path.join(D, f)); print(f, 'ok', round(cF, 2), round(cP, 2))
