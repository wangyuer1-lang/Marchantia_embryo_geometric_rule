"""Fig 7 table with revised row names; 4th division split into Flat / Pointed under the two icons."""
import os, sys, copy
from pptx import Presentation
exec(open('_fl_head.py', encoding='utf-8').read())
def settext(el, t, bold):
    ts = list(el.iter(A + 't')); ts[0].text = t
    for x in ts[1:]: x.text = ''
    for r in el.iter(A + 'rPr'): r.set('b', '1' if bold else '0')
    el.find('.//' + A + 'bodyPr').set('wrap', 'none')
def put(el, cx=None, left=None):
    b = bbox(el); dx = (cx - (b[0] + b[2] / 2) / CM) if cx is not None else (left - b[0] / CM); shift(el, dx, 0)
for f, si in [x for x in [('Fig7_assembled_editable.pptx', 0), ('AllFigs_Fig1-7.pptx', 6)] if x[0] in sys.argv[1:]]:
    p = Presentation(os.path.join(D, f)); s = p.slides[si]
    g = [sh for sh in s.shapes if sh.name == 'Fig8 | division table and selection curves'][0]._element
    K = {name(c): c for c in g.iter(P + 'sp', P + 'cxnSp')}
    I = {name(c): c for c in [sh for sh in s.shapes if sh.name == 'Fig8 | two cases (16-cell)'][0]._element if c.tag == P + 'grpSp'}
    cF = (lambda b: (b[0] + b[2] / 2) / CM)(bbox(I['Fig8 case icon: wall at centre']))
    cP = (lambda b: (b[0] + b[2] / 2) / CM)(bbox(I['Fig8 case icon: wall shifted inward']))
    settext(K['TextBox 87 #49'], 'Distance from cell centroid', False)
    settext(K['TextBox 88 #50'], 'Angle fluctuation', False)
    lab_r = max((bbox(K[n])[0] + bbox(K[n])[2]) / CM for n in ('TextBox 87 #49', 'TextBox 88 #50'))
    put(K['Fig8 table column rule #124'], left=lab_r + 0.12)
    c1, c2 = lab_r + 1.0, lab_r + 3.2
    for n, cx in [('Fig8 table head 1st division', c1), ('TextBox 89 #51', c1), ('TextBox 90 #52', c1),
                  ('Fig8 table head 2nd division', c2), ('TextBox 91 #53', c2), ('TextBox 92 #54', c2)]:
        put(K[n], cx=cx)
    hF, dF, aF = K['Fig8 table head 4th division'], K['Fig8 table 4th distance'], K['Fig8 table 4th angle']
    hP, dP, aP = copy.deepcopy(hF), copy.deepcopy(dF), copy.deepcopy(aF)
    for el in (hP, dP, aP): g.append(el)
    for el, nm, t, bold, cx in [(hF, 'Fig8 table head 4th Flat', '4th division, Flat', False, cF), (dF, 'Fig8 table 4th Flat distance', 'large', True, cF), (aF, 'Fig8 table 4th Flat angle', 'small', False, cF),
                                (hP, 'Fig8 table head 4th Pointed', 'Pointed', False, cP), (dP, 'Fig8 table 4th Pointed distance', 'large', True, cP), (aP, 'Fig8 table 4th Pointed angle', 'small', False, cP)]:
        el.find('.//' + P + 'cNvPr').set('name', nm); settext(el, t, bold); put(el, cx=cx)
    _tmp = os.path.join(D, f).replace('.pptx', '._tmp.pptx'); p.save(_tmp); os.replace(_tmp, os.path.join(D, f)); print(f, 'ok', round(lab_r, 2))
