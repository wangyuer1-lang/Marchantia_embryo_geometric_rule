"""Fig 7 table, first version: rows 'Distance from cell centroid' and 'Angle fluctuation';
columns 1st / 2nd / 4th division, the 4th split into 'outer only' and 'inner + outer' (both outcomes)."""
import os, sys, copy
from lxml import etree
from pptx import Presentation
exec(open('_fl_head.py', encoding='utf-8').read())
ROW = 0.38                                    # height of the added sub-header row (cm)
def settext(el, t, bold, align='ctr'):
    ts = list(el.iter(A + 't')); ts[0].text = t
    for x in ts[1:]: x.text = ''
    for r in el.iter(A + 'rPr'): r.set('b', '1' if bold else '0')
    el.find('.//' + A + 'bodyPr').set('wrap', 'none')
    for pp_ in el.iter(A + 'p'):
        pr = pp_.find(A + 'pPr')
        if pr is None: pr = etree.SubElement(pp_, A + 'pPr'); pp_.remove(pr); pp_.insert(0, pr)
        pr.set('algn', align)
def put(el, cx=None, top=None, left=None):
    b = bbox(el); dx = dy = 0
    if cx is not None: dx = cx - (b[0] + b[2] / 2) / CM
    if left is not None: dx = left - b[0] / CM
    if top is not None: dy = top - b[1] / CM
    shift(el, dx, dy)
def grow(el, dcx=0, dcy=0):
    x = el.find('./' + P + 'spPr/' + A + 'xfrm'); e = x.find(A + 'ext')
    ddx, ddy = to_child_delta(el, dcx * CM, dcy * CM)
    e.set('cx', str(int(int(e.get('cx')) + ddx))); e.set('cy', str(int(int(e.get('cy')) + ddy)))
for f, si in [x for x in [('Fig7_assembled_editable.pptx', 0), ('AllFigs_Fig1-7.pptx', 6)] if x[0] in sys.argv[1:]]:
    p = Presentation(os.path.join(D, f)); s = p.slides[si]
    g = [sh for sh in s.shapes if sh.name == 'Fig8 | division table and selection curves'][0]._element
    K = {name(c): c for c in g.iter(P + 'sp', P + 'cxnSp')}
    I = {name(c): c for c in [sh for sh in s.shapes if sh.name == 'Fig8 | two cases (16-cell)'][0]._element if c.tag == P + 'grpSp'}
    cO = (lambda b: (b[0] + b[2] / 2) / CM)(bbox(I['Fig8 case icon: wall at centre']))
    cI = (lambda b: (b[0] + b[2] / 2) / CM)(bbox(I['Fig8 case icon: wall shifted inward']))
    top = bbox(K['Fig8 table top rule #121'])[1] / CM
    # rows and lower rules move down by one sub-header row; column rule grows
    for n in ['Fig8 table header rule', 'Fig8 table row rule #122', 'Fig8 table bottom rule #123',
              'TextBox 87 #49', 'TextBox 88 #50', 'TextBox 89 #51', 'TextBox 90 #52', 'TextBox 91 #53', 'TextBox 92 #54',
              'Fig8 table 4th distance', 'Fig8 table 4th angle']:
        shift(K[n], 0, ROW)
    colr = K['Fig8 table column rule #124']; grow(colr, dcy=ROW)
    # row labels and a wider label column
    settext(K['TextBox 87 #49'], 'Distance from centroid', False, 'l')
    settext(K['TextBox 88 #50'], 'Angle fluctuation', False, 'l')
    # table starts near the left page margin; columns sit under the 1st / 2nd division drawings (no vertical rule)
    L0 = 0.0
    for n in ('TextBox 87 #49', 'TextBox 88 #50'): put(K[n], left=L0 + 0.06)
    for n, c in K.items():
        if 'rule' in n and 'column' not in n and 'cmidrule' not in n:
            b = bbox(c); x0, x1 = b[0] / CM, (b[0] + b[2]) / CM
            if x1 - x0 > 5: shift(c, L0 - x0, 0); grow(c, dcx=x0 - L0)
    TOP = {name(e): e for e in leaves(s.shapes._spTree)}
    ctr = lambda e: (lambda b: (b[0] + b[2] / 2) / CM)(bbox(e))
    c1d, c2d = ctr(TOP['TextBox 85 #47']), ctr(TOP['TextBox 86 #48'])
    lab_r = bbox(K['TextBox 87 #49'])[0] / CM + 3.50
    colr.getparent().remove(colr)
    c1, c2 = c1d, c2d
    hdr_mid = top + (ROW + 0.42) / 2 - 0.19                       # vertically centred in the taller header
    for n, cx in [('Fig8 table head 1st division', c1), ('Fig8 table head 2nd division', c2)]:
        put(K[n], cx=cx, top=hdr_mid)
    for n, cx in [('TextBox 89 #51', c1), ('TextBox 90 #52', c1), ('TextBox 91 #53', c2), ('TextBox 92 #54', c2)]:
        put(K[n], cx=cx)
    # 4th division spanning header + two sub-columns
    h4 = K['Fig8 table head 4th division']; put(h4, cx=(cO + cI) / 2, top=top + 0.04)
    sub_o = copy.deepcopy(h4); sub_i = copy.deepcopy(h4); g.append(sub_o); g.append(sub_i)
    for el, t, cx, nm in [(sub_o, 'Flat', cO, 'Fig8 table sub Flat'), (sub_i, 'Pointed', cI, 'Fig8 table sub Pointed')]:
        el.find('.//' + P + 'cNvPr').set('name', nm); settext(el, t, False); put(el, cx=cx, top=top + 0.42)
    # short rule under '4th division'
    hr = K['Fig8 table header rule']; cm = copy.deepcopy(hr); g.append(cm); cm.find('.//' + P + 'cNvPr').set('name', 'Fig8 table 4th cmidrule')
    b = bbox(cm); x0 = cO - 0.85; x1 = (bbox(hr)[0] + bbox(hr)[2]) / CM
    shift(cm, x0 - b[0] / CM, (top + 0.42) - b[1] / CM); grow(cm, dcx=(x1 - x0) - b[2] / CM)
    # values: distance large at the 4th division for both outcomes; angle fluctuation small for both
    dO, aO = K['Fig8 table 4th distance'], K['Fig8 table 4th angle']
    dI, aI = copy.deepcopy(dO), copy.deepcopy(aO); g.append(dI); g.append(aI)
    for el, t, bold, cx, nm in [(dO, 'intermediate', False, cO, 'Fig8 table 4th outer distance'), (aO, 'small', False, cO, 'Fig8 table 4th outer angle'),
                                (dI, 'large', True, cI, 'Fig8 table 4th inner distance'), (aI, 'small', False, cI, 'Fig8 table 4th inner angle')]:
        el.find('.//' + P + 'cNvPr').set('name', nm); settext(el, t, bold); put(el, cx=cx)
    _tmp = os.path.join(D, f).replace('.pptx', '._tmp.pptx'); p.save(_tmp); os.replace(_tmp, os.path.join(D, f))
    print(f, 'ok', round(lab_r, 2), round(c1, 2), round(c2, 2))
