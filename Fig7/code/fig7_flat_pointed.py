"""Fig 7 right side: contrast flat vs pointed mother cells.
Keeps the two case icons (wall at centre / wall shifted inward); removes the centroid vs plane-centre comparison
(shown in Fig 6) and writes, under each icon, the shape -> plane position -> division type -> outcome."""
import os, sys, copy
from pptx import Presentation
from pptx.enum.text import PP_ALIGN
exec(open('_fl_head.py', encoding='utf-8').read())
DROP = ['Fig8 plane icon: through cell centroid', 'Fig8 plane icon: through wall centre', 'Fig8 inner branch stem',
        'Fig8 inner branch bar', 'Fig8 inner branch drop 14.4', 'Fig8 inner branch drop 16.1']
COLS = {'Fig8 case icon: wall at centre': ['Flat', 'outer only'],
        'Fig8 case icon: wall shifted inward': ['Pointed', 'inner + outer']}
Y0, DY = 6.28, 0.40
for f, si in [x for x in [('Fig7_assembled_editable.pptx', 0), ('AllFigs_Fig1-7.pptx', 6)] if x[0] in sys.argv[1:]]:
    p = Presentation(os.path.join(D, f)); s = p.slides[si]
    g = [sh for sh in s.shapes if sh.name == 'Fig8 | two cases (16-cell)'][0]._element
    kids = {name(c): c for c in g if c.tag in (P + 'sp', P + 'grpSp', P + 'cxnSp')}
    tmpl = kids['Fig8 case label outer only']
    for n in DROP + ['Fig8 case label outer only', 'Fig8 case label inner + outer']:
        if n != 'Fig8 case label outer only': g.remove(kids[n])
    for icon, lines in COLS.items():
        b = bbox(kids[icon]); cx = (b[0] + b[2] / 2) / CM
        for i, t in enumerate(lines):
            el = copy.deepcopy(tmpl); g.append(el)
            el.find('.//' + P + 'cNvPr').set('name', f'Fig7 case text {lines[0]} {i}')
            ts = list(el.iter(A + 't')); ts[0].text = t
            for x in ts[1:]: x.text = ''
            for r in el.iter(A + 'rPr'): r.set('b', '1' if i == 0 else '0')
            el.find('.//' + A + 'bodyPr').set('wrap', 'none')
            for pp in el.iter(A + 'pPr'): pp.set('algn', 'ctr')
            bb = bbox(el); shift(el, cx - (bb[0] + bb[2] / 2) / CM, Y0 + i * DY - bb[1] / CM)
    g.remove(tmpl)
    _tmp = os.path.join(D, f).replace('.pptx', '._tmp.pptx'); p.save(_tmp); os.replace(_tmp, os.path.join(D, f)); print(f, 'ok')
