"""Fig 4c, 4-cell reference axis: whole teardrop embryo cut by a slightly tilted first division plane,
the two halves drawn apart along the plane normal, each with its own y axis (= first-division-plane normal,
pointing away from the plane), following a hand sketch."""
import os, sys, copy, math
import numpy as np
from pptx import Presentation
from pptx.util import Emu
from lxml import etree
A = '{http://schemas.openxmlformats.org/drawingml/2006/main}'
P = '{http://schemas.openxmlformats.org/presentationml/2006/main}'
D = r'<local>/assembled_20261007'
C = 360000.0
TILT = math.radians(12); GAP = 0.13; CX = 3.92

def path_points(sh):
    """sample a top-level custGeom freeform into absolute cm points"""
    el = sh._element; xf = el.find('.//' + A + 'xfrm'); o, e = xf.find(A + 'off'), xf.find(A + 'ext')
    pth = el.find('.//' + A + 'path'); pw, ph = int(pth.get('w')), int(pth.get('h'))
    sx, sy = int(e.get('cx')) / pw, int(e.get('cy')) / ph; ox, oy = int(o.get('x')), int(o.get('y'))
    pts, cur = [], None
    for c in pth:
        tag = etree.QName(c).localname; q = [(int(t.get('x')), int(t.get('y'))) for t in c.iter(A + 'pt')]
        if tag in ('moveTo', 'lnTo'): cur = q[0]; pts.append(cur)
        elif tag == 'cubicBezTo':
            p0, (p1, p2, p3) = cur, q
            for t in np.linspace(0, 1, 13)[1:]:
                pts.append(tuple((1 - t) ** 3 * np.array(p0) + 3 * (1 - t) ** 2 * t * np.array(p1) + 3 * (1 - t) * t ** 2 * np.array(p2) + t ** 3 * np.array(p3)))
            cur = p3
    a = np.array(pts, float); a[:, 0] = (ox + a[:, 0] * sx) / C; a[:, 1] = (oy + a[:, 1] * sy) / C
    return a

def add_poly(s, pts, name, style_src, closed=True, fill=None, dash=False, arrow=False):
    e = (np.asarray(pts) * C).round().astype(int)
    fb = s.shapes.build_freeform(int(e[0, 0]), int(e[0, 1]), scale=1.0)
    fb.add_line_segments([(int(x), int(y)) for x, y in e[1:]], close=closed)
    sh = fb.convert_to_shape(); sh.name = name
    spPr = sh._element.find(P + 'spPr')
    for t in ('solidFill', 'noFill', 'ln'):
        for x in spPr.findall(A + t): spPr.remove(x)
    if fill is None or not closed: etree.SubElement(spPr, A + 'noFill')
    else:
        sf = etree.SubElement(spPr, A + 'solidFill'); etree.SubElement(sf, A + 'srgbClr').set('val', fill)
    ln = copy.deepcopy(style_src.find('.//' + A + 'ln'))
    for x in ln.findall(A + 'prstDash') + ln.findall(A + 'headEnd') + ln.findall(A + 'tailEnd'): ln.remove(x)
    if dash: etree.SubElement(ln, A + 'prstDash').set('val', 'sysDash')
    if arrow:
        te = etree.SubElement(ln, A + 'tailEnd'); te.set('type', 'arrow'); te.set('w', 'sm'); te.set('len', 'sm')
    spPr.append(ln)
    st = sh._element.find(P + 'style')
    if st is not None: sh._element.remove(st)
    return sh

for f, si in [x for x in [('Fig4_assembled_editable.pptx', 0), ('AllFigs_Fig1-7.pptx', 3)] if x[0] in sys.argv[1:]]:
    p = Presentation(os.path.join(D, f)); s = p.slides[si]
    S = {sh.name: sh for sh in s.shapes}
    two = S['First-division mother cell']; axis_old = S['Fig4 continuous body axis y 111']
    fill_val = two._element.find('.//' + P + 'spPr/' + A + 'solidFill/' + A + 'srgbClr')
    fill_val = fill_val.get('val') if fill_val is not None else 'F2F2F2'
    # remove the old 4-cell hemisphere and its axis
    g = S['Fig4 reference axes clarified']
    for c in list(g.shapes):
        if ' 4 ' in c.name or 'yp arrow' in c.name: c._element.getparent().remove(c._element)
    axis_line_src = copy.deepcopy(axis_old._element); axis_old._element.getparent().remove(axis_old._element)
    # whole teardrop, same shape and size as the 2-cell drawing
    T = path_points(two); T = T[:-1] if np.allclose(T[0], T[-1]) else T
    T = T - [T[:, 0].mean(), 0] + [CX, 0]
    Cm = T.mean(0)
    n = np.array([-math.sin(TILT), -math.cos(TILT)])            # plane normal, pointing up-left
    d = np.array([math.cos(TILT), -math.sin(TILT)])             # in-plane direction (screen)
    side = (T - Cm) @ n
    # intersections of the contour with the cut line
    X = []
    for i in range(len(T)):
        a, b = T[i], T[(i + 1) % len(T)]
        if side[i] * side[(i + 1) % len(T)] < 0:
            t = side[i] / (side[i] - side[(i + 1) % len(T)]); X.append((i, a + t * (b - a)))
    assert len(X) == 2, len(X)
    (i1, Q1), (i2, Q2) = X
    if (Q1 - Cm) @ d > (Q2 - Cm) @ d: (i1, Q1), (i2, Q2) = (i2, Q2), (i1, Q1)
    M = (Q1 + Q2) / 2; ra = np.linalg.norm(Q2 - Q1) / 2; rb = 0.2 * ra
    ell = lambda t, sgn: M + ra * math.cos(t) * d + sgn * rb * math.sin(t) * n
    def arc(t0, t1, sgn): return np.array([ell(t, sgn) for t in np.linspace(t0, t1, 40)])
    # walk the contour between the two cut points on each side
    def walk(k0, k1):
        out, k = [], (k0 + 1) % len(T)
        while True:
            out.append(T[k])
            if k == k1: break
            k = (k + 1) % len(T)
        return np.array(out)
    segA, segB = walk(i1, i2), walk(i2, i1)
    up_seg, lo_seg = (segA, segB) if ((segA - Cm) @ n).mean() > 0 else (segB, segA)
    # orient: upper contour must run from Q2 over the top to Q1, lower from Q1 under the bottom to Q2
    def orient(seg, start):
        return seg if np.linalg.norm(seg[0] - start) < np.linalg.norm(seg[-1] - start) else seg[::-1]
    up = np.vstack([[Q2], orient(up_seg, Q2), [Q1], arc(math.pi, 0, -1)]) + GAP * n     # front rim closes the upper half
    lo = np.vstack([[Q1], orient(lo_seg, Q1), [Q2], arc(0, math.pi, +1)]) - GAP * n     # back rim closes the lower half
    face = np.vstack([arc(0, 2 * math.pi, +1)]) - GAP * n
    style = two._element
    hidden = etree.fromstring('<a:sp xmlns:a="%s"><a:ln w="5080"><a:solidFill><a:srgbClr val="777777"/></a:solidFill></a:ln></a:sp>' % A[1:-1])
    add_poly(s, lo, 'Fig4c 4-cell lower half', style, fill=fill_val)
    add_poly(s, face, 'Fig4c 4-cell lower division face', style, fill='DEDEDE')
    add_poly(s, up, 'Fig4c 4-cell upper half', style, fill=fill_val)
    # see-through: hidden back rim of the upper half's division face (dashed, as in the previous drawing)
    add_poly(s, arc(0, math.pi, +1) + GAP * n, 'Fig4c 4-cell upper hidden rim', hidden, closed=False, dash=True)
    # y axes through each mother-cell centroid, along the plane normal, away from the plane
    def centroid(P):
        x, y = P[:, 0], P[:, 1]; x1, y1 = np.roll(x, -1), np.roll(y, -1); cr = x * y1 - x1 * y; Ar = cr.sum() / 2
        return np.array([((x + x1) * cr).sum(), ((y + y1) * cr).sum()]) / (6 * Ar)
    top_y, bot_y = 7.10, 10.08
    Mu, Ml = M + GAP * n, M - GAP * n
    # schematic centroid: on the normal through the face centre, a little below mid-height of each half
    hu = ((up - Mu) @ n).max(); hl = ((Ml - lo) @ n).max()
    Cu, Cl = Mu + 0.45 * hu * n, Ml - 0.45 * hl * n
    su, sl = Mu, Ml                                                          # axes start at the face centre
    tu = (top_y - su[1]) / n[1]; tl = (bot_y - sl[1]) / (-n[1])
    # every y axis in panel (c) uses the style of the polar-angle y axis (grey 0.45 pt line, open head 0.08 x 0.10 cm)
    pol = [sh for sh in s.shapes if sh.name == 'Polar z axis'][0]._element
    def axis(a, tip, nm):
        u = (tip - a) / np.linalg.norm(tip - a); perp = np.array([-u[1], u[0]])
        add_poly(s, [a, tip], nm, pol, closed=False)
        add_poly(s, [tip - 0.10 * u + 0.04 * perp, tip, tip - 0.10 * u - 0.04 * perp], nm + ' head', pol, closed=False)
    axis(su, su + tu * n, 'Fig4c 4-cell y axis upper')
    axis(sl, sl - tl * n, 'Fig4c 4-cell y axis lower')
    # 2-cell axis: same style (replace its line and two-stroke head)
    ax2 = S['Fig4 continuous body axis y 43']
    xf = ax2._element.find('.//' + A + 'xfrm'); o, e = xf.find(A + 'off'), xf.find(A + 'ext')
    x2 = int(o.get('x')) / C; y0 = int(o.get('y')) / C; y1 = y0 + int(e.get('cy')) / C
    ax2._element.getparent().remove(ax2._element)
    for c in list(g.shapes):
        if c.name.endswith('y arrow left') or c.name.endswith('y arrow right'): c._element.getparent().remove(c._element)
    axis(np.array([x2, y1]), np.array([x2, y0]), 'Fig4c 2-cell y axis')
    dot = S['Mother-cell centroid C']
    for cc, nm in [(Cu, 'upper'), (Cl, 'lower')]:
        el = copy.deepcopy(dot._element); s.shapes._spTree.append(el)
        d2 = [sh for sh in s.shapes if sh._element is el][0]; d2.name = f'Fig4c 4-cell centroid {nm}'
        d2.left = Emu(int(cc[0] * C - dot.width / 2)); d2.top = Emu(int(cc[1] * C - dot.height / 2))
    Mu, Ml = su, sl
    ylab = S['Label 8 z']; tipu = Mu + tu * n; tipl = Ml - tl * n
    ylab.left = Emu(int((tipu[0] + 0.08) * C)); ylab.top = Emu(int((tipu[1] - 0.05) * C))
    el = copy.deepcopy(ylab._element); ylab._element.addnext(el)
    y2 = [sh for sh in s.shapes if sh._element is el][0]; y2.name = 'Label 8b y lower'
    y2.left = Emu(int((tipl[0] + 0.08) * C)); y2.top = Emu(int((tipl[1] - 0.30) * C))
    _tmp = os.path.join(D, f).replace('.pptx', '._tmp.pptx'); p.save(_tmp); os.replace(_tmp, os.path.join(D, f))
    print(f, 'ok; cut length', round(2 * ra, 2), 'cm; tips', tipu.round(2), tipl.round(2))
