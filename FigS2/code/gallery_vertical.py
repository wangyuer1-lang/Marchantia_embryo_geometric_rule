"""Fig S2 end-cap galleries, revised: embryos vertical (hypobasal up, as in the other figures),
values only (no 'Epi/Hyp', no 'R='), coloured by pole and placed outside the embryo, legend at the top.
Same data and drawing as render_supplemental_gallery.py (imported module compute_endcap_radius), read only."""
import os, sys, math, csv
import numpy as np, matplotlib
matplotlib.use('Agg'); import matplotlib.pyplot as plt
from matplotlib.patches import Patch
SRC = r'<local>/fig2_endcap_radius_paired'
sys.path.insert(0, SRC); os.chdir(SRC)
import compute_endcap_radius as M
from scipy.spatial import ConvexHull
def _long_axis_chunked(pts):
    """Same farthest pair as M.long_axis (exact over hull vertices), computed in row chunks to save memory."""
    hp = pts[ConvexHull(pts).vertices]; best = (-1, 0, 0)
    for s0 in range(0, len(hp), 512):
        d2 = ((hp[s0:s0 + 512, None, :] - hp[None, :, :]) ** 2).sum(-1)
        k = np.argmax(d2); i, j = divmod(k, len(hp))
        if d2.flat[k] > best[0]: best = (d2.flat[k], s0 + i, j)
    _, i, j = best; v = hp[j] - hp[i]
    return v / np.linalg.norm(v), hp[i], hp[j]
M.long_axis = _long_axis_chunked
OUT = r'<local>/gallery'
os.makedirs(OUT, exist_ok=True)
plt.rcParams.update({'font.family': ['Times New Roman', 'serif'], 'font.size': 8, 'svg.fonttype': 'none', 'pdf.fonttype': 42})
COL_EPI, COL_HYP = '#E69F00', '#0072B2'
CAP = M.CAP_FRACTION; NCOL = 8; W_IN = 169.0 / 25.4
def panel(ax, name, label):
    pts = M.read_vertices(M.find_mesh(name)); c = pts.mean(0); Xc = pts - c
    axis, _, _ = M.long_axis(pts)
    resid = Xc - np.outer(Xc @ axis, axis); wv, vv = np.linalg.eigh(np.cov(resid.T)); perp = vv[:, np.argmax(wv)]
    a = Xc @ axis; b = Xc @ perp
    t0, t1 = a.min(), a.max(); cap = CAP * (t1 - t0)
    rad = lambda sel: np.linalg.norm(Xc[sel] - np.outer(Xc[sel] @ axis, axis), axis=1).mean()
    rLo, rHi = rad(a <= t0 + cap), rad(a >= t1 - cap)
    if rHi < rLo: a = -a; rLo, rHi = rHi, rLo          # hypobasal (rounder, larger R) on top
    t0, t1 = a.min(), a.max()
    ax.scatter(b, a, s=0.5, c='0.45', alpha=0.13, linewidths=0, rasterized=True)
    ax.plot([0, 0], [t0, t1], '-', color='k', lw=0.8)
    bw = np.abs(b).max()
    ax.fill_between([-bw, bw], t0, t0 + cap, color='0.9', zorder=0, lw=0); ax.fill_between([-bw, bw], t1 - cap, t1, color='0.9', zorder=0, lw=0)
    ax.scatter([0], [t1], s=18, c=COL_HYP, edgecolors='k', linewidths=0.3, zorder=5)
    ax.scatter([0], [t0], s=18, c=COL_EPI, edgecolors='k', linewidths=0.3, zorder=5)
    ax.annotate(f'{rHi:.1f}', (0, t1), xytext=(0, 4), textcoords='offset points', ha='center', va='bottom', color=COL_HYP, fontweight='bold')
    ax.annotate(f'{rLo:.1f}', (0, t0), xytext=(0, -4), textcoords='offset points', ha='center', va='top', color=COL_EPI, fontweight='bold')
    ax.text(0.02, 0.98, str(label), transform=ax.transAxes, ha='left', va='top')
    ax.set_aspect('equal'); ax.set_xticks([]); ax.set_yticks([])
    for s in ax.spines.values(): s.set_visible(False)
    return max(abs(b).max(), 1), t0, t1, rHi, rLo
def gallery(stage, names):
    n = len(names); nrow = math.ceil(n / NCOL); pw = W_IN / NCOL; ph = pw * 1.55
    head = 0.42
    fig = plt.figure(figsize=(W_IN, nrow * ph + head))
    ext = []
    axes = []
    for i, nm in enumerate(names):
        r, cidx = divmod(i, NCOL)
        ax = fig.add_axes([cidx / NCOL, 1 - (head + (r + 1) * ph) / (nrow * ph + head), 1 / NCOL, ph / (nrow * ph + head)])
        ext.append(panel(ax, nm, i + 1)); axes.append(ax); VALS.append((stage, nm, ext[-1][3], ext[-1][4]))
    B = max(e[0] for e in ext); H = max(e[2] - e[1] for e in ext)
    for ax, (bw, t0, t1, _, _) in zip(axes, ext):
        mid = (t0 + t1) / 2; half = max(H * 0.5 * 1.45, B * 1.15 * 1.55)
        ax.set_ylim(mid - half, mid + half); ax.set_xlim(-half / 1.55, half / 1.55)
    stg = stage.replace('cell', '-cell')
    fig.text(0.5, 1 - 0.05 / (nrow * ph + head), f'{stg}  (n = {n})', ha='center', va='top', fontweight='bold')
    leg = [Patch(facecolor=COL_HYP, label='Mean cap radius of hypobasal region (µm)'), Patch(facecolor=COL_EPI, label='Mean cap radius of epibasal region (µm)')]
    fig.legend(handles=leg, loc='upper center', ncol=2, frameon=False, bbox_to_anchor=(0.5, 1 - 0.18 / (nrow * ph + head)))
    for e in ('png', 'svg'):
        fig.savefig(os.path.join(OUT, f'endcap_gallery_{stage}.{e}'), dpi=600 if e == 'png' else None, facecolor='white')
    plt.close(fig); print(stage, n, 'rows', nrow, 'size in', round(W_IN, 2), round(nrow * ph + head, 2))
VALS = []
rows = list(csv.DictReader(open(M.REF_CSV)))
by = {'2cell': [], '4cell': [], '8cell': []}
for r in rows:
    nm = r['embryo'].replace('_aligned', '')
    by[r['stage']].append(nm)
for st in (sys.argv[1:] or by):
    gallery(st, by[st])
import json; json.dump(VALS, open(os.path.join(OUT, 'vals_' + '_'.join(sys.argv[1:] or ['all']) + '.json'), 'w'))
