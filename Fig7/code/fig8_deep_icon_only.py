"""Only the 'Wall shifted inward' icon of Fig8_bw, at its PPT position (x 13.70 cm after the 2026-10-28 -0.45 cm shift),
same geometry as plot_fig8_v2.py (s = 0.55, C at 0.28 of F->A), black-line colours. Output: Fig8_bw_deep_icon.svg (full page)."""
from pathlib import Path
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import tetra_icon
D = Path(__file__).resolve().parent
W, H, YO, X0 = 16.9, 7.25, 6.6, 13.70
tetra_icon.EDGE = "#000000"
fig = plt.figure(figsize=(W / 2.54, H / 2.54)); fig.patch.set_alpha(0)
s_ = 1.05
a = fig.add_axes([(X0 - s_ / 2) / W, 1 - (YO + s_ / 2) / H, s_ / W, s_ / H]); a.patch.set_alpha(0)
a.set_xlim(-1, 1); a.set_ylim(-1.05, 0.95); a.set_aspect("equal"); a.axis("off")
tetra_icon.draw(a, 0.02, -0.98, 1.5, body="#FFFFFF", wall="#FFFFFF", tip_fill=None, kind="section", s=0.55, show_c=True,
                lw_out=0.75, lw_in=0.5, c_point=tetra_icon.F + (tetra_icon.A - tetra_icon.F) * 0.28)
fig.savefig(D / "Fig8_bw_deep_icon.svg", transparent=True); fig.savefig(D / "Fig8_bw_deep_icon.png", dpi=600, transparent=True)
print("saved")
