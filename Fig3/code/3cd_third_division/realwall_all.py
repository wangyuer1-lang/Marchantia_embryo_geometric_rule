# Re-compute ALL division-angle analyses with REAL division walls (not the
# centroid-connection proxy). Source: daughter-group mesh interfaces + lineage.
from pathlib import Path
import numpy as np, pandas as pd, pyvista as pv
from scipy.spatial import cKDTree

ROOT = Path(r"<local>/MGX_VTU")
SPLIT_CSV = ROOT / "analysis_out" / "axis_estimation" / "cell_coords_standardized" / "lineage_split_with_standardized_centroids.csv"
OUT = Path(r"<local>/fig3_realwall_division_angles")
OUT.mkdir(parents=True, exist_ok=True)
BODY_AXIS = np.array([0.0, 0.0, 1.0])   # aligned-frame body axis = Z (verified: 1st-axis proxy clusters along Z, 84.5deg from X / 82.3deg from Y)

def unit(v):
    n = np.linalg.norm(v); return v / n if n else v
def acute(n1, n2):
    return float(np.degrees(np.arccos(abs(float(np.clip(np.dot(unit(n1), unit(n2)), -1, 1))))))
def canon(label):
    return "".join(sorted(str(label).strip()))

_cache = {}
def pts_of(stage, embryo, group):
    key = (stage, embryo, group)
    if key not in _cache:
        f = ROOT / stage / embryo / (group + "__mgx.vtu")
        _cache[key] = np.asarray(pv.read(str(f)).points, float) if f.exists() else None
    return _cache[key]

def real_wall_normal(stage, embryo, gA, gB):
    pA = pts_of(stage, embryo, gA); pB = pts_of(stage, embryo, gB)
    if pA is None or pB is None or len(pA) < 10 or len(pB) < 10:
        return None
    h = float(np.median(cKDTree(pA).query(pA, k=2)[0][:, 1]))
    d, _ = cKDTree(pB).query(pA, k=1)
    wall = pA[d < 1.5 * h]
    if len(wall) < 10:
        wall = pA[d < 3.0 * h]
    if len(wall) < 10:
        return None
    X = wall - wall.mean(0)
    return unit(np.linalg.eigh(X.T @ X)[1][:, 0])

split = pd.read_csv(SPLIT_CSV)

# ============ 8-cell: 2nd-vs-1st, 3rd-vs-2nd, 3rd-vs-1st, epi_hypo ============
s8 = split[split.stage == "8cell"].copy()
for c in ["parent", "child_a", "child_b"]:
    s8[c] = s8[c].astype(str)
events, epi_hypo = [], []
for embryo in sorted(s8.embryo.dropna().unique()):
    g = s8[s8.embryo == embryo]
    first = g[(g.parent.str.len() == 8) & (g.child_a.str.len() == 4) & (g.child_b.str.len() == 4)]
    if len(first) != 1:
        continue
    fr = first.iloc[0]
    n1 = real_wall_normal("8cell", embryo, canon(fr.child_a), canon(fr.child_b))
    if n1 is None:
        continue
    n2 = {}
    for mother, grp in [(str(fr.child_a), "top-derived"), (str(fr.child_b), "bottom-derived")]:
        sec = g[(g.parent == mother) & (g.child_a.str.len() == 2) & (g.child_b.str.len() == 2)]
        if len(sec) != 1:
            continue
        sr = sec.iloc[0]
        n2g = real_wall_normal("8cell", embryo, canon(sr.child_a), canon(sr.child_b))
        if n2g is None:
            continue
        n2[grp] = n2g
        for ch in [str(sr.child_a), str(sr.child_b)]:
            thr = g[(g.parent == ch) & (g.child_a.str.len() == 1) & (g.child_b.str.len() == 1)]
            if len(thr) != 1:
                continue
            n3 = real_wall_normal("8cell", embryo, canon(thr.iloc[0].child_a), canon(thr.iloc[0].child_b))
            if n3 is None:
                continue
            events.append(dict(embryo=embryo, top_or_bottom=grp,
                               angle_2nd_vs_1st=acute(n2g, n1),
                               angle_3rd_vs_2nd=acute(n3, n2g),
                               angle_3rd_vs_1st=acute(n3, n1)))
    if "top-derived" in n2 and "bottom-derived" in n2:
        epi_hypo.append(dict(embryo=embryo,
                             angle_top2nd_vs_bottom2nd=acute(n2["top-derived"], n2["bottom-derived"])))

ev = pd.DataFrame(events); ev.to_csv(OUT / "realwall_pairwise_angles_by_event.csv", index=False)
eh = pd.DataFrame(epi_hypo); eh.to_csv(OUT / "realwall_epi_hypo_second_plane.csv", index=False)

# ============ 2-cell: 1st division wall vs body axis ============
s2 = split[split.stage == "2cell"].copy()
for c in ["parent", "child_a", "child_b"]:
    s2[c] = s2[c].astype(str)
first_rows = []
for embryo in sorted(s2.embryo.dropna().unique()):
    g = s2[s2.embryo == embryo]
    fr = g[(g.child_a.str.len() == 1) & (g.child_b.str.len() == 1)]
    if len(fr) < 1:
        continue
    fr = fr.iloc[0]
    n1 = real_wall_normal("2cell", embryo, canon(fr.child_a), canon(fr.child_b))
    if n1 is None:
        continue
    first_rows.append(dict(embryo=embryo, angle_1st_vs_bodyaxis=acute(n1, BODY_AXIS)))
fa = pd.DataFrame(first_rows); fa.to_csv(OUT / "realwall_first_vs_bodyaxis.csv", index=False)

print("=== REAL-WALL results ===")
print("pairwise events:", len(ev), " embryos:", ev.embryo.nunique() if len(ev) else 0)
for c in ["angle_2nd_vs_1st", "angle_3rd_vs_2nd", "angle_3rd_vs_1st"]:
    print("  %-18s median=%.1f  mean=%.1f  n=%d" % (c, ev[c].median(), ev[c].mean(), ev[c].notna().sum()))
print("epi_hypo (top2nd vs bottom2nd): median=%.1f n=%d" % (eh.angle_top2nd_vs_bottom2nd.median(), len(eh)))
print("1st vs body axis (2-cell): median=%.1f n=%d" % (fa.angle_1st_vs_bodyaxis.median(), len(fa)))
print("saved CSVs to:", OUT)
