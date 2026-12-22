"""Validation checks for the division-plane / epidermis angle measurement.

1. Surface-normal orientation: outward normals of exterior triangles must point
   away from the embryo centroid.
2. Estimator agreement: local surface patch vs whole mother patch vs radial
   direction; wall PCA normal vs area-weighted wall normal.
3. Independent biological cross-check: a periclinal division must bury one
   daughter (its exterior-surface fraction collapses), an anticlinal one must
   leave both daughters on the surface.
4. Sensitivity of the angle to the local-patch radius.
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd

OUT = Path(__file__).resolve().parent
spec = importlib.util.spec_from_file_location("meas", OUT / "02_measure_angles.py")
meas = importlib.util.module_from_spec(spec)
spec.loader.exec_module(meas)

df = pd.read_csv(OUT / "division_plane_vs_epidermis_all_divisions.csv")
last = df[df.is_last_division].copy()
lines = []


def say(s):
    print(s)
    lines.append(s)


say("=" * 74)
say("1. OUTWARD-NORMAL ORIENTATION CHECK")
say("=" * 74)
for f in sorted((OUT / "lineage").glob("At_*.json")):
    rec = json.loads(f.read_text())
    emb = meas.Embryo(rec["mesh"], exclude=rec["excluded_labels"])
    ext = emb.exterior
    radial = emb.cen[ext] - emb.embryo_centroid
    radial /= np.linalg.norm(radial, axis=1)[:, None]
    dot = np.einsum("ij,ij->i", emb.out_nrm[ext], radial)
    say(f"  {rec['specimen'].replace('At_Embryo_16cell_', ''):<12} exterior tri={ext.sum():>6}  "
        f"mean(n.r)={dot.mean():+.3f}  frac outward={np.mean(dot > 0):.3f}")

say("")
say("=" * 74)
say("2. ESTIMATOR AGREEMENT (last-division events, n=%d)" % len(last))
say("=" * 74)
pairs = [
    ("angle_deg", "angle_surface_whole_deg",
     "local surface patch vs whole mother patch"),
    ("angle_deg", "angle_outer_daughter_deg",
     "local surface patch vs outer daughter's own free surface"),
    ("angle_deg", "angle_radial_deg",
     "local surface patch vs radial direction"),
    ("angle_deg", "angle_wall_meannormal_deg",
     "wall PCA normal vs area-weighted wall normal"),
]
for a, b, name in pairs:
    d = (last[a] - last[b]).abs()
    r = np.corrcoef(last[a], last[b])[0, 1]
    say(f"  {name:<46} median|diff|={d.median():5.2f} deg  "
        f"p90={d.quantile(.9):5.2f}  max={d.max():5.2f}  r={r:.4f}")
say(f"  wall PCA vs area-weighted normal, direct angle between them: "
    f"median={last.wall_normal_pca_vs_mean_deg.median():.2f} deg  "
    f"max={last.wall_normal_pca_vs_mean_deg.max():.2f} deg")

# classification stability across estimators
for col in ["angle_surface_whole_deg", "angle_outer_daughter_deg",
            "angle_radial_deg", "angle_wall_meannormal_deg"]:
    alt = np.where(last[col] < 45, "periclinal", "anticlinal")
    agree = np.mean(alt == last.orientation_binary.values)
    say(f"  binary call (45 deg) agrees with primary using {col:<28}: "
        f"{agree:.1%}")

say("")
say("=" * 74)
say("3. INDEPENDENT CROSS-CHECK: does the division bury a daughter?")
say("=" * 74)
say("  A periclinal wall separates an outer from an inner daughter, so the")
say("  inner daughter loses its exterior surface. This is measured from the")
say("  mesh alone and never enters the angle calculation.")
g = last.groupby("orientation").exterior_frac_min.describe()[
    ["count", "min", "50%", "max"]]
say(g.to_string())
say("")
buried = last.exterior_frac_min < 0.05
say(f"  events with a buried daughter (exterior fraction < 0.05): "
    f"{buried.sum()} of {len(last)}")
say(f"    their angles: median={last.angle_deg[buried].median():.1f} deg, "
    f"range {last.angle_deg[buried].min():.1f}-{last.angle_deg[buried].max():.1f}")
say(f"    the rest    : median={last.angle_deg[~buried].median():.1f} deg, "
    f"range {last.angle_deg[~buried].min():.1f}-{last.angle_deg[~buried].max():.1f}")
sep = bool(last.angle_deg[buried].max() < last.angle_deg[~buried].min())
say(f"    completely separated by angle: {sep}"
    + ("" if sep else "  (the ranges overlap)"))
from scipy.stats import mannwhitneyu
u, p = mannwhitneyu(last.angle_deg[buried], last.angle_deg[~buried])
say(f"    Mann-Whitney U={u:.0f}, p={p:.3g}")

say("")
say("=" * 74)
say("4. SENSITIVITY TO THE LOCAL-PATCH RADIUS")
say("=" * 74)
rows = []
for f in sorted((OUT / "lineage").glob("At_*.json")):
    rec = json.loads(f.read_text())
    emb = meas.Embryo(rec["mesh"], exclude=rec["excluded_labels"])
    tm = {int(k): v for k, v in rec["tree_map"].items()}
    for p in rec["terminal_sister_pairs"]:
        node = int(p["mother_node"])
        ga, gb = meas.node_children_cells(rec, node)
        w = emb.wall_from_points(ga, gb)
        if w is None:
            continue
        mother = sorted(ga + gb)
        vol = sum(emb.vol[c] for c in mother)
        r0 = (3.0 * vol / (4.0 * np.pi)) ** (1.0 / 3.0)
        row = dict(specimen=rec["specimen"].replace("At_Embryo_16cell_", ""), node=node)
        for k in (0.5, 0.75, 1.0, 1.5, 2.0):
            s = emb.surface_normal(mother, wall=w["points"], radius=k * r0)
            row[f"r{k}"] = meas.acute(w["normal"], s["normal"]) if s else np.nan
        rows.append(row)
sens = pd.DataFrame(rows)
sens.to_csv(OUT / "qc_patch_radius_sensitivity.csv", index=False)
base = sens["r1.0"]
for k in (0.5, 0.75, 1.5, 2.0):
    d = (sens[f"r{k}"] - base).abs()
    same = np.mean((sens[f"r{k}"] < 45) == (base < 45))
    say(f"  radius {k:>4} x mother radius: median|diff|={d.median():5.2f} deg  "
        f"p90={d.quantile(.9):5.2f}  binary call unchanged in {same:.1%}")

(OUT / "validation_report.txt").write_text("\n".join(lines), encoding="utf-8")
print("\nwrote", OUT / "validation_report.txt")
