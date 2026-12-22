"""Seal the suspensor attachment face and re-measure the angle.

The Arabidopsis embryo proper is cut off from its suspensor, so the flat face
where the hypophysis attaches has no neighbouring cell in the mesh and counts as
free surface. It is a real boundary of the embryo, but it is NOT epidermis, and
including it drags the mother's mean surface normal toward a direction about
90 deg away from the protoderm above the division. That is what splits the
Arabidopsis angle distribution into two bands.

This script finds that face and excludes it from the epidermal surface, then
re-measures every division.

Finding the face, without any per-specimen tuning:
  seeds  = the free triangles of cells classified inner (08_inner_outer_label.py).
           An inner cell has no business having free surface; where it does, that
           surface is the attachment face.
  grow   = breadth-first over neighbouring exterior triangles, accepting a
           triangle while its outward normal stays within GROW_ANGLE of the mean
           normal of the seed patch. The face is flat, so growth stops by itself
           at the rim where the protoderm curves away.
  seal   = the grown region is removed from the exterior set; everything else is
           unchanged.

Sealing is applied to Arabidopsis only. Marchantia embryos are whole in these
meshes, with no detached organ, so there is no attachment face to seal; running
the detector there grows over ordinary curved surface instead and must not be
used (verified in _diag_sealed_face.png).
"""
from pathlib import Path
import importlib.util
import json
import numpy as np
import pandas as pd
from scipy.spatial import cKDTree

OUT = Path(__file__).resolve().parent
MP = OUT.parent / "division_plane_vs_epidermis_16cell"
INNER_MAX_FREE = 0.10        # same as 08_inner_outer_label.py
CONTACT_FOR_LAYER = 2.0      # same as 08_inner_outer_label.py
GROW_ANGLE = 35.0            # degrees of normal deviation tolerated while growing

sp = importlib.util.spec_from_file_location("meas", OUT / "02_measure_angles.py")
meas = importlib.util.module_from_spec(sp)
sp.loader.exec_module(meas)


def inner_cells(mesh, exclude):
    """Cells whose free-surface fraction is below the layer threshold."""
    saved = meas.CONTACT_TRI
    meas.CONTACT_TRI = CONTACT_FOR_LAYER
    e = meas.Embryo(mesh, exclude=exclude)
    meas.CONTACT_TRI = saved
    return [c for c in e.labels
            if e.exterior_area([c]) / e.total_area([c]) < INNER_MAX_FREE]


def attachment_face(emb, inner):
    """Boolean mask over triangles: the sealed attachment face."""
    seed = np.isin(emb.lab, inner) & emb.exterior
    if not seed.any():
        return np.zeros(len(emb.lab), bool)
    ref = meas.unit((emb.out_nrm[seed] * emb.area[seed][:, None]).sum(0))
    ext = np.where(emb.exterior)[0]
    tree = cKDTree(emb.cen[ext])
    pairs = tree.query_pairs(r=1.8 * emb.h_tri, output_type="ndarray")
    nbr = [[] for _ in range(len(ext))]
    for i, j in pairs:
        nbr[i].append(j)
        nbr[j].append(i)
    pos = {int(t): k for k, t in enumerate(ext)}
    cos_lim = np.cos(np.radians(GROW_ANGLE))
    keep = np.zeros(len(ext), bool)
    stack = [pos[int(t)] for t in np.where(seed)[0] if int(t) in pos]
    for s in stack:
        keep[s] = True
    while stack:
        k = stack.pop()
        for j in nbr[k]:
            if not keep[j] and emb.out_nrm[ext[j]] @ ref >= cos_lim:
                keep[j] = True
                stack.append(j)
    mask = np.zeros(len(emb.lab), bool)
    mask[ext[keep]] = True
    return mask


rows = []
for folder, species in [(OUT, "Arabidopsis"), (MP, "Marchantia")]:
    for f in sorted((folder / "lineage").glob("*_Embryo_16cell_*.json")):
        rec = json.loads(f.read_text())
        short = rec["specimen"].split("16cell_")[1]
        emb = meas.Embryo(rec["mesh"], exclude=rec["excluded_labels"])
        inner = inner_cells(rec["mesh"], rec["excluded_labels"] or None)
        # Only Arabidopsis is missing an attached organ. On Marchantia the
        # detector misfires: those meshes have no attachment face, so the
        # residual exposure of a nearly-enclosed cell seeds growth over ordinary
        # curved surface (see _diag_sealed_face.png, middle and right panels).
        face = (attachment_face(emb, inner) if species == "Arabidopsis"
                else np.zeros(len(emb.lab), bool))
        ext_before = emb.exterior.copy()
        area_face = float(emb.area[face].sum())
        area_ext = float(emb.area[ext_before].sum())
        print(f"{species[:2]} {short:<16} inner={len(inner):>2}  "
              f"sealed {area_face:8.1f} of {area_ext:8.1f} free area "
              f"({area_face / area_ext:5.1%}), {int(face.sum()):>5} triangles")

        tm = {int(k): v for k, v in rec["tree_map"].items()}
        for p in rec["terminal_sister_pairs"]:
            node = int(p["mother_node"])
            ga, gb = meas.node_children_cells(rec, node)
            mother = sorted(ga + gb)
            w = emb.wall_from_points(ga, gb)
            if w is None:
                continue
            vol = sum(emb.vol[c] for c in mother)
            r_m = (3.0 * vol / (4.0 * np.pi)) ** (1.0 / 3.0)

            emb.exterior = ext_before
            s_open = emb.surface_normal(mother, wall=w["points"], radius=r_m)
            emb.exterior = ext_before & ~face
            s_seal = emb.surface_normal(mother, wall=w["points"], radius=r_m)
            emb.exterior = ext_before

            rows.append(dict(
                species=species, specimen=rec["specimen"], short=short, node=node,
                cells_a="+".join(map(str, ga)), cells_b="+".join(map(str, gb)),
                angle_open_deg=round(meas.acute(w["normal"], s_open["normal"]), 2)
                if s_open else np.nan,
                angle_sealed_deg=round(meas.acute(w["normal"], s_seal["normal"]), 2)
                if s_seal else np.nan,
                mother_touches_face=bool(
                    (face & np.isin(emb.lab, mother)).sum() > 0),
            ))

df = pd.DataFrame(rows)
df["delta"] = df.angle_sealed_deg - df.angle_open_deg
df.to_csv(OUT / "sealed_face_comparison.csv", index=False)

# Carry the sealed angle into the event table, so the figure can use it.
ev = pd.read_csv(OUT / "species_comparison_events.csv")
ev = ev.drop(columns=[c for c in ("angle_sealed_deg",) if c in ev.columns])
ev = ev.merge(df[["specimen", "node", "angle_sealed_deg"]],
              on=["specimen", "node"], how="left")
ev.to_csv(OUT / "species_comparison_events.csv", index=False)
print(f"\nangle_sealed_deg added to species_comparison_events.csv "
      f"({int(ev.angle_sealed_deg.notna().sum())} of {len(ev)} rows filled)")

print("\n" + "=" * 70)
for species, g in df.groupby("species"):
    print(f"{species}  n={len(g)}")
    print(f"  open   : median {g.angle_open_deg.median():5.1f}  "
          f"IQR {g.angle_open_deg.quantile(.25):.1f}-{g.angle_open_deg.quantile(.75):.1f}  "
          f"range {g.angle_open_deg.min():.1f}-{g.angle_open_deg.max():.1f}")
    print(f"  sealed : median {g.angle_sealed_deg.median():5.1f}  "
          f"IQR {g.angle_sealed_deg.quantile(.25):.1f}-{g.angle_sealed_deg.quantile(.75):.1f}  "
          f"range {g.angle_sealed_deg.min():.1f}-{g.angle_sealed_deg.max():.1f}")
    t = g[g.mother_touches_face]
    print(f"  divisions whose mother touches the sealed face: {len(t)}")
    if len(t):
        print(f"    open median {t.angle_open_deg.median():.1f} -> "
              f"sealed {t.angle_sealed_deg.median():.1f}  "
              f"(shift {t.delta.median():+.1f} deg)")
    u = g[~g.mother_touches_face]
    if len(u):
        print(f"  the rest: open median {u.angle_open_deg.median():.1f} -> "
              f"sealed {u.angle_sealed_deg.median():.1f}  "
              f"(shift {u.delta.median():+.1f} deg)")
print("\nwrote", OUT / "sealed_face_comparison.csv")
