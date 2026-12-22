"""Angle between each division plane and the outer (epidermal) surface, for
Arabidopsis 16-cell embryos.

For every division event in the reconstructed lineage the two daughter groups
are known, so the division plane is taken from the REAL shared wall between them
(not a centroid-connection proxy), following the method already used in
`revise/realwall_angles.py`:

    h    = median nearest-neighbour spacing of daughter A's mesh points
    wall = points of A within 1.5 h of any point of B
    n_w  = smallest-eigenvalue axis of the wall's covariance (PCA plane normal)

The outer surface is the part of the mother's surface that touches no other cell
(same contact test the lineage engine uses, `extract_cell_model`: a triangle is
interface if another cell's triangle centroid lies within 1.2 h_tri, otherwise
exterior). Its orientation near the division site is

    n_s  = area-weighted mean of the outward unit normals of the mother's
           exterior triangles lying within one mother-radius OF THE WALL
           SURFACE (distance to the nearest wall point)

Distance to the wall's centroid must not be used to select that patch: a
division wall is curved, and the mean of a curved wall's points sits inside its
curvature, off the wall itself. On the Arabidopsis dermatogen protoderm, a thin
strongly curved shell, that displacement excluded the cap directly above the
wall and kept only a splayed rim, reporting 55 deg for a 17 deg periclinal wall.

and the reported angle is the acute angle between the two planes,

    angle = arccos |n_w . n_s|   in [0, 90] degrees

    0  deg  = division plane parallel to the epidermis  -> PERICLINAL
    90 deg  = division plane perpendicular to the epidermis -> ANTICLINAL

Two independent estimators of the surface direction are carried alongside as
robustness checks: the same mean normal over the mother's WHOLE exterior patch,
and the radial direction from the embryo centroid to the wall centre.
"""
from pathlib import Path
import json
import numpy as np
import pandas as pd
import pyvista as pv
from scipy.spatial import cKDTree, ConvexHull

OUT = Path(__file__).resolve().parent
LINEAGE = OUT / "lineage"
CONTACT_TRI = 1.2      # engine.extract_cell_model interface test, in triangle h
CONTACT_PTS = 1.5      # realwall_angles.py wall test, in point spacing h
PERI_MAX = 30.0        # angle bands for the three-way call
ANTI_MIN = 60.0


def unit(v):
    n = np.linalg.norm(v)
    return v / n if n else v


def acute(a, b):
    c = abs(float(np.clip(np.dot(unit(a), unit(b)), -1.0, 1.0)))
    return float(np.degrees(np.arccos(c)))


class Embryo:
    """Triangle-level description of one labelled embryo mesh."""

    def __init__(self, mesh_path, exclude=()):
        m = pv.read(str(mesh_path))
        lab = np.asarray(m.cell_data["Label"], int)
        if exclude:
            lab = np.where(np.isin(lab, list(exclude)), 0, lab)
        pts = np.asarray(m.points, float)
        tri = np.asarray(m.cell_connectivity).reshape(m.n_cells, 3)
        v0, v1, v2 = pts[tri[:, 0]], pts[tri[:, 1]], pts[tri[:, 2]]
        cross = np.cross(v1 - v0, v2 - v0)
        area = 0.5 * np.linalg.norm(cross, axis=1)
        with np.errstate(invalid="ignore", divide="ignore"):
            nrm = cross / np.linalg.norm(cross, axis=1)[:, None]
        nrm = np.nan_to_num(nrm)
        cen = pts[tri].mean(1)
        sv = np.einsum("ij,ij->i", v0, np.cross(v1, v2)) / 6.0

        self.mesh, self.points, self.lab = m, pts, lab
        self.tri, self.area, self.cen, self.nrm, self.sv = tri, area, cen, nrm, sv
        self.labels = sorted(int(x) for x in np.unique(lab) if x != 0)
        self.h_tri = float(np.sqrt(area.mean()))
        # Mesh point spacing. MorphoGraphX writes each cell's surface with its
        # own copy of the shared-wall vertices, so a plain nearest-neighbour
        # median over the raw points is 0 (every wall vertex has an exact twin).
        # The spacing has to be measured on the DISTINCT positions.
        uniq = np.unique(np.round(pts, 6), axis=0)
        self.h_pts = float(np.median(cKDTree(uniq).query(uniq, k=2)[0][:, 1]))

        # Per label: volume, and the sign that makes triangle normals point OUT
        # of that cell (a closed surface with outward normals has positive
        # signed-tetrahedron volume).
        self.vol, self.sign = {}, {}
        for c in self.labels:
            idx = lab == c
            s = float(sv[idx].sum())
            self.vol[c] = abs(s)
            self.sign[c] = 1.0 if s > 0 else -1.0
        self.out_nrm = nrm * np.array(
            [self.sign.get(int(l), 1.0) for l in lab])[:, None]

        # Contact: nearest triangle centroid belonging to a DIFFERENT cell.
        nz = np.where(lab != 0)[0]
        self.nz = nz
        part = np.full(len(lab), -1, int)     # partner label, -1 = exterior
        for c in self.labels:
            own = np.where(lab == c)[0]
            other = nz[lab[nz] != c]
            d, j = cKDTree(cen[other]).query(cen[own], k=1)
            hit = d < CONTACT_TRI * self.h_tri
            part[own[hit]] = lab[other[j[hit]]]
        self.partner = part
        self.exterior = (lab != 0) & (part < 0)

        self.embryo_centroid = (cen[nz] * area[nz][:, None]).sum(0) / area[nz].sum()
        try:
            self._hull_eq = ConvexHull(pts[np.isin(np.arange(len(pts)),
                                                   np.unique(tri[nz]))]).equations
        except Exception:
            self._hull_eq = None

    # -- helpers -------------------------------------------------------
    def group_point_idx(self, cells):
        """Mesh point indices belonging to a group of cells."""
        sel = np.isin(self.lab, list(cells))
        return np.unique(self.tri[sel])

    def hull_depth(self, p):
        if self._hull_eq is None:
            return float("nan")
        return float(-(self._hull_eq[:, :3] @ p + self._hull_eq[:, 3]).max())

    def exterior_area(self, cells):
        sel = np.isin(self.lab, list(cells)) & self.exterior
        return float(self.area[sel].sum())

    def total_area(self, cells):
        sel = np.isin(self.lab, list(cells))
        return float(self.area[sel].sum())

    # -- the two directions -------------------------------------------
    def wall_from_points(self, cells_a, cells_b):
        """Real shared wall between two groups, as in realwall_angles.py."""
        pa = self.points[self.group_point_idx(cells_a)]
        pb = self.points[self.group_point_idx(cells_b)]
        if len(pa) < 10 or len(pb) < 10:
            return None
        h = self.h_pts
        d, _ = cKDTree(pb).query(pa, k=1)
        wall = pa[d < CONTACT_PTS * h]
        if len(wall) < 20:
            wall = pa[d < 3.0 * h]
        if len(wall) < 20:
            return None
        o = wall.mean(0)
        x = wall - o
        evals, evec = np.linalg.eigh(x.T @ x)
        n = unit(evec[:, 0])
        rms = float(np.sqrt(evals[0] / len(wall)))
        rad = float(np.sqrt(max(evals[1], 0) / len(wall)))
        return dict(normal=n, centre=o, points=wall, n_points=len(wall),
                    rms_residual=rms, radius=rad,
                    planarity=float(rms / rad) if rad > 0 else np.nan)

    def wall_triangles(self, cells_a, cells_b):
        """Interface triangles of the A-side, for the area-weighted normal."""
        a, b = set(cells_a), set(cells_b)
        sel = np.isin(self.lab, list(a)) & np.isin(self.partner, list(b))
        if not sel.any():
            return None
        w = self.area[sel]
        n = (self.out_nrm[sel] * w[:, None]).sum(0)
        return dict(normal=unit(n), area=float(w.sum()),
                    centre=(self.cen[sel] * w[:, None]).sum(0) / w.sum(),
                    n_tri=int(sel.sum()),
                    coherence=float(np.linalg.norm(n) / w.sum()))

    def surface_normal(self, cells, wall=None, radius=None, centre=None):
        """Area-weighted mean outward normal of a group's exterior patch.

        With `wall` and `radius`, the patch is restricted to the exterior
        triangles lying within `radius` of the WALL SURFACE, measured as the
        distance to the nearest wall point.

        Distance to the wall's centroid must NOT be used for this. A division
        wall is curved, and the mean of a curved wall's points lies inside its
        curvature, well off the wall itself. On the Arabidopsis dermatogen
        protoderm, which is a thin strongly curved shell, that displacement
        excluded the whole cap sitting directly above the wall (its nearest
        triangle was 5.5 um from the wall centroid against a 6.0 um radius) and
        kept only a rim, whose splayed normals turned a 17 deg periclinal wall
        into a 55 deg one. Distance to the nearest wall point is curvature-proof
        and also drops a buried daughter's far-side exposure by itself.

        `centre` is accepted only for the deprecated centroid-ball variant, kept
        so the old behaviour can still be reported for comparison.
        """
        sel = np.isin(self.lab, list(cells)) & self.exterior
        if wall is not None and radius is not None:
            d, _ = cKDTree(np.asarray(wall)).query(self.cen, k=1)
            near = sel & (d < radius)
            if self.area[near].sum() > 0.10 * self.area[sel].sum():
                sel = near
        elif centre is not None and radius is not None:
            near = sel & (np.linalg.norm(self.cen - centre, axis=1) < radius)
            if self.area[near].sum() > 0.10 * self.area[sel].sum():
                sel = near
        if not sel.any():
            return None
        w = self.area[sel]
        n = (self.out_nrm[sel] * w[:, None]).sum(0)
        return dict(normal=unit(n), area=float(w.sum()), n_tri=int(sel.sum()),
                    flatness=float(np.linalg.norm(n) / w.sum()),
                    centre=(self.cen[sel] * w[:, None]).sum(0) / w.sum())


def node_children_cells(rec, node):
    """Leaf label sets of the two daughters of `node`."""
    tm = {int(k): v for k, v in rec["tree_map"].items()}
    leaves = {int(k): v for k, v in rec["node_leaves"].items()}
    a, b = tm[int(node)]
    ga = leaves.get(int(a), [int(a)])
    gb = leaves.get(int(b), [int(b)])
    return ga, gb


def main():
    rows = []
    for f in sorted(LINEAGE.glob("At_*.json")):
        rec = json.loads(f.read_text())
        spec = rec["specimen"]
        emb = Embryo(rec["mesh"], exclude=rec["excluded_labels"])
        tm = {int(k): v for k, v in rec["tree_map"].items()}
        depth = {int(k): int(v) for k, v in rec["node_depth"].items()}
        max_depth = max(depth[n] for n in tm)
        print(f"=== {spec}  ({len(emb.labels)} cells, h_tri={emb.h_tri:.3f})")

        for node in sorted(tm, key=lambda n: (depth[n], n)):
            ga, gb = node_children_cells(rec, node)
            mother = sorted(ga + gb)
            terminal = len(ga) == 1 and len(gb) == 1

            w = emb.wall_from_points(ga, gb)
            wt = emb.wall_triangles(ga, gb)
            if w is None or wt is None:
                print(f"    node {node}: no wall recovered - skipped")
                continue

            vol_m = sum(emb.vol[c] for c in mother)
            r_m = (3.0 * vol_m / (4.0 * np.pi)) ** (1.0 / 3.0)
            s_loc = emb.surface_normal(mother, wall=w["points"], radius=r_m)
            s_all = emb.surface_normal(mother)
            s_old = emb.surface_normal(mother, centre=w["centre"], radius=r_m)
            if s_loc is None or s_all is None:
                print(f"    node {node}: mother has no exterior surface - skipped")
                continue
            radial = unit(w["centre"] - emb.embryo_centroid)

            ea, eb = emb.exterior_area(ga), emb.exterior_area(gb)
            ta, tb = emb.total_area(ga), emb.total_area(gb)
            va = sum(emb.vol[c] for c in ga)
            vb = sum(emb.vol[c] for c in gb)
            # free surface of the more exposed daughter alone, which is
            # unambiguously epidermis whatever the other daughter does
            outer_grp = ga if (ea / ta if ta else 0) >= (eb / tb if tb else 0) else gb
            s_out = emb.surface_normal(outer_grp)

            ang = acute(w["normal"], s_loc["normal"])
            rows.append(dict(
                specimen=spec,
                specimen_short=spec.replace("At_Embryo_16cell_", ""),
                node=int(node), depth=int(depth[node]),
                generation=int(depth[node]) + 1,
                is_last_division=bool(terminal),
                cells_a="+".join(map(str, ga)), cells_b="+".join(map(str, gb)),
                n_cells_a=len(ga), n_cells_b=len(gb),
                # --- the answer -------------------------------------
                angle_deg=round(ang, 2),
                orientation=("periclinal" if ang < PERI_MAX else
                             "anticlinal" if ang > ANTI_MIN else "oblique"),
                orientation_binary=("periclinal" if ang < 45 else "anticlinal"),
                # --- robustness -------------------------------------
                angle_surface_whole_deg=round(
                    acute(w["normal"], s_all["normal"]), 2),
                angle_outer_daughter_deg=round(
                    acute(w["normal"], s_out["normal"]), 2)
                if s_out else np.nan,
                angle_centroid_ball_deg=round(
                    acute(w["normal"], s_old["normal"]), 2)
                if s_old else np.nan,
                angle_radial_deg=round(acute(w["normal"], radial), 2),
                angle_wall_meannormal_deg=round(
                    acute(wt["normal"], s_loc["normal"]), 2),
                wall_normal_pca_vs_mean_deg=round(
                    acute(w["normal"], wt["normal"]), 2),
                # --- QC ---------------------------------------------
                wall_points=int(w["n_points"]),
                wall_planarity=round(float(w["planarity"]), 4),
                wall_area=round(wt["area"], 2),
                wall_normal_coherence=round(wt["coherence"], 3),
                surface_patch_area=round(s_loc["area"], 2),
                surface_patch_tri=int(s_loc["n_tri"]),
                surface_patch_flatness=round(s_loc["flatness"], 3),
                mother_radius=round(float(r_m), 3),
                # --- the independent inner/outer signature ----------
                exterior_frac_a=round(ea / ta, 4) if ta else np.nan,
                exterior_frac_b=round(eb / tb, 4) if tb else np.nan,
                exterior_frac_min=round(min(ea / ta, eb / tb), 4)
                if ta and tb else np.nan,
                hull_depth_a=round(emb.hull_depth(
                    np.mean([emb.cen[emb.lab == c].mean(0) for c in ga], 0)), 3),
                hull_depth_b=round(emb.hull_depth(
                    np.mean([emb.cen[emb.lab == c].mean(0) for c in gb], 0)), 3),
                volume_a=round(va, 1), volume_b=round(vb, 1),
                volume_ratio=round(min(va, vb) / max(va, vb), 3),
                wall_normal=[round(float(x), 5) for x in w["normal"]],
                surface_normal=[round(float(x), 5) for x in s_loc["normal"]],
                wall_centre=[round(float(x), 3) for x in w["centre"]],
                max_depth=int(max_depth),
            ))
            if terminal:
                print(f"    {ga[0]:>4} | {gb[0]:<4}  angle={ang:5.1f}  "
                      f"({rows[-1]['orientation']:<10}) "
                      f"wall_n={w['n_points']:>5} planarity={w['planarity']:.3f} "
                      f"ext_frac={rows[-1]['exterior_frac_min']:.3f}")

    df = pd.DataFrame(rows)
    df.to_csv(OUT / "division_plane_vs_epidermis_all_divisions.csv", index=False)
    last = df[df.is_last_division].copy()
    last.to_csv(OUT / "division_plane_vs_epidermis_last_division.csv", index=False)
    print(f"\nall divisions      : {len(df)} events, "
          f"{df.specimen.nunique()} embryos")
    print(f"last division only : {len(last)} events, "
          f"{last.specimen.nunique()} embryos")
    print(last.groupby("orientation").size().to_string())
    print(f"median angle = {last.angle_deg.median():.1f} deg   "
          f"IQR {last.angle_deg.quantile(.25):.1f}-{last.angle_deg.quantile(.75):.1f}")


if __name__ == "__main__":
    main()
