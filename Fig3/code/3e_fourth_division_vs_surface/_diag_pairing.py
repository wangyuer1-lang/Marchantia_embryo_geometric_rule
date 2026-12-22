"""Is the reconstructed sister pairing right for the Arabidopsis dermatogen stage?

At 16 cells the Arabidopsis embryo proper is 8 protoderm cells over 8 inner
cells, and every one of the eight 8-to-16 divisions is periclinal. So the true
lineage must be a perfect matching between the outer set and the inner set, and
each matched wall must be tangential to the outer cell's own free surface.

This script does not touch the lineage engine. It only asks, per embryo:
  - which outer/inner pairs share a wall, and how big it is;
  - for every candidate pair, the angle between that wall and the outer cell's
    own exterior-surface normal (0 = tangential = periclinal);
  - the best perfect matching under two independent objectives (largest shared
    wall area, and smallest wall-to-surface angle), and whether they agree with
    each other and with the reconstructed lineage.
"""
from pathlib import Path
import importlib.util
import itertools
import json
import numpy as np

OUT = Path(__file__).resolve().parent
sp = importlib.util.spec_from_file_location("m", OUT / "02_measure_angles.py")
m = importlib.util.module_from_spec(sp)
sp.loader.exec_module(m)


def matching(cost, outer, inner):
    """Minimum-cost perfect matching (8x8, brute force over permutations)."""
    best, best_c = None, np.inf
    for perm in itertools.permutations(range(len(inner))):
        c = sum(cost[i][perm[i]] for i in range(len(outer)))
        if c < best_c:
            best_c, best = c, perm
    return [(outer[i], inner[best[i]]) for i in range(len(outer))], best_c


for f in sorted((OUT / "lineage").glob("At_*.json")):
    rec = json.loads(f.read_text())
    short = rec["specimen"].replace("At_Embryo_16cell_", "")
    emb = m.Embryo(rec["mesh"])
    frac = {c: emb.exterior_area([c]) / emb.total_area([c]) for c in emb.labels}
    outer = sorted([c for c in emb.labels if frac[c] >= 0.30])
    inner = sorted([c for c in emb.labels if frac[c] < 0.30])
    if len(outer) != 8 or len(inner) != 8:
        print(f"{short}: {len(outer)} outer / {len(inner)} inner - not 8+8, skipped")
        continue

    area = np.zeros((8, 8))
    ang = np.full((8, 8), 90.0)
    for i, o in enumerate(outer):
        # the outer cell's OWN free surface, which is unambiguous protoderm
        so = emb.surface_normal([o])
        for j, n in enumerate(inner):
            sel = ((emb.lab == o) & (emb.partner == n)) | \
                  ((emb.lab == n) & (emb.partner == o))
            area[i, j] = emb.area[sel].sum()
            if area[i, j] <= 0:
                continue
            w = emb.wall_from_points([o], [n])
            if w is not None:
                ang[i, j] = m.acute(w["normal"], so["normal"])

    match_area, _ = matching(-area, outer, inner)
    match_ang, _ = matching(ang, outer, inner)
    lineage = set()
    for p in rec["terminal_sister_pairs"]:
        a, b = int(p["cell_a"]), int(p["cell_b"])
        lineage.add((a, b) if a in outer else (b, a))

    sa, sg = set(match_area), set(match_ang)
    ang_of = {(outer[i], inner[j]): ang[i, j] for i in range(8) for j in range(8)}
    print(f"\n=== {short}")
    print(f"  max-wall-area matching vs min-angle matching agree on "
          f"{len(sa & sg)}/8 pairs")
    print(f"  reconstructed lineage agrees with max-area matching on "
          f"{len(lineage & sa)}/8, with min-angle matching on {len(lineage & sg)}/8")
    print("  outer inner | wall area | angle(wall, outer cell surface)")
    for o, n in sorted(match_area):
        tags = []
        if (o, n) in lineage:
            tags.append("lineage")
        if (o, n) in sg:
            tags.append("min-angle")
        i, j = outer.index(o), inner.index(n)
        print(f"   {o:>5} {n:>5} | {area[i, j]:9.1f} | {ang_of[(o, n)]:6.1f}   "
              f"{' '.join(tags)}")
    extra = sorted(lineage - sa)
    if extra:
        print("  lineage-only pairs:", [(o, n, round(ang_of[(o, n)], 1),
                                         round(area[outer.index(o),
                                                    inner.index(n)], 1))
                                        for o, n in extra])
