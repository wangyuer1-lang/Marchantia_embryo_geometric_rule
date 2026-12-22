"""Store the 8 rebuilt Arabidopsis 8-cell lineages (zones + forced zone pairs + bidirectional build + matching Lineage
tree) into a Lineage Builder project, in the GUI's own state format (io.py _session_to_dict / _serialize_build_state).
usage: python write_into_project.py <source.lbw> <target.lbw>      (target may equal source only after a backup)
"""
import sys, os, copy, pickle
sys.path.insert(0, r"<local>/plant_cell_lineage_builder_v12")
from lineage_builder.project_store import read_project, write_project

src, dst = sys.argv[1], sys.argv[2]
OUT = os.path.dirname(os.path.abspath(__file__))
new = pickle.load(open(os.path.join(OUT, "rebuilt_lineages_full.pkl"), "rb"))
p = read_project(src, lazy=False)
ms = p["mesh_states"]
ZONE_COL = [[230, 80, 50], [50, 120, 240], [0, 200, 90], [255, 140, 0], [160, 90, 220], [0, 180, 200], [220, 60, 160],
            [120, 160, 40], [240, 200, 40], [100, 100, 255], [200, 120, 80], [80, 200, 160], [180, 180, 180], [255, 90, 90]]
for name, rec in new.items():
    key = rec["mesh"].replace("\\", "/")
    st = ms[key]                                                        # raises if the sample is not in the project
    tree = st["tree"]; tm = {int(k): tuple(int(x) for x in v) for k, v in rec["tree_map"].items()}
    tree["zones"] = [{"name": z["name"], "cells": z["cells"], "color": ZONE_COL[i % len(ZONE_COL)]}
                     for i, z in enumerate(rec["zones"])]
    tree["forced_zone_pairs"] = list(rec["forced_zone_pairs"])
    # Lineage tab = same tree
    kids = {c for v in tm.values() for c in v}; root = [k for k in tm if k not in kids][0]
    def cells(n):
        return [n] if n not in tm else cells(tm[n][0]) + cells(tm[n][1])
    parent = {c: n for n, v in tm.items() for c in v}
    nodes = {}
    for n in list(tm) + sorted(kids - set(tm)):
        nodes[n] = {"cells": sorted(cells(n)), "children": list(tm[n]) if n in tm else None, "parent": parent.get(n),
                    "made_zones": [], "made_fzp": None}
    tree["prediction"] = {"nodes": nodes, "root": root, "next": max(nodes) + 1}
    # Build result tab
    b = {k: copy.deepcopy(v) for k, v in rec["build"].items() if k not in {"mesh", "original_labels", "orig_vol"}}
    labs = sorted({c for c in kids - set(tm)})
    b["_source_cell_labels"] = labs; b["_source_mesh_labels"] = labs
    st["build"] = b
    print(f"{name}: {len(tree['zones'])} zones, {len(tree['forced_zone_pairs'])} forced pairs, root {root}, tree {tm}")
write_project(dst, p)
print("written", dst, os.path.getsize(dst) // 2**20, "MiB")
