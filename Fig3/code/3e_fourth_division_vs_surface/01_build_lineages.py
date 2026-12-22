"""Build one cell-lineage tree per Arabidopsis 16-cell specimen with the authors'
own Plant Cell Lineage Tree Builder (v11_clean), running its engine headlessly.

Method: `engine.build_tree_bidirectional` — the tool's current reconstruction
(the same one behind the "bidirectional" mode in the GUI). Saved Zone pairs from
`lineage_sessions/session.json` are passed through as hard sister constraints,
because those are the authors' manual input.

Output per specimen: `lineage/<specimen>.json` with the tree map, the leaf sets
of every node, and the terminal sister pairs (both daughters are single cells),
which are the 8-to-16 division events this analysis measures.
"""
from pathlib import Path
import json
import sys
import time

BUILDER = Path(r"<local>/Lineage_Builder_Project"
               r"\plant_cell_lineage_builder_v11_clean")
sys.path.insert(0, str(BUILDER))

SPECIMENS = Path(r"<local>/Lineage_Builder_Project"
                 r"\3D_Mesh_Database\01_specimens")
OUT = Path(__file__).resolve().parent
LINEAGE = OUT / "lineage"
LINEAGE.mkdir(parents=True, exist_ok=True)

# No impurity labels in this series: every At mesh carries exactly 16 clean
# labels (see mesh_selection.json).
EXCLUDE_LABELS = {}


def load_session_constraints(spec_dir, mesh_labels):
    """Return (zone_sets, forced_zone_pairs, zone_names) from a saved session.

    The saved Zones are only usable if their labels exist in the mesh actually
    being built; otherwise the session belongs to a different label numbering
    and is ignored rather than silently mis-applied.
    """
    sess = spec_dir / "lineage_sessions" / "session.json"
    if not sess.exists():
        return None, None, None, "none"
    data = json.loads(sess.read_text())
    zones = data.get("zones") or []
    pairs = data.get("forced_zone_pairs") or []
    if not zones:
        return None, None, None, "session has no zones"
    names = [z.get("name", f"Zone {i}") for i, z in enumerate(zones)]
    sets = [set(int(c) for c in z.get("cells", [])) for z in zones]
    all_cells = set().union(*sets) if sets else set()
    if not all_cells <= set(mesh_labels):
        return None, None, None, "session labels do not match this mesh"
    idx = {n: i for i, n in enumerate(names)}
    fzp = []
    for p in pairs:
        a, b = p.get("zone_a"), p.get("zone_b")
        if a in idx and b in idx:
            fzp.append((idx[a], idx[b]))
    return sets, fzp, names, f"{len(sets)} zones, {len(fzp)} zone pair(s)"


def node_leaves(tree_map, node):
    """All leaf (single-cell) labels below `node`."""
    out, stack = [], [int(node)]
    while stack:
        n = stack.pop()
        if n in tree_map:
            stack.extend(int(c) for c in tree_map[n])
        else:
            out.append(n)
    return sorted(out)


def main():
    import numpy as np
    import pyvista as pv
    from lineage_builder import engine

    selection = {r["specimen"]: r
                 for r in json.loads((OUT / "mesh_selection.json").read_text())}

    summary = []
    for spec, rec in selection.items():
        spec_dir = SPECIMENS / spec
        mesh_path = spec_dir / rec["mesh"]
        mesh = pv.read(str(mesh_path))
        labels = sorted(int(x) for x in
                        np.unique(np.asarray(mesh.cell_data["Label"], int))
                        if x != 0)
        exclude = EXCLUDE_LABELS.get(spec, [])
        kept = [l for l in labels if l not in exclude]

        zones, fzp, names, note = load_session_constraints(spec_dir, kept)
        print(f"\n=== {spec}")
        print(f"    mesh   : {mesh_path.name}")
        print(f"    labels : {len(kept)} kept, excluded {exclude}")
        print(f"    zones  : {note}")

        t0 = time.perf_counter()
        res = engine.build_tree_bidirectional(
            str(mesh_path), progress_cb=lambda m: None,
            exclude=exclude or None,
            zone_sets=zones, forced_zone_pairs=fzp, zone_names=names)
        dt = time.perf_counter() - t0

        tree_map = {int(k): [int(v) for v in vs]
                    for k, vs in (res.get("tree_map") or {}).items()}
        leaves = {n: node_leaves(tree_map, n) for n in tree_map}
        terminal = [(m, a, b) for m, (a, b) in
                    ((m, tree_map[m]) for m in tree_map)
                    if a not in tree_map and b not in tree_map]

        depth, depth_pairs = engine.lineage_depth_groups(
            tree_map, res.get("gen_pairs"), res.get("merge_info"))

        out = dict(
            specimen=spec,
            mesh=str(mesh_path),
            mesh_relative=rec["mesh"],
            excluded_labels=exclude,
            cell_labels=kept,
            zone_constraints=note,
            build_method="bidirectional (v11_clean)",
            builder_version=str(BUILDER.name),
            status=res.get("status", ""),
            converged=bool(res.get("bidirectional_converged", False)),
            elapsed_seconds=round(dt, 2),
            tree_map=tree_map,
            node_leaves=leaves,
            node_depth={int(k): int(v) for k, v in depth.items()},
            terminal_sister_pairs=[dict(mother_node=m, cell_a=a, cell_b=b)
                                   for m, a, b in terminal],
        )
        (LINEAGE / f"{spec}.json").write_text(json.dumps(out, indent=2))
        print(f"    built  : {len(tree_map)} divisions, "
              f"{len(terminal)} terminal sister pairs, "
              f"{'converged' if out['converged'] else 'PASS LIMIT'}, {dt:.1f} s")
        summary.append(dict(specimen=spec, n_cells=len(kept),
                            n_divisions=len(tree_map),
                            n_terminal_pairs=len(terminal),
                            converged=out["converged"],
                            zone_constraints=note,
                            seconds=round(dt, 1)))

    (LINEAGE / "_build_summary.json").write_text(json.dumps(summary, indent=2))
    print("\nwrote", LINEAGE / "_build_summary.json")


if __name__ == "__main__":
    import multiprocessing
    multiprocessing.freeze_support()
    main()
