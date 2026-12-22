import sys, json, re
from meshlib import *

OUT = "clips/"
os.makedirs(OUT, exist_ok=True)
FPS = 30
FONT = "<local>/segoeui.ttf"

SAMPLES = {
    2: AXC + "2 cell_250711_5-3_A1/",
    4: AXC + "4 cell_250711_3-2_A1/",
    8: AXC + "8 cell_251203_f6_A1/",
}
MP2 = AXC + "2 cell_250407_1_A1/"   # keep: minimum-area demo numbers come from this embryo
S16 = ROOT + "PM segmentation/16 cell_251203_f15_A1/"      # inner-cell demo (4 inner cells) + mother cells
S16_TT = ROOT + "PM segmentation/16 cell_251203_f17_A1/"   # 16-cell turntable
S16_NONE = ROOT + "PM segmentation/16 cell_251203_f27_A1/"


def smooth(m):
    try:
        m = m.smooth_taubin(n_iter=40, pass_band=0.05)
        return m.compute_normals(auto_orient_normals=True, consistent_normals=True, split_vertices=False)
    except Exception:
        return m


def parse_topdown(path):
    kids = {}
    for line in open(path, encoding="utf-8"):
        mm = re.match(r"\s*(\d+):\s*(\d+)\s*\+\s*(\d+)", line)
        if mm:
            a, b, c = map(int, mm.groups())
            kids[a] = (b, c)
    root = max(kids, key=lambda k: 0)  # placeholder
    allc = {x for v in kids.values() for x in v}
    root = [k for k in kids if k not in allc][0]

    def leaves(n):
        if n not in kids:
            return {n}
        return leaves(kids[n][0]) | leaves(kids[n][1])
    return leaves(kids[root][0]), leaves(kids[root][1])


def drop_fragments(cells, frac=0.2):
    med = np.median([m.volume for m in cells.values()])
    return {k: v for k, v in cells.items() if v.volume > frac * med}


def load_stage(n, d16=None, d=None):
    if n == 16:
        d16 = d16 or S16
        f = glob.glob(d16 + "*_A1.vtu")
        f = [x for x in f if not re.search(r"-\d\.vtu$", x)][0]
        cells = drop_fragments(split_cells(pv.read(f)))
        halves = parse_topdown(d16 + "results_topdown.txt")
        halves = (halves[0] & set(cells), halves[1] & set(cells))
    else:
        d = d or SAMPLES[n]
        cells = split_cells(pv.read(glob.glob(d + "*axis_corrected.vtu")[0]))
        halves = lineage_halves(d, n)
    cells = {k: smooth(v) for k, v in cells.items()}
    cells, hyp = orient_embryo(cells, halves, axis=None if n == 16 else (0, 1, 0))
    return cells, hyp


def inner_cells(cells, tol=1.2):
    out = set()
    for l, m in cells.items():
        a = np.asarray(m.points)
        b = np.vstack([np.asarray(mm.points) for k, mm in cells.items() if k != l])
        d, _ = cKDTree(b).query(a)
        if (d < tol).mean() > 0.93:
            out.add(l)
    return out


def lineage_colors(cells, hyp):
    hl = sorted(hyp)
    el = sorted(set(cells) - set(hyp))
    col = {}
    for i, l in enumerate(hl):
        col[l] = shade(HYP, i, len(hl))
    for i, l in enumerate(el):
        col[l] = shade(EPI, i, len(el))
    return col


def turntable(name, n, secs=6.0, deg=160, el=14, dist=4.5):
    cells, hyp = load_stage(n, d16=S16_TT)
    R = radius_of(cells)
    col = lineage_colors(cells, hyp)
    pl = new_plotter()
    for l, m in cells.items():
        add_cell(pl, shrink(m, 0.955), col[l])
    w = Writer(OUT + name + ".mp4")
    N = int(secs * FPS)
    for i in range(N):
        set_view(pl, R, -deg / 2 + deg * i / (N - 1), el, dist)
        w.add(snap(pl))
    w.close()
    pl.close()
    print("done", name)


def exploded8(secs=8.0):
    cells, hyp = load_stage(8)
    R = radius_of(cells)
    col = lineage_colors(cells, hyp)
    pl = new_plotter()
    actors = {}
    base = {}
    for l, m in cells.items():
        mm = shrink(m, 0.955)
        base[l] = (np.asarray(mm.points).copy(), np.asarray(mm.points).mean(0))
        actors[l] = mm
        add_cell(pl, mm, col[l])
    w = Writer(OUT + "exploded8.mp4")
    N = int(secs * FPS)
    for i in range(N):
        t = i / (N - 1)
        k = ease(min(1, t / 0.35)) - ease((t - 0.65) / 0.35) if t > 0.65 else ease(min(1, t / 0.35))
        for l, mm in actors.items():
            P0, c = base[l]
            mm.points = P0 + c / np.linalg.norm(c) * k * 0.45 * R
        set_view(pl, R, -40 + 100 * t, 18, 4.6)
        w.add(snap(pl))
    w.close()
    pl.close()
    print("done exploded8")


def inner16(src, name, secs=10.0, az0=-50):
    cells, hyp = load_stage(16, d16=src)
    inn = inner_cells(cells)
    print(name, "inner", inn)
    R = radius_of(cells)
    col = lineage_colors(cells, hyp)
    pl = new_plotter()
    outer = []
    for l, m in cells.items():
        a = add_cell(pl, shrink(m, 0.955), col[l])
        if l not in inn:
            outer.append((a, col[l]))
    glass = np.array([0.80, 0.84, 0.92])
    w = Writer(OUT + name + ".mp4")
    N = int(secs * FPS)
    for i in range(N):
        t = i / (N - 1)
        k = ease((t - 0.3) / 0.3)
        for a, c in outer:
            a.GetProperty().SetOpacity(1 - 0.84 * k)
            a.GetProperty().SetColor(*((1 - k) * c + k * glass))
        set_view(pl, R, az0 + 140 * t, 16, 4.3)
        w.add(snap(pl))
    w.close()
    pl.close()
    json.dump({"inner": sorted(int(x) for x in inn), "n": len(cells)}, open(OUT + name + ".json", "w"))
    print("done", name)


# ---------------- minimum-area plane sweep on the real 2-cell embryo ----------------
def section(cells, normal, origin):
    normal = normal / np.linalg.norm(normal)
    u = np.cross(normal, [1, 0, 0]) if abs(normal[0]) < 0.9 else np.cross(normal, [0, 1, 0])
    u /= np.linalg.norm(u)
    v = np.cross(normal, u)
    area = 0.0
    polys = []
    for m in cells.values():
        s = m.slice(normal=normal, origin=origin)
        if s.n_points < 3:
            continue
        s = s.strip(join=True)
        P = np.asarray(s.points)
        lines = s.lines
        i = 0
        while i < len(lines):
            k = lines[i]
            idx = lines[i + 1:i + 1 + k]
            i += 1 + k
            if k < 5:
                continue
            Q = P[idx]
            x, y = (Q - origin) @ u, (Q - origin) @ v
            a = 0.5 * abs(np.dot(x, np.roll(y, -1)) - np.dot(y, np.roll(x, -1)))
            area += a
            polys.append(Q)
    return area, polys


def poly_mesh(polys):
    ms = []
    for Q in polys:
        faces = np.hstack([[len(Q)], np.arange(len(Q))])
        ms.append(pv.PolyData(Q, faces=faces).triangulate())
    return ms


def minplane2(secs=16.0, sample=None, name='minplane2'):
    if sample is None:
        cells, hyp = load_stage(2, d=MP2)
    else:
        d = AXC + sample + '/'
        cells = {k: smooth(v) for k, v in split_cells(pv.read(glob.glob(d + '*axis_corrected.vtu')[0])).items()}
        labs0 = sorted(cells)
        cells, hyp = orient_embryo(cells, ((labs0[0],), (labs0[1],)), axis=(0, 1, 0))
    R = radius_of(cells)
    labs = sorted(cells)
    P = np.vstack([np.asarray(m.points) for m in cells.values()])
    # centroid of the solid (approx: volume-weighted centroids of closed cells)
    vols = [cells[l].volume for l in labs]
    cents = [np.asarray(cells[l].center_of_mass()) for l in labs]
    C = np.average(cents, axis=0, weights=vols)
    # actual division wall: points of cell A close to cell B
    A, B = cells[labs[0]], cells[labs[1]]
    d, _ = cKDTree(np.asarray(B.points)).query(np.asarray(A.points))
    wallmask = d < 1.5
    W = np.asarray(A.points)[wallmask]
    wc = W.mean(0)
    _, _, vt = np.linalg.svd(W - wc)
    n_obs = vt[2] if vt[2][2] > 0 else -vt[2]
    wall = A.extract_points(wallmask, adjacent_cells=False).extract_surface(algorithm="dataset_surface")
    # sweep normals: tilt about x-axis and y-axis
    angs = np.linspace(-75, 75, 61)
    data = {"x": [], "y": []}
    for axname in ("x", "y"):
        for a in angs:
            r = np.radians(a)
            n = np.array([0, np.sin(r), np.cos(r)]) if axname == "x" else np.array([np.sin(r), 0, np.cos(r)])
            ar, _ = section(cells, n, C)
            data[axname].append(ar)
    ax_best = min(("x", "y"), key=lambda k: min(data[k]))
    ib = int(np.argmin(data[ax_best]))
    best_ang = angs[ib]
    # finer global search over the hemisphere
    best = (1e18, None)
    for th in np.linspace(0, 80, 33):
        for ph in np.linspace(0, 360, 49)[:-1]:
            t, p = np.radians(th), np.radians(ph)
            n = np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
            ar, _ = section(cells, n, C)
            if ar < best[0]:
                best = (ar, n)
    n_min = best[1]
    tilt_obs = np.degrees(np.arccos(abs(n_obs[2])))
    dtheta = np.degrees(np.arccos(abs(np.dot(n_obs, n_min))))
    meta = {"angles": angs.tolist(), "area_x": data["x"], "area_y": data["y"], "min_area": best[0],
            "n_min": n_min.tolist(), "n_obs": n_obs.tolist(), "tilt_obs_deg": tilt_obs,
            "angle_obs_vs_min_deg": dtheta}
    frames_log = []
    print(meta["min_area"], tilt_obs, dtheta)

    # ---- render ----
    vv = np.cross(n_obs, n_min)
    if np.linalg.norm(vv) < 0.05:
        vv = np.cross(n_min, [0, 0, 1]) if abs(n_min[2]) < 0.99 else np.array([1.0, 0, 0])
        vv = np.cross(vv, n_min)
    az0 = np.degrees(np.arctan2(vv[0], -vv[1]))
    pl = new_plotter()
    shell = []
    for l in labs:
        shell.append(pl.add_mesh(cells[l], color=(0.80, 0.84, 0.92), opacity=0.16, smooth_shading=True,
                                 specular=0.4, ambient=0.25))
    pl.add_mesh(pv.Sphere(radius=0.035 * R, center=C), color="white", smooth_shading=True)
    sec_actor = [None]
    N = int(secs * FPS)
    sweep_end = int(0.62 * N)
    wall_actor = None
    min_actor = None
    for i in range(N):
        t = i / (N - 1)
        if i <= sweep_end:
            s = i / sweep_end
            a = np.radians(75 * np.sin(2 * np.pi * s * 1.0) * (1 - 0.0 * s))
            n = np.array([0, np.sin(a), np.cos(a)])
            if s > 0.85:
                k = ease((s - 0.85) / 0.15)
                n = (1 - k) * n + k * n_min
                n /= np.linalg.norm(n)
            ar, polys = section(cells, n, C)
            if sec_actor[0] is not None:
                for act in sec_actor[0]:
                    pl.remove_actor(act)
            col = PINK if s > 0.97 else np.array([0.62, 0.68, 0.80])
            sec_actor[0] = [pl.add_mesh(pm, color=col, opacity=0.92 if s > 0.97 else 0.6, ambient=0.35) for pm in poly_mesh(polys)]
            frames_log.append([i, float(np.degrees(np.arctan2(n[1], n[2]))), float(ar)])
        elif wall_actor is None:
            wall_actor = pl.add_mesh(wall, color=(0.93, 0.95, 1.0), opacity=0.95, smooth_shading=True, ambient=0.3)
        if wall_actor is not None:
            wall_actor.GetProperty().SetOpacity(0.95 * ease((i - sweep_end) / (0.1 * N)))
        set_view(pl, R, az0 - 35 + 50 * t, 14, 4.3)
        w_img = snap(pl)
        if i == 0:
            w = Writer(OUT + name + ".mp4")
        w.add(w_img)
    w.close()
    pl.close()
    meta["frames"] = frames_log
    meta["sweep_end"] = sweep_end
    json.dump(meta, open(OUT + name + ".json", "w"), indent=1)
    print("done", name)


if __name__ == "__main__":
    which = sys.argv[1:]
    for job in which:
        if job.startswith("tt"):
            n = int(job[2:])
            turntable(f"stage{n}", n)
        elif job == "exploded8":
            exploded8()
        elif job == "inner16":
            inner16(S16, "inner16")
        elif job == "inner16none":
            inner16(S16_NONE, "inner16none", az0=5)
        elif job == "minplane2":
            minplane2()
        elif job == "minplane2b":
            minplane2(sample="2 cell_250711_1_A1", name="minplane2b")


def wall_tilt(cells, A, B):
    PA = np.vstack([np.asarray(cells[l].points) for l in A]); PB = np.vstack([np.asarray(cells[l].points) for l in B])
    dd, _ = cKDTree(PB).query(PA); W = PA[dd < 1.5]
    _, _, vt = np.linalg.svd(W - W.mean(0)); n = vt[2]
    return np.degrees(np.arccos(abs(n[2])))


def gallery2(secs=8.0, k=6):
    items = []
    for d in sorted(glob.glob(AXC + "2 cell_*/")):
        try:
            cells = split_cells(pv.read(glob.glob(d + "*axis_corrected.vtu")[0]))
            if len(cells) != 2:
                continue
            labs = sorted(cells)
            cells, hyp = orient_embryo(cells, ((labs[0],), (labs[1],)), axis=(0, 1, 0))
            items.append((wall_tilt(cells, (labs[0],), (labs[1],)), d, cells, hyp))
        except Exception as e:
            print("skip", d, e)
    items.sort(key=lambda x: x[0])
    pick = [items[int(round(i * (len(items) - 1) / (k - 1)))] for i in range(k)]
    print([(round(p[0], 1), os.path.basename(p[1][:-1])) for p in pick])
    pl = new_plotter()
    Rm = 1.0
    gap = 1.8
    xs = (np.arange(k) - (k - 1) / 2) * gap
    meshes = []
    for x, (tl, d, cells, hyp) in zip(xs, pick):
        sc = 1.0 / radius_of(cells)
        labs = sorted(cells)
        PA = np.asarray(cells[labs[0]].points); PB = np.asarray(cells[labs[1]].points)
        dd, _ = cKDTree(PB).query(PA); W = PA[dd < 1.5]
        nrm = np.linalg.svd(W - W.mean(0))[2][2]
        phi = np.arctan2(nrm[1], nrm[0])
        c_, s_ = np.cos(-phi), np.sin(-phi)
        Rz = np.array([[c_, -s_, 0], [s_, c_, 0], [0, 0, 1]])
        for l, m in cells.items():
            mm = shrink(smooth(m), 0.955)
            mm.points = (np.asarray(mm.points) @ Rz.T) * sc + np.array([x, 0, 0])
            add_cell(pl, mm, HYP if l in hyp else EPI)
    w = Writer(OUT + "gallery2.mp4")
    N = int(secs * FPS)
    for i in range(N):
        t = i / (N - 1)
        a = np.radians(-8 + 16 * t)
        d = 12.2
        pl.camera_position = [(d * np.sin(a), -d * np.cos(a), 0.18 * d), (0, 0, 0), (0, 0, 1)]
        pl.camera.view_angle = 30
        w.add(snap(pl))
    w.close(); pl.close()
    json.dump([[float(p[0]), os.path.basename(p[1][:-1])] for p in pick], open(OUT + "gallery2.json", "w"))
    print("done gallery2")


if __name__ == "__main__" and "gallery2" in sys.argv:
    gallery2()


def best_plane(cells, P, th_max=90, nth=31, nph=48):
    best = (1e18, None)
    for th in np.linspace(0, th_max, nth):
        for ph in np.linspace(0, 360, nph + 1)[:-1]:
            t, p = np.radians(th), np.radians(ph)
            n = np.array([np.sin(t) * np.cos(p), np.sin(t) * np.sin(p), np.cos(t)])
            ar, _ = section(cells, n, P)
            if ar > 0 and ar < best[0]:
                best = (ar, n)
    return best


def mother_demo(pair, name, shift=True, secs=16.0):
    cells, hyp = load_stage(16)
    R = radius_of(cells)
    lcol = lineage_colors(cells, hyp)
    a, b = pair
    moth = {a: cells[a], b: cells[b]}
    vols = [moth[l].volume for l in pair]
    C = np.average([np.asarray(moth[l].center_of_mass()) for l in pair], axis=0, weights=vols)
    A, B = moth[a], moth[b]
    d, _ = cKDTree(np.asarray(B.points)).query(np.asarray(A.points))
    mask = d < 1.2
    W = np.asarray(A.points)[mask]
    Pc = W.mean(0)
    n_obs = np.linalg.svd(W - Pc)[2][2]
    wall = A.extract_points(mask, adjacent_cells=False).extract_surface(algorithm="dataset_surface")
    _, nC = best_plane(moth, C)
    _, nP = best_plane(moth, Pc)
    u = -C / np.linalg.norm(C)  # toward embryo centre (embryo centred at origin)
    ang = lambda x, y: float(np.degrees(np.arccos(min(1, abs(np.dot(x, y))))))
    meta = {"pair": list(pair), "angle_obs_vs_minC": ang(n_obs, nC), "angle_obs_vs_minP": ang(n_obs, nP),
            "radial_disp_over_R": float(np.dot(Pc - C, u) / ((3 * sum(vols) / (4 * np.pi)) ** (1 / 3)))}
    print(name, meta)
    pl = new_plotter()
    for l, m in cells.items():
        if l not in pair:
            pl.add_mesh(shrink(m, 0.955), color=(0.80, 0.84, 0.92), opacity=0.10, smooth_shading=True)
    mact = [pl.add_mesh(shrink(moth[l], 0.985), color=lcol[l], opacity=0.45,
                        smooth_shading=True, specular=0.3, ambient=0.3) for l in pair]
    dot = pl.add_mesh(pv.Sphere(radius=0.03 * R, center=C), color="black", smooth_shading=True)
    ring = pl.add_mesh(pv.Sphere(radius=0.03 * R, center=Pc), color="white", smooth_shading=True)
    ring.SetVisibility(False)
    _, polysC = section(moth, nC, C)
    _, polysP = section(moth, nP, Pc)
    pinkC = [pl.add_mesh(pm, color=PINK, opacity=0.9, ambient=0.4) for pm in poly_mesh(polysC)]
    pinkP = [pl.add_mesh(pm, color=PINK, opacity=0.9, ambient=0.4) for pm in poly_mesh(polysP)]
    wact = pl.add_mesh(wall, color=(0.95, 0.96, 1.0), opacity=0.0, smooth_shading=True, ambient=0.3)
    for x in pinkC + pinkP:
        x.SetVisibility(False)
    # camera: look perpendicular to u and to the planes' common line
    vv = np.cross(u, n_obs)
    if np.linalg.norm(vv) < 0.1:
        vv = np.cross(u, [0, 0, 1])
    vv /= np.linalg.norm(vv)
    tgt = 0.6 * C
    N = int(secs * FPS)
    w = Writer(OUT + name + ".mp4")
    log = []
    for i in range(N):
        t = i / (N - 1)
        ph = "intro"
        if t > 0.18:
            for x in pinkC:
                x.SetVisibility(True)
            ph = "minC"
        if t > 0.40:
            wact.GetProperty().SetOpacity(0.95 * ease((t - 0.40) / 0.08))
            ph = "wall"
        if shift and t > 0.62:
            for x in pinkC:
                x.SetVisibility(False)
            ring.SetVisibility(True)
            for x in pinkP:
                x.SetVisibility(True)
            ph = "minP"
        log.append(ph)
        # camera orbit around vv
        k = np.radians(-25 + 40 * t)
        up = u if abs(np.dot(u, [0, 0, 1])) < 0.95 else np.array([0, 0, 1.0])
        side = np.cross(up, vv)
        dirv = np.cos(k) * vv + np.sin(k) * side
        dist = 3.1 * R
        pl.camera_position = [tuple(tgt + dirv * dist), tuple(tgt), tuple(-u)]
        pl.camera.view_angle = 30
        w.add(snap(pl))
    w.close(); pl.close()
    meta["phases"] = log
    json.dump(meta, open(OUT + name + ".json", "w"))
    print("done", name)


if __name__ == "__main__" and "mothers" in sys.argv:
    mother_demo((193, 196), "mother_pointed", shift=False, secs=12.0)
    mother_demo((200, 201), "mother_flat", shift=False, secs=11.0)
