"""Supplementary movies for NP: no on-screen text, orthographic camera (true scale),
black background, tight crop, 10 um scale bar (bar only; length goes in the legend)."""
import sys, os, json, glob
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import numpy as np, av, pyvista as pv
from PIL import Image, ImageDraw
import meshlib
import render_clips as rc

OUT = sys.argv[1]
os.makedirs(OUT, exist_ok=True)
BAR_UM = 10.0
TAN15 = np.tan(np.radians(15))
STATE = {"scale": None, "zoom": 1.0}


def new_plotter(w=1920, h=1080):
    pl = pv.Plotter(off_screen=True, window_size=(w, h), lighting="none")
    pl.set_background("black")
    for L in (pv.Light(position=(1, -1.5, 2.0), focal_point=(0, 0, 0), intensity=1.25, light_type="scene light"),
              pv.Light(position=(-2, 1, 0.5), focal_point=(0, 0, 0), intensity=0.55, light_type="scene light"),
              pv.Light(position=(0, 2.5, -1.5), focal_point=(0, 0, 0), intensity=0.55, light_type="scene light")):
        pl.add_light(L)
    pl.enable_anti_aliasing("ssaa")
    pl.enable_parallel_projection()
    return pl


def snap(pl):
    cam = pl.camera
    d = np.linalg.norm(np.array(cam.position) - np.array(cam.focal_point))
    cam.parallel_scale = d * TAN15 * STATE["zoom"]          # same framing as the old 30 deg perspective view
    s = cam.parallel_scale
    if STATE["scale"] is None:
        STATE["scale"] = s
    assert abs(s - STATE["scale"]) < 1e-6 * s, "zoom changed during clip"
    pl.render()
    return pl.screenshot(return_img=True)


class Collector:
    """Collect frames, then crop to the union of non-black pixels, add a scale bar, encode."""
    def __init__(self, path, fps=30, **k):
        self.path = path
        self.frames = []
        self.fps = fps
        STATE["scale"] = None

    def add(self, img):
        self.frames.append(np.ascontiguousarray(img[:, :, :3]))

    def close(self):
        H, W = self.frames[0].shape[:2]
        m = np.zeros((H, W), bool)
        for f in self.frames:
            m |= f.max(2) > 10
        ys, xs = np.where(m)
        pad = 40
        if ys.min() < 3 or ys.max() > H - 4 or xs.min() < 3 or xs.max() > W - 4:
            print("WARNING: object touches the frame edge", self.path)
        y0, y1 = max(0, ys.min() - pad), min(H, ys.max() + pad + 60)   # extra room below for the bar
        x0, x1 = max(0, xs.min() - pad), min(W, xs.max() + pad)
        if (y1 - y0) % 2: y1 -= 1
        if (x1 - x0) % 2: x1 -= 1
        px_per_um = H / (2 * STATE["scale"])
        bar = BAR_UM * px_per_um
        c = av.open(self.path, "w")
        s = c.add_stream("libx264", rate=self.fps)
        s.width, s.height = x1 - x0, y1 - y0
        s.pix_fmt = "yuv420p"
        s.options = {"crf": "16", "preset": "medium"}
        for f in self.frames:
            im = Image.fromarray(f[y0:y1, x0:x1])
            dr = ImageDraw.Draw(im)
            bx1 = im.width - 30
            by1 = im.height - 30
            dr.rectangle([bx1 - bar, by1 - 8, bx1, by1], fill="white")
            for p in s.encode(av.VideoFrame.from_image(im)):
                c.mux(p)
        for p in s.encode():
            c.mux(p)
        c.close()
        meta = {"crop": [int(x0), int(y0), int(x1), int(y1)], "px_per_um": px_per_um,
                "scale_bar_um": BAR_UM, "scale_bar_px": bar, "frames": len(self.frames)}
        json.dump(meta, open(self.path[:-4] + "_meta.json", "w"), indent=1)
        print("wrote", self.path, meta)


def zoom_like_first_version(spdir, pair, ref=2.0):
    """First-version framing: visible half-height = 3.1 R_embryo tan15, about 2.0 x mother-cell radius
    for f15 193/196. Return the zoom that gives the same mother-cell size on screen."""
    rc.S16 = spdir
    cells, _ = rc.load_stage(16)
    R = rc.radius_of(cells)
    Rm = (3 * sum(cells[l].volume for l in pair) / (4 * np.pi)) ** (1 / 3)
    z = ref * Rm / (3.1 * R * TAN15)
    print("zoom", os.path.basename(spdir[:-1]), pair, round(z, 3), "R", round(R, 1), "Rm", round(Rm, 1), "ratio_at_zoom1", round(3.1 * R * TAN15 / Rm, 2))
    return z


_lc = rc.lineage_colors
def blue_colors(cells, hyp):
    """Mother cells in the first-version blue, whatever their lineage."""
    return _lc(cells, set(cells))
rc.new_plotter = new_plotter
rc.snap = snap
rc.Writer = Collector
rc.OUT = OUT + "/"


def gallery2_true(secs=8.0, k=6):
    """Same six 2-cell embryos as the talk, but at true relative size (no per-embryo normalisation)."""
    items = []
    for d in sorted(glob.glob(rc.AXC + "2 cell_*/")):
        cells = rc.split_cells(pv.read(glob.glob(d + "*axis_corrected.vtu")[0]))
        if len(cells) != 2:
            continue
        labs = sorted(cells)
        cells, hyp = rc.orient_embryo(cells, ((labs[0],), (labs[1],)), axis=(0, 1, 0))
        items.append((rc.wall_tilt(cells, (labs[0],), (labs[1],)), d, cells, hyp))
    items.sort(key=lambda x: x[0])
    pick = [items[int(round(i * (len(items) - 1) / (k - 1)))] for i in range(k)]
    # registered meshes are in a standardised, enlarged space; rescale each to um using the
    # raw MorphoGraphX mesh of the same embryo (PM segmentation/2 cell, in um): f = (V_um / V_reg)^(1/3)
    SCALES = []
    for j, (tl, d, cells, hyp) in enumerate(pick):
        name = os.path.basename(d[:-1])
        raw = rc.split_cells(pv.read(rc.ROOT + "PM segmentation/2 cell/" + name + ".vtu"))
        v_um = sum(m.volume for m in raw.values()); v_reg = sum(m.volume for m in cells.values())
        f = (v_um / v_reg) ** (1 / 3)
        SCALES.append((name, round(f, 4), round(v_um), len(raw)))
        for m in cells.values():
            m.points = np.asarray(m.points) * f
    print("um scale factors", SCALES)
    RM = max(rc.radius_of(p[2]) for p in pick)
    pl = new_plotter()
    xs = (np.arange(k) - (k - 1) / 2) * 1.8 * RM
    for x, (tl, d, cells, hyp) in zip(xs, pick):
        labs = sorted(cells)
        PA = np.asarray(cells[labs[0]].points); PB = np.asarray(cells[labs[1]].points)
        dd, _ = rc.cKDTree(PB).query(PA); W = PA[dd < 1.5]
        nrm = np.linalg.svd(W - W.mean(0))[2][2]
        phi = np.arctan2(nrm[1], nrm[0])
        c_, s_ = np.cos(-phi), np.sin(-phi)
        Rz = np.array([[c_, -s_, 0], [s_, c_, 0], [0, 0, 1]])
        for l, m in cells.items():
            mm = rc.shrink(rc.smooth(m), 0.955)
            mm.points = (np.asarray(mm.points) @ Rz.T) + np.array([x, 0, 0])
            rc.add_cell(pl, mm, meshlib.HYP if l in hyp else meshlib.EPI)
    w = Collector(OUT + "/gallery2.mp4")
    N = int(secs * 30)
    for i in range(N):
        t = i / (N - 1)
        a = np.radians(-8 + 16 * t)
        dist = 12.2 * RM
        pl.camera_position = [(dist * np.sin(a), -dist * np.cos(a), 0.18 * dist), (0, 0, 0), (0, 0, 1)]
        w.add(snap(pl))
    w.close(); pl.close()
    json.dump({"picks": [[float(p[0]), os.path.basename(p[1][:-1])] for p in pick], "um_scale": SCALES}, open(OUT + "/gallery2.json", "w"))


PAPER = (meshlib.HYP.copy(), meshlib.EPI.copy())
# Videos S1-S3 use the paper hues at lower saturation; Videos S4-S5 keep the paper blue.
MUTED = (np.array([62, 104, 138]) / 255, np.array([206, 158, 82]) / 255)


def set_palette(p):
    meshlib.HYP = rc.HYP = p[0]
    meshlib.EPI = rc.EPI = p[1]


if __name__ == "__main__":
    jobs = sys.argv[2:]
    set_palette(MUTED)
    if "gallery2" in jobs:
        gallery2_true()
    if "inner16" in jobs:
        rc.inner16(rc.S16, "inner16")
    if "inner16none" in jobs:
        rc.inner16(rc.S16_NONE, "inner16none", az0=5)
    set_palette(PAPER)
    S35 = rc.ROOT + "PM segmentation/16 cell_250711_3-5_A1/"
    if "pointed" in jobs:   # inward depth 2.17 (Fig. 5e), inner cell formed
        STATE["zoom"] = zoom_like_first_version(S35, (8, 3)); rc.S16 = S35; rc.lineage_colors = blue_colors   # original talk framing
        rc.mother_demo((8, 3), "mother_pointed", shift=False, secs=12.0)
    if "flat" in jobs:      # f17 31/33: inward depth 1.07, no inner cell
        F17 = rc.ROOT + "PM segmentation/16 cell_251203_f17_A1/"
        STATE["zoom"] = zoom_like_first_version(F17, (31, 33), ref=1.68); rc.S16 = F17; rc.lineage_colors = blue_colors
        rc.mother_demo((31, 33), "mother_flat", shift=False, secs=11.0)   # depth 1.07, planar wall


def mother_only(spdir, pair, name, secs=12.0, color=None):
    """Mother cell only (no rest of embryo). Embryo interior points down; the camera turns
    around the radial axis. Sequence: mother cell + centroid -> minimum-area plane through the
    centroid (pink) -> observed new wall (white)."""
    rc.S16 = spdir
    cells, hyp = rc.load_stage(16)
    lcol = rc.lineage_colors(cells, hyp)
    a, b = pair
    moth = {a: cells[a], b: cells[b]}
    vols = [moth[l].volume for l in pair]
    C = np.average([np.asarray(moth[l].center_of_mass()) for l in pair], axis=0, weights=vols)
    A, B = moth[a], moth[b]
    d, _ = rc.cKDTree(np.asarray(B.points)).query(np.asarray(A.points))
    mask = d < 1.2
    W = np.asarray(A.points)[mask]
    Pc = W.mean(0)
    n_obs = np.linalg.svd(W - Pc)[2][2]
    wall = A.extract_points(mask, adjacent_cells=False).extract_surface(algorithm="dataset_surface")
    _, nC = rc.best_plane(moth, C)
    u = -C / np.linalg.norm(C)                     # toward the embryo centre
    Rm = (3 * sum(vols) / (4 * np.pi)) ** (1 / 3)
    ang = float(np.degrees(np.arccos(min(1, abs(np.dot(n_obs, nC))))))
    meta = {"specimen": os.path.basename(spdir[:-1]), "pair": list(pair), "angle_obs_vs_minC": ang,
            "radial_disp_over_R": float(np.dot(Pc - C, u) / Rm)}
    print(name, meta)
    pl = new_plotter()
    col = color if color is not None else lcol[a]
    for l in pair:
        pl.add_mesh(rc.shrink(moth[l], 0.985), color=col, opacity=0.50, smooth_shading=True,
                    specular=0.3, ambient=0.55, diffuse=0.9)
    pl.add_mesh(pv.Sphere(radius=0.06 * Rm, center=C), color="black", smooth_shading=True)
    _, polysC = rc.section(moth, nC, C)
    pink = [pl.add_mesh(pm, color=meshlib.PINK, opacity=0.9, ambient=0.4) for pm in rc.poly_mesh(polysC)]
    for x in pink:
        x.SetVisibility(False)
    wact = pl.add_mesh(wall, color=(0.95, 0.96, 1.0), opacity=0.0, smooth_shading=True, ambient=0.3)
    # frame: z' = -u (outside up, embryo interior down)
    zt = -u
    ref = np.array([0, 0, 1.0]) if abs(zt[2]) < 0.9 else np.array([1.0, 0, 0])
    xt = np.cross(ref, zt); xt /= np.linalg.norm(xt)
    yt = np.cross(zt, xt)
    STATE["zoom"] = 1.0
    N = int(secs * 30)
    w = Collector(OUT + "/" + name + ".mp4")
    dist = 1.75 * Rm / TAN15                       # parallel_scale = 1.75 Rm
    el = np.radians(12)
    for i in range(N):
        t = i / (N - 1)
        if t > 0.18:
            for x in pink:
                x.SetVisibility(True)
        if t > 0.42:
            wact.GetProperty().SetOpacity(0.95 * rc.ease((t - 0.42) / 0.08))
        az = np.radians(-60 + 180 * t)
        dirv = np.cos(el) * (np.cos(az) * xt + np.sin(az) * yt) + np.sin(el) * zt
        pl.camera_position = [tuple(C + dirv * dist), tuple(C), tuple(zt)]
        w.add(snap(pl))
    w.close(); pl.close()
    json.dump(meta, open(OUT + "/" + name + ".json", "w"), indent=1)


if __name__ == "__main__" and "mothers_only" in sys.argv:
    P = rc.ROOT + "PM segmentation/"
    mother_only(P + "16 cell_250711_3-5_A1/", (8, 3), "mother_pointed_only", secs=12.0)
    mother_only(P + "16 cell_251203_f17_A1/", (31, 33), "mother_flat_only", secs=12.0)
