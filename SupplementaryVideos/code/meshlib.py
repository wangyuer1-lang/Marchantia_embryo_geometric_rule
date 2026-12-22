import os, glob, re
import numpy as np
import pyvista as pv
import av
from scipy.spatial import cKDTree

pv.OFF_SCREEN = True
ROOT = "<local>/marchantia _WANG/"
AXC = ROOT + "label_tif/mesh_registered_all_samples_axis_corrected/"

# paper palette
EPI = np.array([224, 160, 32]) / 255     # epibasal orange
HYP = np.array([31, 111, 168]) / 255     # hypobasal blue
ARA = np.array([0, 158, 115]) / 255
PINK = np.array([200, 103, 154]) / 255
BG_TOP = "#0b1020"
BG_BOT = "#1a2238"


def split_cells(mesh):
    L = np.asarray(mesh.point_data["Label"]) if "Label" in mesh.point_data else None
    cells = {}
    if L is not None and len(L) == mesh.n_points:
        for l in np.unique(L):
            sub = mesh.extract_points(L == l, adjacent_cells=False)
            cells[int(l)] = sub.extract_surface(algorithm="dataset_surface").clean()
    else:
        C = np.asarray(mesh.cell_data["Label"])
        for l in np.unique(C):
            sub = mesh.extract_cells(C == l)
            cells[int(l)] = sub.extract_surface(algorithm="dataset_surface").clean()
    return cells


def pca_frame(points):
    c = points.mean(0)
    u, s, vt = np.linalg.svd(points - c, full_matrices=False)
    return c, vt


def cap_radius(points, axis, c, frac=0.1):
    t = (points - c) @ axis
    L = t.max() - t.min()
    out = []
    for end, sel in (("top", t > t.max() - frac * L), ("bot", t < t.min() + frac * L)):
        q = points[sel] - c
        r = np.linalg.norm(q - np.outer(q @ axis, axis), axis=1)
        out.append(r.mean())
    return out  # [top, bottom]


def orient_embryo(cells, halves=None, axis=None):
    """Center at embryo centroid, long axis -> +Z with hypobasal (blunt end) up.
    halves: (setA, setB) label sets from the first division; returns hyp set."""
    P = np.vstack([np.asarray(m.points) for m in cells.values()])
    c, vt = pca_frame(P)
    ax = vt[0] if axis is None else np.asarray(axis, float)
    if axis is not None:
        o = vt[0] if abs(vt[0] @ ax) < 0.9 else vt[1]
        vt = np.vstack([ax, o - (o @ ax) * ax, np.cross(ax, o)])
    top, bot = cap_radius(P, ax, c)
    if bot > top:
        ax = -ax  # blunt (hypobasal) end along +ax
    # rotation: ax -> z
    z = ax / np.linalg.norm(ax)
    x = vt[1] - (vt[1] @ z) * z
    x /= np.linalg.norm(x)
    y = np.cross(z, x)
    R = np.vstack([x, y, z])
    out = {}
    for l, m in cells.items():
        mm = m.copy()
        mm.points = (np.asarray(m.points) - c) @ R.T
        out[l] = mm
    hyp = None
    if halves is not None:
        A, B = halves
        za = np.mean([out[l].center[2] for l in A])
        zb = np.mean([out[l].center[2] for l in B])
        hyp = set(A) if za > zb else set(B)
    return out, hyp


def lineage_halves(sample_dir, n):
    files = glob.glob(os.path.join(sample_dir, "corrected_lineage_meshes", "*__mgx*.vtu"))
    groups = [os.path.basename(f).split("__")[0] for f in files]
    half = [g for g in groups if len(g) == n // 2 and g.isdigit()]
    for a in half:
        for b in half:
            if a < b and set(a) | set(b) == set("".join(sorted(set(a + b)))) and not set(a) & set(b):
                return tuple(int(ch) for ch in a), tuple(int(ch) for ch in b)
    return None


def shrink(m, f=0.965):
    mm = m.copy()
    c = np.asarray(m.points).mean(0)
    mm.points = c + (np.asarray(m.points) - c) * f
    return mm


def shade(base, i, n):
    k = 0.78 + 0.32 * (i / max(1, n - 1))
    return np.clip(base * k, 0, 1)


def new_plotter(w=1920, h=1080):
    pl = pv.Plotter(off_screen=True, window_size=(w, h), lighting="none")
    pl.set_background(BG_BOT, top=BG_TOP)
    key = pv.Light(position=(1, -1.5, 2.0), focal_point=(0, 0, 0), intensity=1.25, light_type="scene light")
    fill = pv.Light(position=(-2, 1, 0.5), focal_point=(0, 0, 0), intensity=0.55, light_type="scene light")
    rim = pv.Light(position=(0, 2.5, -1.5), focal_point=(0, 0, 0), intensity=0.55, light_type="scene light")
    for L in (key, fill, rim):
        pl.add_light(L)
    pl.enable_anti_aliasing("ssaa")
    return pl


def add_cell(pl, m, color, opacity=1.0, smooth=True):
    return pl.add_mesh(m, color=color, smooth_shading=smooth, specular=0.35, specular_power=25,
                       ambient=0.28, diffuse=0.9, opacity=opacity)


class Writer:
    def __init__(self, path, fps=30, w=1920, h=1080):
        self.c = av.open(path, "w")
        self.s = self.c.add_stream("libx264", rate=fps)
        self.s.width, self.s.height = w, h
        self.s.pix_fmt = "yuv420p"
        self.s.options = {"crf": "16", "preset": "medium"}

    def add(self, img):
        fr = av.VideoFrame.from_ndarray(np.ascontiguousarray(img[:, :, :3]), format="rgb24")
        for p in self.s.encode(fr):
            self.c.mux(p)

    def close(self):
        for p in self.s.encode():
            self.c.mux(p)
        self.c.close()


def ease(t):
    return 0.5 - 0.5 * np.cos(np.pi * np.clip(t, 0, 1))


def radius_of(cells):
    P = np.vstack([np.asarray(m.points) for m in cells.values()])
    return np.linalg.norm(P, axis=1).max()


def set_view(pl, R, az_deg, el_deg=12, dist=3.4, zshift=0.0):
    a, e = np.radians(az_deg), np.radians(el_deg)
    d = dist * R
    pos = (d * np.cos(e) * np.sin(a), -d * np.cos(e) * np.cos(a), d * np.sin(e) + zshift * R)
    pl.camera_position = [pos, (0, 0, zshift * R), (0, 0, 1)]
    pl.camera.view_angle = 30


def snap(pl):
    pl.render()
    return pl.screenshot(return_img=True)
