"""Jointly rotate each cavity/embryo pair, then export projections for R.

Y' is the cavity PC1; X' is the perpendicular component of embryo PC1.
Both objects use ONE rigid transform about the cavity centroid. Their projected
PC1 angle therefore equals the unsigned 3D angle. PC1 sign is deterministic but
does not identify biological apical/basal polarity. Input labels are never edited.
"""
import argparse
import csv
import hashlib
import json
from pathlib import Path

import numpy as np
import tifffile
from PIL import Image
from scipy.ndimage import affine_transform

SAMPLES = ["15", "05", "17", "11"]
PIXEL_UM = 0.2847  # output raster spacing only; PCA uses TIFF physical calibration
CAVITY_RGB = (0x00, 0xB0, 0x50)
EMBRYO_RGB = (0xFA, 0xED, 0x00)
BG = (242, 242, 242)


def read_mask(path, z_override=None, legacy=False):
    with tifffile.TiffFile(path) as tif:
        mask = tif.asarray() != 0
        meta = tif.imagej_metadata or {}
        page = tif.pages[0]
        def pixel_size(tag):
            num, den = page.tags[tag].value
            return den / num
        if legacy:
            spacing = np.repeat(PIXEL_UM, 3)
            source = "Legacy isotropic voxel assumption; not confirmed physical calibration"
        else:
            if meta.get("unit") not in ("micron", "um", "µm", "micrometer"):
                raise ValueError(f"Unknown spatial unit in {path}: {meta.get('unit')}")
            z = z_override if z_override is not None else meta.get("spacing")
            if z is None:
                raise ValueError(f"Missing Z spacing in {path}; supply a confirmed --embryo-z-um SAMPLE=VALUE, or explicitly select --legacy-spacing for a display-only legacy comparison.")
            spacing = np.array([pixel_size("XResolution"), pixel_size("YResolution"), float(z)])
            source = "TIFF calibration" if z_override is None else "TIFF XY; explicitly supplied Z spacing"
    if mask.ndim != 3 or not mask.any() or not np.all(np.isfinite(spacing)) or np.any(spacing <= 0):
        raise ValueError(f"Invalid 3D label/calibration: {path}")
    # Same input image origin as the original overlay script. No per-object recentering.
    if any(float(meta.get(k, 0)) != 0 for k in ("xorigin", "yorigin", "zorigin")):
        raise ValueError(f"Nonzero ImageJ origin needs explicit registration handling: {path}")
    return mask, spacing, source


def pca_axis(mask_zyx, spacing_xyz):
    z, y, x = np.where(mask_zyx)
    pts = (np.column_stack([x, y, z]).astype(float) + 0.5) * spacing_xyz
    centroid = pts.mean(axis=0)
    cov = np.cov((pts - centroid).T)
    eigvals, eigvecs = np.linalg.eigh(cov)
    pc1 = eigvecs[:, np.argmax(eigvals)]
    if pc1[np.argmax(np.abs(pc1))] < 0:
        pc1 = -pc1
    t = (pts - centroid) @ pc1
    endpoints = centroid + np.array([t.min(), t.max()])[:, None] * pc1
    return pts, centroid, pc1, endpoints


def unsigned_angle(a, b):
    return float(np.degrees(np.arccos(np.clip(abs(np.dot(a, b)) / (np.linalg.norm(a) * np.linalg.norm(b)), 0, 1))))


def common_basis(cavity_axis, embryo_axis):
    y = cavity_axis / np.linalg.norm(cavity_axis)
    e = embryo_axis if np.dot(embryo_axis, y) >= 0 else -embryo_axis
    x = e - np.dot(e, y) * y
    if np.linalg.norm(x) < 1e-8:
        reference = np.eye(3)[np.argmin(np.abs(y))]
        x = reference - np.dot(reference, y) * y
    x /= np.linalg.norm(x)
    z = np.cross(x, y)
    basis = np.vstack([x, y, z])
    assert np.allclose(basis @ basis.T, np.eye(3), atol=1e-10)
    assert np.isclose(np.linalg.det(basis), 1, atol=1e-10)
    return basis


def rotated_projection(mask, spacing, center, basis, lower, shape_zyx):
    # scipy maps output ZYX indices back to input ZYX indices. All voxel centers
    # and anisotropic source spacing are accounted for before nearest-neighbor sampling.
    reverse = np.eye(3)[::-1]
    inverse = np.diag(1 / spacing) @ basis.T
    matrix = reverse @ inverse @ (PIXEL_UM * np.eye(3)) @ reverse
    offset = reverse @ (inverse @ (lower + PIXEL_UM / 2) + center / spacing - 0.5)
    rotated = affine_transform(mask.astype(np.uint8), matrix, offset=offset,
                               output_shape=shape_zyx, order=0, mode="constant",
                               cval=0, prefilter=False)
    return np.flipud(rotated.max(axis=0) > 0)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    here = Path(__file__).resolve().parent
    parser.add_argument("--data-dir", type=Path, default=here / "data")
    parser.add_argument("--out-dir", type=Path, default=here / "data_for_R")
    parser.add_argument("--samples", nargs="+", default=SAMPLES)
    parser.add_argument("--calibration-file", type=Path, default=here / "calibration_overrides.json")
    parser.add_argument("--embryo-z-um", action="append", default=[], metavar="SAMPLE=VALUE")
    parser.add_argument("--legacy-spacing", action="store_true")
    args = parser.parse_args()
    overrides = {s: float(z) for s, z in (v.split("=", 1) for v in args.embryo_z_um)}
    known = json.loads(args.calibration_file.read_text(encoding='utf8')) if args.calibration_file.exists() else {}
    records = []
    for sample in args.samples:
        folder = args.data_dir / f"260206_4cell_{sample}_AX"
        embryo_path = folder / "embryo_label.tif"
        override_source = None
        if sample not in overrides and sample in known and not args.legacy_spacing:
            calibration = known[sample]
            # Apply recovered calibration only to the exact label file that was checked.
            with embryo_path.open('rb') as f:
                digest = hashlib.file_digest(f, 'sha256').hexdigest()
            if digest != calibration['embryo_label_sha256']:
                raise ValueError(f"Calibration record for {sample} does not match this label file; recheck Z spacing.")
            overrides[sample] = float(calibration['embryo_z_um'])
            override_source = calibration['source']
        cav, cs, csource = read_mask(folder / "cavity_label.tif", legacy=args.legacy_spacing)
        emb, es, esource = read_mask(embryo_path, overrides.get(sample), args.legacy_spacing)
        if override_source:
            esource = "TIFF XY; Z recovered from raw acquisition: " + override_source
        cp, cc, ca, ce = pca_axis(cav, cs)
        ep, ec, ea, ee = pca_axis(emb, es)
        basis = common_basis(ca, ea)
        cr = (cp - cc) @ basis.T
        er = (ep - cc) @ basis.T
        low = np.minimum(cr.min(axis=0), er.min(axis=0))
        high = np.maximum(cr.max(axis=0), er.max(axis=0))
        # Include the rotated source voxel extents, not just their centers.
        extent = np.maximum(np.abs(basis) @ cs, np.abs(basis) @ es) / 2 + PIXEL_UM
        records.append(dict(sample=sample, cavity=cav, embryo=emb, cs=cs, es=es,
                            center=cc, basis=basis, low=low-extent, high=high+extent,
                            ce=(ce-cc) @ basis.T, ee=(ee-cc) @ basis.T,
                            angle=unsigned_angle(ca, ea),
                            csource=csource, esource=esource))
        print(f"Read {sample}: 3D angle {records[-1]['angle']:.4f} degrees", flush=True)
        del cp, ep, cr, er

    # One physical canvas and one origin (cavity centroid) for every panel.
    xy_low = np.floor((np.min([r['low'][:2] for r in records], axis=0) - 3) / 10) * 10
    xy_high = np.ceil((np.max([r['high'][:2] for r in records], axis=0) + 3) / 10) * 10
    xy_shape = np.ceil((xy_high - xy_low) / PIXEL_UM).astype(int)
    xy_high = xy_low + xy_shape * PIXEL_UM
    rows, transforms = [], []
    args.out_dir.mkdir(parents=True, exist_ok=True)
    for rec in records:
        lower = np.r_[xy_low, np.floor(rec['low'][2] / PIXEL_UM) * PIXEL_UM]
        shape = tuple(np.r_[xy_shape, int(np.ceil((rec['high'][2] - lower[2]) / PIXEL_UM))][::-1])
        cm = rotated_projection(rec['cavity'], rec['cs'], rec['center'], rec['basis'], lower, shape)
        em = rotated_projection(rec['embryo'], rec['es'], rec['center'], rec['basis'], lower, shape)
        assert cm.any() and em.any()
        img = np.full((*cm.shape, 3), BG, dtype=np.uint8)
        img[cm], img[em] = CAVITY_RGB, EMBRYO_RGB
        Image.fromarray(img).save(args.out_dir / f"mip_{rec['sample']}.png")
        c, e = rec['ce'], rec['ee']
        projected = unsigned_angle(c[1, :2] - c[0, :2], e[1, :2] - e[0, :2])
        assert abs(projected - rec['angle']) < 1e-6
        assert abs(c[1, 0] - c[0, 0]) < 1e-7
        rows.append(dict(sample=rec['sample'], cav_x0_um=c[0, 0], cav_y0_um=c[0, 1],
                         cav_x1_um=c[1, 0], cav_y1_um=c[1, 1],
                         emb_x0_um=e[0, 0], emb_y0_um=e[0, 1],
                         emb_x1_um=e[1, 0], emb_y1_um=e[1, 1],
                         x_min_um=xy_low[0], x_max_um=xy_high[0],
                         y_min_um=xy_low[1], y_max_um=xy_high[1],
                         img_w_px=cm.shape[1], img_h_px=cm.shape[0], pixel_um=PIXEL_UM,
                         angle_3d_deg=rec['angle'], angle_projected_deg=projected,
                         embryo_z_um=rec['es'][2], cavity_z_um=rec['cs'][2],
                         calibration_mode='legacy_assumption' if args.legacy_spacing else 'physical',
                         coordinate_system='cavity_centroid_xy_prime'))
        transforms.append(dict(sample=rec['sample'], input_center_xyz_um=rec['center'].tolist(),
                               rotation_rows_xyz_to_xprime_yprime_zprime=rec['basis'].tolist(),
                               cavity_spacing_xyz_um=rec['cs'].tolist(), embryo_spacing_xyz_um=rec['es'].tolist(),
                               cavity_calibration=rec['csource'], embryo_calibration=rec['esource']))
        print(f"Projected {rec['sample']}: {projected:.4f} degrees (matches 3D)", flush=True)
    with (args.out_dir / 'axis_endpoints.csv').open('w', newline='', encoding='utf8') as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    (args.out_dir / 'alignment_transforms.json').write_text(json.dumps(transforms, indent=2), encoding='utf8')
    print(f"Saved {len(rows)} jointly aligned pairs to {args.out_dir}")


if __name__ == '__main__':
    main()
