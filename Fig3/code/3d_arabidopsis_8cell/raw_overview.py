"""Locate each apical crop inside its raw LSM stack (template matching of max projections) and save an overview:
raw XY / XZ max projections with the crop box, and the crop's label map. Read-only on all source files."""
import os, glob, json
import numpy as np, tifffile
from skimage.feature import match_template
import matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt

SPEC = r"<local>/01_specimens"
OUT = os.path.dirname(os.path.abspath(__file__))
NAMES = ["Col0_598", "Col0_609", "Col0_656", "Col_005", "Col_008", "Col_014", "Col_122", "Col_144"]
res = {}
for nm in NAMES:
    d = os.path.join(SPEC, "At_Embryo_8cell_" + nm)
    raw_f = glob.glob(os.path.join(d, "raw", "imaging", "*.lsm"))[0]
    crop_f = glob.glob(os.path.join(d, "raw", "imaging", "*crop*.tif"))[0]
    lab_f = glob.glob(os.path.join(d, "processed", "labels", "*_labels.tif"))[0]
    raw = np.asarray(tifffile.imread(raw_f)); crop = np.asarray(tifffile.imread(crop_f)); lab = np.asarray(tifffile.imread(lab_f))
    raw = np.squeeze(raw); crop = np.squeeze(crop)
    if raw.ndim == 4:                                    # (Z, C, Y, X) or (C, Z, Y, X): keep the brightest channel
        ax = 1 if raw.shape[1] < raw.shape[0] else 0
        raw = raw.max(axis=ax) if raw.shape[ax] <= 4 else raw
    if crop.ndim == 4:
        crop = crop.max(axis=1)
    rxy, cxy = raw.max(0).astype(float), crop.max(0).astype(float)
    mt = match_template(rxy, cxy); y0, x0 = np.unravel_index(np.argmax(mt), mt.shape)
    rxz, cxz = raw[:, y0:y0 + crop.shape[1], :].max(1).astype(float), crop.max(1).astype(float)
    if cxz.shape[0] <= rxz.shape[0]:
        mz = match_template(rxz, cxz); z0, x0b = np.unravel_index(np.argmax(mz), mz.shape)
    else:
        z0, x0b = 0, x0
    res[nm] = dict(raw_shape=list(raw.shape), crop_shape=list(crop.shape), lab_shape=list(lab.shape),
                   y0=int(y0), x0=int(x0), z0=int(z0), x0_from_xz=int(x0b), match=float(mt.max()))
    zc = int(np.mean(np.nonzero(lab)[0])); m = crop.shape[1]
    ya, yb = max(0, y0 - m), min(raw.shape[1], y0 + 2 * m); xa, xb = max(0, x0 - m), min(raw.shape[2], x0 + 2 * m)
    sl = raw[max(0, zc - 2):zc + 3].max(0)[ya:yb, xa:xb]
    f2, a2 = plt.subplots(1, 2, figsize=(11, 5.5))
    a2[0].imshow(sl, cmap="gray"); a2[0].add_patch(plt.Rectangle((x0 - xa, y0 - ya), crop.shape[2], crop.shape[1], fill=False, ec="r"))
    a2[0].set_title(f"{nm} raw slice z={zc} (5-slice max), crop box red; x right, y down")
    lz = lab[zc]; a2[1].imshow(np.ma.masked_equal(lz, 0), cmap="tab10", vmin=0.5, vmax=10.5)
    for i in range(1, 9):
        yy, xx = np.nonzero(lz == i)
        if len(yy): a2[1].text(xx.mean(), yy.mean(), str(i), color="k", ha="center", va="center", fontsize=12, weight="bold")
    a2[1].set_xlim(0, crop.shape[2]); a2[1].set_ylim(crop.shape[1], 0); a2[1].set_title(f"labels at z={zc} (crop frame)")
    for a in a2: a.set_xticks([]); a.set_yticks([])
    f2.tight_layout(); f2.savefig(os.path.join(OUT, f"zoom_{nm}.png"), dpi=80); plt.close(f2)
    res[nm]["zc"] = zc
    fig, axs = plt.subplots(1, 3, figsize=(15, 5))
    axs[0].imshow(rxy, cmap="gray"); axs[0].add_patch(plt.Rectangle((x0, y0), crop.shape[2], crop.shape[1], fill=False, ec="r"))
    axs[0].set_title(f"{nm} raw XY max (crop box red), match {mt.max():.2f}")
    axs[1].imshow(raw.max(1), cmap="gray", aspect="auto"); axs[1].add_patch(plt.Rectangle((x0, z0), crop.shape[2], crop.shape[0], fill=False, ec="r"))
    axs[1].set_title("raw XZ max")
    lm = lab.max(0); axs[2].imshow(np.ma.masked_equal(lm, 0), cmap="tab10", vmin=0.5, vmax=10.5); axs[2].set_title("labels XY max")
    for i in range(1, 9):
        yy, xx = np.nonzero(lm == i)
        if len(yy): axs[2].text(xx.mean(), yy.mean(), str(i), color="k", ha="center", va="center", fontsize=11, weight="bold")
    for a in axs: a.set_xticks([]); a.set_yticks([])
    fig.tight_layout(); fig.savefig(os.path.join(OUT, f"raw_{nm}.png"), dpi=70); plt.close(fig)
    print(nm, res[nm])
json.dump(res, open(os.path.join(OUT, "crop_offsets.json"), "w"), indent=1)
