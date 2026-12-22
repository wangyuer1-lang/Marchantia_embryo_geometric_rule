"""
Compute cavity-embryo PCA axis angle for ALL available samples.
Searches wild type segmentation folder for cavity.tif + embryo/label.tif pairs.
"""
import numpy as np
import tifffile
from pathlib import Path
import csv, sys

def pca_pc1(mask_zyx):
    """Return PC1 direction vector from 3D binary mask."""
    z, y, x = np.where(mask_zyx)
    pts = np.c_[x.astype(float), y.astype(float), z.astype(float)]
    centroid = pts.mean(axis=0)
    cov = np.cov((pts - centroid).T)
    eigvals, eigvecs = np.linalg.eigh(cov)
    pc1 = eigvecs[:, np.argmax(eigvals)]
    return centroid, pc1, len(pts)

def unsigned_angle_deg(v1, v2):
    """Unsigned angle between two vectors in degrees."""
    cos_a = np.clip(np.dot(v1, v2) / (np.linalg.norm(v1) * np.linalg.norm(v2)), -1, 1)
    return np.degrees(np.arccos(abs(cos_a)))

# ---- define all sample paths ----
wt_dir = Path(r"<local>/wild type segmentation")

samples = []

# 260206_4cell series
for s in ["02", "04", "05", "06", "11", "15", "16", "17", "18", "19"]:
    d = wt_dir / f"260206_4cell_{s}_AX"
    # find embryo file (various naming)
    emb_candidates = ["embryo.tif", "emrbyo.tif", "embyro.tif",
                       "embryo_label.tif", "embryo_Label.tif", "label.tif"]
    # find cavity file
    cav_candidates = [f"260206_4cell_{s}_AX_cavity.tif", "cavity.tif"]
    for ec in emb_candidates:
        if (d / ec).exists():
            emb_file = ec
            break
    else:
        continue
    for cc in cav_candidates:
        if (d / cc).exists():
            cav_file = cc
            break
    else:
        continue
    samples.append({"id": f"260206_4cell_{s}", "stage": "4cell",
                    "dir": d, "cav": cav_file, "emb": emb_file})

# 260214_4cell_1
d = wt_dir / "260214_4cell_1_AX"
if (d / "cavity.tif").exists() and (d / "label.tif").exists():
    samples.append({"id": "260214_4cell_1", "stage": "4cell",
                    "dir": d, "cav": "cavity.tif", "emb": "label.tif"})

# 260206_8cell series
for s in ["07", "08", "09", "10", "12", "13", "14", "21", "22", "23", "24", "25"]:
    d = wt_dir / f"260206_8cell_{s}_AX"
    emb_candidates = ["embryo.tif", "embryo-baked.tif", "embryo_label.tif",
                       "embryo_Label.tif", "label.tif"]
    for ec in emb_candidates:
        if (d / ec).exists():
            emb_file = ec
            break
    else:
        continue
    if (d / "cavity.tif").exists():
        samples.append({"id": f"260206_8cell_{s}", "stage": "8cell",
                        "dir": d, "cav": "cavity.tif", "emb": emb_file})

# numbered folders (2-9, 11, 12)
stage_map = {"2": "12cell", "3": "15cell", "4": "15cell",
             "5": "8cell", "6": "8cell", "7": "4cell",
             "8": "11cell", "9": "7cell", "11": "8cell", "12": "unknown"}
for folder_name, stage in stage_map.items():
    d = wt_dir / folder_name
    if (d / "cavity.tif").exists() and (d / "label.tif").exists():
        samples.append({"id": f"folder_{folder_name}", "stage": stage,
                        "dir": d, "cav": "cavity.tif", "emb": "label.tif"})

print(f"Found {len(samples)} samples to process\n")

# ---- compute ----
rows = []
for s in samples:
    print(f"Processing {s['id']} ...", end=" ")
    try:
        cav = tifffile.imread(str(s["dir"] / s["cav"])) != 0
        emb = tifffile.imread(str(s["dir"] / s["emb"])) != 0

        if cav.sum() < 100 or emb.sum() < 100:
            print("SKIP (too few voxels)")
            continue

        cav_centroid, cav_pc1, cav_n = pca_pc1(cav)
        emb_centroid, emb_pc1, emb_n = pca_pc1(emb)
        angle = unsigned_angle_deg(cav_pc1, emb_pc1)

        rows.append({
            "sample_id": s["id"],
            "stage": s["stage"],
            "cavity_file": s["cav"],
            "embryo_file": s["emb"],
            "cavity_voxel_count": cav_n,
            "embryo_voxel_count": emb_n,
            "cavity_pc1_x": f"{cav_pc1[0]:.6f}",
            "cavity_pc1_y": f"{cav_pc1[1]:.6f}",
            "cavity_pc1_z": f"{cav_pc1[2]:.6f}",
            "embryo_pc1_x": f"{emb_pc1[0]:.6f}",
            "embryo_pc1_y": f"{emb_pc1[1]:.6f}",
            "embryo_pc1_z": f"{emb_pc1[2]:.6f}",
            "unsigned_pca_axis_angle_deg": f"{angle:.2f}",
            "status": "ok"
        })
        print(f"angle = {angle:.2f} deg")
    except Exception as e:
        print(f"ERROR: {e}")
        rows.append({
            "sample_id": s["id"], "stage": s["stage"],
            "cavity_file": s["cav"], "embryo_file": s["emb"],
            "unsigned_pca_axis_angle_deg": "", "status": f"error: {e}"
        })

# ---- save ----
out_csv = Path(__file__).parent / "cavity_vs_embryo_axis_angle_all.csv"
with open(out_csv, "w", newline="") as f:
    w = csv.DictWriter(f, fieldnames=list(rows[0].keys()))
    w.writeheader()
    w.writerows(rows)

ok_rows = [r for r in rows if r["status"] == "ok"]
angles = [float(r["unsigned_pca_axis_angle_deg"]) for r in ok_rows]
print(f"\n=== Summary ===")
print(f"Total processed: {len(rows)}")
print(f"Successful: {len(ok_rows)}")
print(f"Mean angle: {np.mean(angles):.2f} deg")
print(f"SEM: {np.std(angles)/np.sqrt(len(angles)):.2f} deg")
print(f"Saved to {out_csv}")
