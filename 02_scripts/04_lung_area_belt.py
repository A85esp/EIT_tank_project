"""
Step 4 - Area of each lung on the belt slice and on the slices 5 mm below and above.
    python 04_lung_area_belt.py --ct "path/to/CT DICOM data"
"""
import csv

from skimage import measure

from ct_lungs import *
from eit_common import *

ct = CT(ct_folder())
rows, keep = [], {}
for name, file in NEONATE.items():
    curve, height, _ = read_curve(CURVES / file)
    k = ct.nearest(height)
    thorax = ct.inside(curve)
    area = thorax.sum() * ct.pixel
    right, left = lungs_in_slice(ct, k, thorax)
    r, l = right.sum() * ct.pixel, left.sum() * ct.pixel
    other = {t: sum(m.sum() for m in lungs_in_slice(ct, k, thorax, t)) * ct.pixel for t in (-100, -50)}
    lung_hu = ct.hu[k][right | left]
    rows.append(dict(slice=name, S_mm=round(ct.s[k], 1), thorax_mm2=round(area), right_mm2=round(r), left_mm2=round(l),
                     total_mm2=round(r + l), right_pct=round(100 * r / area, 1), left_pct=round(100 * l / area, 1),
                     total_pct=round(100 * (r + l) / area, 1), total_pct_at_minus100HU=round(100 * other[-100] / area, 1),
                     total_pct_at_minus50HU=round(100 * other[-50] / area, 1), lung_median_HU=round(float(np.median(lung_hu)))))
    keep[name] = (curve, k, thorax, right, left)
with open(RESULTS / "lung_area_belt.csv", "w", newline="") as f:
    w = csv.DictWriter(f, rows[0].keys()); w.writeheader(); w.writerows(rows)

curve, k, thorax, right, left = keep["belt level"]
tissue = ct.shrink(thorax) & ~nd.binary_dilation(right | left, iterations=8)
size = {n: dict(width_mm=round(np.ptp(ct.X[m]), 1), depth_mm=round(np.ptp(ct.Y[m]), 1)) for n, m in [("right", right), ("left", left)]}
results = dict(slices=rows, soft_tissue_median_HU=round(float(np.median(ct.hu[k][tissue]))), lung_size_belt=size)
save_results("4_lung_area_belt", results)
print(json.dumps(results, indent=1))

# lung contours on the belt slice, in tank axes at the real size of the baby
centre = Polygon(np.c_[-curve[:, 0], -curve[:, 1]]).centroid
for name, mask in [("right", right), ("left", left)]:
    c = max(measure.find_contours(mask.astype(float), 0.5), key=len)[:-1]
    xy = np.c_[-(ct.x[0] + c[:, 1] * ct.dx) - centre.x, -(ct.y[0] + c[:, 0] * ct.dy) - centre.y]
    p = Polygon(xy).simplify(0.15)
    np.savetxt(RESULTS / f"lung_{name}_belt_real_size_mm.csv", np.array(p.exterior.coords)[:-1], fmt="%.2f",
               delimiter=",", comments="", header="x_mm,y_mm")

fig, ax = plt.subplots(figsize=(6.4, 5.4))
b = rows[1]
ax.imshow(ct.hu[k], cmap="gray", vmin=-600, vmax=200, extent=[ct.x[0], ct.x[-1], ct.y[-1], ct.y[0]])
ax.plot(*np.vstack([curve, curve[:1]]).T, color=GREEN, lw=1.8, label=f"Thorax (skin curve): {b['thorax_mm2']} mm²")
for m, col, n in [(right, BLUE, "Right"), (left, ORANGE, "Left")]:
    ax.contour(ct.x, ct.y, m.astype(float), [0.5], colors=col, linewidths=1.8)
    ax.plot([], [], color=col, lw=1.8, label=f"{n} lung: {b[n.lower() + '_mm2']} mm² ({b[n.lower() + '_pct']} %)")
mx, my = curve.mean(axis=0)
ax.set_xlim(mx - 62, mx + 62); ax.set_ylim(my + 50, my - 50); ax.axis("off")
ax.text(mx - 60, my - 43, "R", color="w", fontsize=13); ax.text(mx + 55, my - 43, "L", color="w", fontsize=13)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), fontsize=10)
plt.tight_layout(); plt.savefig(FIGURES / "fig_lungs_belt_slice.png"); plt.close()
