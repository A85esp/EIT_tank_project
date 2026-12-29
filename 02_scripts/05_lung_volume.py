"""
Step 5 - Volume and height of each lung, and lung area on every CT slice.
    python 05_lung_volume.py --ct "path/to/CT DICOM data"
"""
from ct_lungs import *
from eit_common import *

ct = CT(ct_folder())
curve, height, _ = read_curve(CURVES / NEONATE["belt level"])
k0, thorax = ct.nearest(height), ct.inside(curve)

volumes = {}
for t in (-100, -75, -50):
    masks = lungs_in_volume(ct, k0, thorax, t)
    volumes[t] = [round(m.sum() * ct.pixel * ct.dz / 1000, 1) for m in masks]
    if t == THRESHOLD:
        right, left = masks
area_r, area_l = (m.sum(axis=(1, 2)) * ct.pixel for m in (right, left))
rel = ct.s - ct.s[k0]
np.savetxt(RESULTS / "lung_area_by_height.csv", np.c_[ct.s, rel, area_r, area_l, area_r + area_l],
           fmt=["%.1f", "%.1f", "%.0f", "%.0f", "%.0f"], delimiter=",", comments="",
           header="S_mm,height_above_belt_mm,right_mm2,left_mm2,total_mm2")


def tail(a):
    """Lung below the last slice, assuming that the area goes down to zero in a straight line."""
    slope = (a[4] - a[0]) / (4 * ct.dz)
    return 0.5 * a[0] ** 2 / slope / 1000 if slope > 0 else 0.0


hu = ct.hu[right | left].mean()
tissue_hu = 40.0
vr, vl = volumes[THRESHOLD]
top = lambda a: round(rel[np.where(a > 5)[0].max()] + ct.dz / 2)
results = dict(
    volume_ml=dict(right=vr, left=vl, total=round(vr + vl, 1)),
    volume_ml_by_threshold={str(t): dict(right=a, left=b, total=round(a + b, 1)) for t, (a, b) in volumes.items()},
    missing_below_last_slice_ml=round(tail(area_r) + tail(area_l), 1),
    belt_slice_mm2=dict(right=round(area_r[k0]), left=round(area_l[k0])),
    apex_above_belt_mm=dict(right=top(area_r), left=top(area_l)),
    last_slice_below_belt_mm=round(-rel[0] + ct.dz / 2, 1),
    largest_section=dict(right=dict(area_mm2=round(area_r.max()), height_mm=round(rel[area_r.argmax()], 1)),
                         left=dict(area_mm2=round(area_l.max()), height_mm=round(rel[area_l.argmax()], 1))),
    mean_HU=round(float(hu)), gas_fraction=round(float((tissue_hu - hu) / (tissue_hu + 1000)), 2),
    prism_height_same_volume_mm=dict(right=round(1000 * vr / area_r[k0]), left=round(1000 * vl / area_l[k0])))
results["gas_volume_ml"] = round((vr + vl) * results["gas_fraction"])
save_results("5_lung_volume", results)
print(json.dumps(results, indent=1))

fig, ax = plt.subplots(figsize=(6.4, 4.8))
for a, col, n, v in [(area_r, BLUE, "Right", vr), (area_l, ORANGE, "Left", vl)]:
    ax.plot(a[a > 5], rel[a > 5], color=col, lw=2.2, label=f"{n} lung, {v:.1f} mL")
ax.axhline(0, color=GREEN, ls="--", lw=1.4); ax.text(1840, 1.2, "belt = electrode plane", color=GREEN, ha="right", fontsize=9)
ax.axhline(rel[0], color=GREY, ls=":", lw=1.2); ax.text(1840, rel[0] + 1.2, "end of the CT", color="#5F5E5A", ha="right", fontsize=9)
ax.set_xlim(0, 1850); ax.set_ylim(-46, 32); ax.set_xlabel("Lung section (mm²)"); ax.set_ylabel("Height above the belt (mm)")
ax.legend(loc="upper right")
plt.tight_layout(); plt.savefig(FIGURES / "fig_lung_area_by_height.png"); plt.close()

# coronal view, 98 mm in LPS y: a plane through both lungs
row = int(np.argmin(abs(ct.y + 98)))
mx = curve[:, 0].mean()
fig, ax = plt.subplots(figsize=(6.8, 5.6))
ax.imshow(ct.hu[:, row], cmap="gray", vmin=-600, vmax=200, origin="lower", extent=[ct.x[0], ct.x[-1], rel[0], rel[-1]])
for m, col in [(right, BLUE), (left, ORANGE)]:
    ax.contour(ct.x, rel, m[:, row].astype(float), [0.5], colors=col, linewidths=1.6)
ax.axhspan(-50, 50, color=BLUE, alpha=0.08)
ax.axhline(0, color=GREEN, lw=2)
box = dict(facecolor="white", alpha=0.9, edgecolor="none", pad=1.5)
ax.text(mx - 61, 2.0, "belt = electrode plane", color=GREEN, fontsize=9, bbox=box)
ax.axhline(top(area_r), color=ORANGE, ls="--", lw=1.2)
ax.text(mx - 61, top(area_r) + 2, f"highest point of the lungs, +{top(area_r)} mm", color=ORANGE, fontsize=9, bbox=box)
ax.text(mx - 61, 42, "region seen by EIT, about ±50 mm", color="#185FA5", fontsize=9)
ax.text(mx - 61, rel[0] - 5, "end of the CT; the back of the lungs continues", color="#5F5E5A", fontsize=9, bbox=box)
ax.set_xlim(mx - 63, mx + 63); ax.set_ylim(-54, 54); ax.set_xticks([])
ax.set_ylabel("Height above the belt (mm)"); ax.set_xlabel("right side of the baby  ←  →  left side")
plt.tight_layout(); plt.savefig(FIGURES / "fig_coronal_height.png"); plt.close()
