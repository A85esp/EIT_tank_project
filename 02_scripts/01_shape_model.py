"""
Step 1 - Shape model of the thorax.
Input : the three skin curves of the neonate (3D Slicer).
Output: geometry of each slice, Fourier coefficients c1..c8, mismatch Delta S,
        convex outline of the tank (310 mm) and the 32 electrode positions.
"""
import csv

from shapely.geometry import Point

from eit_common import *

# ---------------------------------------------------------------- geometry of each slice
slices, table = {}, []
for name, file in NEONATE.items():
    lps, s_mm, n = read_curve(CURVES / file)
    xy = to_tank_axes(lps)
    r = radius(xy)
    p = Polygon(xy)
    a0, c = fourier_coefficients(r)
    width, depth = np.ptp(xy[:, 0]), np.ptp(xy[:, 1])
    y_widest = (xy[xy[:, 0].argmin(), 1] + xy[xy[:, 0].argmax(), 1]) / 2
    slices[name] = dict(xy=xy, r=r, a0=a0, c=c, poly=polygon(r), sym=polygon(symmetrise(r)))
    table.append(dict(slice=name, S_mm=round(s_mm, 1), points=n, perimeter_mm=round(p.length, 1),
                      convex_perimeter_mm=round(p.convex_hull.length, 1), area_mm2=round(p.area),
                      width_mm=round(width, 1), depth_mm=round(depth, 1),
                      depth_width=round(depth / width, 2),
                      depth_fraction_behind=round((y_widest - xy[:, 1].min()) / depth, 2),
                      mismatch_with_mirror_pct=round(shape_mismatch(polygon(r), polygon(mirror(r))), 1),
                      mismatch_with_symmetrised_pct=round(shape_mismatch(polygon(r), polygon(symmetrise(r))), 1)))

# ---------------------------------------------------------------- final model and validation
c_mean = np.mean([s["c"] for s in slices.values()], axis=0)
unit = polygon(unit_shape(c_mean))
hull = unit.convex_hull
for row, s in zip(table, slices.values()):
    row["a0_mm"] = round(s["a0"], 2)
    row["fourier_vs_CT_pct"] = round(shape_mismatch(s["poly"], scale(unit, s["a0"])), 1)
    row["fourier_vs_symmetrised_pct"] = round(shape_mismatch(s["sym"], scale(unit, s["a0"])), 1)
    row["convex_vs_CT_pct"] = round(shape_mismatch(s["poly"], scale(hull, s["a0"])), 1)
    row["convex_vs_symmetrised_pct"] = round(shape_mismatch(s["sym"], scale(hull, s["a0"])), 1)
with open(RESULTS / "shape_slices.csv", "w", newline="") as f:
    w = csv.DictWriter(f, table[0].keys()); w.writeheader(); w.writerows(table)

pairs = {}
names = list(slices)
for i, j in [(0, 1), (1, 2), (0, 2)]:
    pairs[f"{names[i]} / {names[j]}"] = round(
        shape_mismatch(same_area(slices[names[i]]["poly"], 1000), same_area(slices[names[j]]["poly"], 1000)), 1)

# part of the Fourier outline that a tight belt would not touch
pts = np.array(unit.exterior.coords)
mid, seg = (pts[1:] + pts[:-1]) / 2, np.hypot(*np.diff(pts, axis=0).T)
off = np.array([hull.exterior.distance(Point(m)) > 1e-4 for m in mid])

# ---------------------------------------------------------------- tank outline, 310 mm
tank, a0_tank = tank_outline()
inner = tank.buffer(-WALL)
ring = np.array(tank.exterior.coords)[:-1]
if Polygon(ring).exterior.is_ccw:
    ring = ring[::-1]                                     # clockwise from above: sternum -> right side
s = np.r_[0, np.cumsum(np.hypot(*np.diff(np.vstack([ring, ring[:1]]), axis=0).T))]
fine_s = np.linspace(0, s[-1], 40000, endpoint=False)
fine = np.c_[np.interp(fine_s, s, np.r_[ring[:, 0], ring[0, 0]]), np.interp(fine_s, s, np.r_[ring[:, 1], ring[0, 1]])]
start = np.argmin(np.where(fine[:, 1] > 0, np.abs(fine[:, 0]), np.inf))
fine = np.roll(fine, -start, axis=0)                      # first point = sternum


def at_arc(length):
    """Point of the outline at a given arc length from the sternum (mm)."""
    i = np.mod(length, tank.length) / tank.length * len(fine)
    k = np.arange(len(fine) + 1)
    return np.array([np.interp(i, k, np.r_[fine[:, 0], fine[0, 0]]), np.interp(i, k, np.r_[fine[:, 1], fine[0, 1]])])


deg = np.arange(360)
phi = np.radians(deg)
r_fourier = a0_tank * unit_shape(c_mean, phi)
ang = np.arctan2(fine[:, 0], fine[:, 1]) % (2 * np.pi)
o = np.argsort(ang)
r_convex = np.interp(phi, ang[o], np.hypot(*fine.T)[o], period=2 * np.pi)
np.savetxt(RESULTS / "tank_radius_310mm.csv",
           np.c_[deg, r_fourier, r_convex, r_convex * np.sin(phi), r_convex * np.cos(phi)],
           fmt=["%d", "%.2f", "%.2f", "%.2f", "%.2f"], delimiter=",", comments="",
           header="phi_deg,r_fourier_mm,r_convex_mm,x_mm,y_mm")
outline = np.array([at_arc(d) for d in np.linspace(0, tank.length, 360, endpoint=False)])
np.savetxt(RESULTS / "tank_outline_mm.csv", outline, fmt="%.3f", delimiter=",", comments="", header="x_mm,y_mm")
np.savetxt(RESULTS / "tank_outline_fusion_cm.csv", np.c_[outline / 10, np.zeros(360)], fmt="%.4f", delimiter=",")

pitch = tank.length / N_ELECTRODES
rows = []
for i in range(N_ELECTRODES):
    p, t = at_arc(i * pitch), at_arc(i * pitch + 1) - at_arc(i * pitch - 1)
    t /= np.hypot(*t)
    rows.append([i + 1, i * pitch, p[0], p[1], -t[1], t[0]])   # outward normal
electrodes = np.array(rows)
np.savetxt(RESULTS / "electrodes_32.csv", electrodes, fmt=["%d", "%.2f", "%.2f", "%.2f", "%.4f", "%.4f"],
           delimiter=",", comments="", header="electrode,arc_mm,x_mm,y_mm,normal_x,normal_y")

results = dict(slices=table, coefficients_c1_to_c8=[round(v, 3) for v in c_mean],
               perimeter_over_a0_fourier=round(unit.length, 2), perimeter_over_a0_convex=round(hull.length, 2),
               mismatch_between_slices_pct=pairs, convex_extra_area_pct=round(100 * (hull.area / unit.area - 1), 1),
               outline_not_touched_by_belt_pct=round(100 * seg[off].sum() / seg.sum()),
               max_gap_fourier_convex_mm=round((r_convex - r_fourier).max(), 1),
               tank=dict(a0_mm=round(a0_tank, 2), perimeter_mm=round(tank.length, 1), area_mm2=round(tank.area),
                         width_mm=round(np.ptp(ring[:, 0]), 1), depth_mm=round(np.ptp(ring[:, 1]), 1),
                         inner_perimeter_mm=round(inner.length, 1), inner_area_mm2=round(inner.area),
                         electrode_pitch_mm=round(pitch, 2)),
               predicted_circumference_2800g_cm=round(predicted_circumference(2800), 1))
save_results("1_shape_model", results)
print(json.dumps(results, indent=1))

# ---------------------------------------------------------------- figures
fig, ax = plt.subplots(1, 2, figsize=(7.6, 3.7), sharey=True)
for (name, sl), col in zip(slices.items(), [BLUE, "black", ORANGE]):
    x, y = np.vstack([sl["xy"], sl["xy"][:1]]).T
    ax[0].plot(x, y, color=col, lw=1.6, label=name)
    ax[1].plot(x, y, color="0.7", lw=1)
ax[1].plot([], [], color="0.7", label="CT contours")
ax[1].plot(*closed(scale(unit, np.mean([v["a0"] for v in slices.values()]))), color=GREEN, lw=2.2, label="Fourier model, 8 harmonics")
for a, t in zip(ax, ["Skin contours of the three slices", "Final model over the contours"]):
    a.set_aspect("equal"); a.set_title(t, fontsize=10); a.set_xlabel("x (mm), + = right side")
    a.set_ylim(-60, 60); front_back_labels(a, 48, -47)
    a.legend(loc="center", fontsize=8.5)
ax[0].set_ylabel("y (mm)")
plt.tight_layout(); plt.savefig(FIGURES / "fig_contours_and_model.png"); plt.close()

fig, ax = plt.subplots(figsize=(6.6, 5.6))
ax.plot(*closed(scale(unit, a0_tank)), "--", color=GREY, lw=1.3, label="Fourier shape")
ax.plot(*closed(tank), color=GREEN, lw=2.2, label="Convex outline of the tank (310 mm)")
ax.plot(electrodes[:, 2], electrodes[:, 3], "o", color=ORANGE, ms=5, label=f"32 electrodes, one every {pitch:.2f} mm")
for e in electrodes:
    ax.text(e[2] + 6 * e[4], e[3] + 6 * e[5], int(e[0]), fontsize=8, ha="center", va="center")
ax.plot(0, 0, "k+", ms=9)
ax.set_aspect("equal"); ax.set_xlabel("x (mm), + = right side of the baby"); ax.set_ylabel("y (mm)")
front_back_labels(ax, 53, -51); ax.set_ylim(-60, 60); ax.set_xlim(-68, 68)
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=9)
plt.tight_layout(); plt.savefig(FIGURES / "fig_outline_electrodes.png"); plt.close()
