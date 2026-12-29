"""
Step 6 - Tank dimensions, lung outlines scaled to the tank and dimension drawing.
Needs the results of steps 1, 4 and 5. It also writes the geometry into
fusion_build_tank.py, the script that builds the CAD model in Autodesk Fusion.
"""
import re

from eit_common import *

HEIGHTS = dict(electrode_plane=55.0, water=110.0, water_minimum=100.0, wall=130.0, base=5.0, lid=5.0)   # mm, from the inner floor

tank, a0 = tank_outline()
inner = tank.buffer(-WALL)
res = json.loads((RESULTS / "all_results.json").read_text())
area4, vol5 = res["4_lung_area_belt"]["slices"][1], res["5_lung_volume"]

# ------------------------------------------------- lungs scaled so that their share of the section is the CT one
factor = np.sqrt(tank.area / area4["thorax_mm2"])
lungs, summary = {}, {}
for side in ("right", "left"):
    p = scale(Polygon(np.loadtxt(RESULTS / f"lung_{side}_belt_real_size_mm.csv", delimiter=",", skiprows=1)).buffer(0), factor)
    lungs[side] = p
    ring = np.array(p.simplify(0.25).exterior.coords)[:-1]
    np.savetxt(RESULTS / f"lung_{side}_tank_mm.csv", ring, fmt="%.2f", delimiter=",", comments="", header="x_mm,y_mm")
    summary[side] = dict(area_mm2=round(p.area), distance_to_inner_wall_mm=round(p.distance(inner.exterior), 1),
                         volume_ml=round(vol5["volume_ml"][side] * factor ** 3, 1))
total = lungs["right"].area + lungs["left"].area
depth = np.ptp(np.array(tank.exterior.coords)[:, 1]); width = np.ptp(np.array(tank.exterior.coords)[:, 0])


# ------------------------------------------------- if the lungs are made first
def tank_for_lungs(lung_area_mm2, share=0.27):
    """Outer area, perimeter and electrode pitch of the tank for a given lung section (both lungs, mm2)."""
    area = lung_area_mm2 / share
    perimeter = PERIMETER * np.sqrt(area / tank.area)
    return dict(tank_area_mm2=round(area), perimeter_mm=round(perimeter, 1), scale=round(perimeter / PERIMETER, 3),
                electrode_pitch_mm=round(perimeter / N_ELECTRODES, 2))


results = dict(heights_mm=HEIGHTS, half_diameter_mm=dict(depth=round(depth / 2), width=round(width / 2)),
               water_volume_without_lungs_ml=round(inner.area * HEIGHTS["water"] / 1000),
               lung_scale_factor=round(factor, 3), lungs=summary, lungs_total_mm2=round(total),
               lungs_pct_of_outer_section=round(100 * total / tank.area, 1),
               lungs_pct_of_inner_section=round(100 * total / inner.area, 1),
               lung_apex_z_mm=dict((s, round(HEIGHTS["electrode_plane"] + v * factor)) for s, v in vol5["apex_above_belt_mm"].items()),
               lowest_lung_seen_z_mm=round(HEIGHTS["electrode_plane"] - vol5["last_slice_below_belt_mm"] * factor),
               example_tank_for_2000_mm2=tank_for_lungs(2000))
save_results("6_tank_design", results)
print(json.dumps(results, indent=1))

# ------------------------------------------------- geometry for the Fusion script
outline = np.loadtxt(RESULTS / "tank_outline_mm.csv", delimiter=",", skiprows=1)[::3]
electrodes = np.loadtxt(RESULTS / "electrodes_32.csv", delimiter=",", skiprows=1)
data = dict(outline=outline.round(3).tolist(), electrodes=np.c_[electrodes[:, 0], electrodes[:, 2:]].tolist(),
            lungs={s: np.array(p.simplify(0.4).exterior.coords)[:-1].round(2).tolist() for s, p in lungs.items()})
fusion = Path(__file__).with_name("fusion_build_tank.py")
text = fusion.read_text(encoding="utf-8")
new = re.sub(r"DATA = json\.loads\(r'''.*?'''\)", lambda m: "DATA = json.loads(r'''" + json.dumps(data) + "''')", text, flags=re.S)
if new != text:
    fusion.write_text(new, encoding="utf-8")

# ------------------------------------------------- drawing
fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 4.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
dim = dict(arrowstyle="<->", color="#5F5E5A", lw=0.9, shrinkA=0, shrinkB=0)
a.plot(*closed(tank), color=GREEN, lw=1.8); a.plot(*closed(inner), color=GREEN, lw=1)
for s, col in [("right", BLUE), ("left", ORANGE)]:
    a.fill(*closed(lungs[s]), color=col, alpha=0.25, lw=0)
    c = lungs[s].representative_point()
    a.text(c.x, c.y, f"{s}\n{summary[s]['area_mm2']} mm²", ha="center", va="center", fontsize=7.5)
a.plot(electrodes[:, 2], electrodes[:, 3], "o", color="#A32D2D", ms=4)
for e in electrodes[::4]:
    a.text(e[2] + 5.5 * e[4], e[3] + 5.5 * e[5], f"E{int(e[0])}", fontsize=8, ha="center", va="center", color="#A32D2D")
x0, x1, y0, y1 = *np.sort(closed(tank)[0])[[0, -1]], *np.sort(closed(tank)[1])[[0, -1]]
a.annotate("", (x0, y0 - 14), (x1, y0 - 14), arrowprops=dim); a.text(0, y0 - 16, f"{width:.1f} mm", ha="center", va="top")
a.annotate("", (x0 - 14, y0), (x0 - 14, y1), arrowprops=dim)
a.text(x0 - 16, (y0 + y1) / 2, f"{depth:.1f} mm", rotation=90, ha="right", va="center")
a.set_title(f"Section at the electrode plane, seen from above\nperimeter {tank.length:.0f} mm, wall {WALL:.0f} mm", fontsize=10.5)
a.text(0, y1 + 11, "front (sternum)", ha="center", fontsize=9, color="#5F5E5A")
a.set_xlim(-78, 64); a.set_ylim(-68, 60)

h, w = HEIGHTS, width / 2
b.fill_between([-w + WALL, w - WALL], 0, h["water"], color=BLUE, alpha=0.10, lw=0)
for x in (-w, w - WALL):
    b.add_patch(plt.Rectangle((x, 0), WALL, h["wall"], color=GREEN, lw=0))
for z, t in [(-h["base"], h["base"]), (h["wall"], h["lid"])]:
    b.add_patch(plt.Rectangle((-w, z), 2 * w, t, color="0.75", lw=0))
top_z, low_z = results["lung_apex_z_mm"]["right"], results["lowest_lung_seen_z_mm"]
b.fill_between([-w + 10, w - 10], low_z, top_z, color=ORANGE, alpha=0.18, lw=0)
b.text(0, (h["electrode_plane"] + low_z) / 2, f"lungs, {low_z} to {top_z} mm", ha="center", va="center", fontsize=9)
b.plot([-w, w], [h["electrode_plane"]] * 2, "--", color="#A32D2D", lw=1.3)
b.plot([-w + WALL, w - WALL], [h["water"]] * 2, color=BLUE, lw=1.3)
for z, t, col in [(h["electrode_plane"], "electrodes, 55 mm", "#A32D2D"), (h["water"], "water level, 110 mm", "#185FA5"),
                  (h["wall"], "top of the wall, 130 mm", "black"), (0, "inner floor, 0 mm", "black")]:
    b.text(w + 4, z, t, va="center", fontsize=9, color=col)
b.text(0, -h["base"] - 3, "base 5 mm", ha="center", va="top", fontsize=9); b.text(0, h["wall"] + 8, "lid 5 mm", ha="center", fontsize=9)
b.annotate("", (-w - 9, -h["base"]), (-w - 9, h["wall"] + h["lid"]), arrowprops=dim)
b.text(-w - 11, 65, "total 140 mm", rotation=90, ha="right", va="center")
b.set_title("Side section with the heights", fontsize=10.5)
b.set_xlim(-74, 120); b.set_ylim(-16, 146)
for ax in (a, b):
    ax.set_aspect("equal"); ax.axis("off")
plt.tight_layout(); plt.savefig(FIGURES / "fig_tank_drawing.png", bbox_inches="tight"); plt.close()
