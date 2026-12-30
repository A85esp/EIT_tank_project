"""
Step 6 - Tank dimensions, lung outlines scaled to the tank, and dimension drawing.

Input : the results of steps 1, 4 and 5 (saved in 04_results).
Output: lung outlines for the tank, all the dimensions, the drawing, and the geometry inside
        fusion_build_tank.py, the script that builds the CAD model in Autodesk Fusion.

WHY: it puts the shape (step 1) and the lungs (steps 4 and 5) together in one design.
"""
import json                                          # json: writes the geometry as text for Fusion
import re                                            # search and replace text with a pattern
from pathlib import Path                             # Path: finds the Fusion script

import numpy as np                                   # numpy: calculations with lists of numbers
from shapely.geometry import Polygon                 # Polygon: closed shape with area and distance()

# constants and functions shared with the other steps
from eit_common import (BLUE, GREEN, N_ELECTRODES, ORANGE, PERIMETER, RESULTS, WALL, closed, load_results,
                        plt, save_columns, save_figure, save_results, scale, tank_outline)

# Heights in mm, measured from the inner floor. EIT sees about 50 mm above and below the electrodes, so
# the electrodes are at 55 mm and the water is 110 mm high. The wall is higher, so the water cannot spill.
# These heights are also written in fusion_build_tank.py (user parameters): change them in both files.
HEIGHTS = dict(electrode_plane=55.0, water=110.0, water_minimum=100.0, wall=130.0, base=5.0, lid=5.0)
LUNG_SHARE = 0.27                                    # part of the thorax section covered by the lungs in the CT


def read_points(filename):
    """Read a CSV with one header line."""
    # skiprows=1: the first line has the names of the columns, not numbers
    return np.loadtxt(RESULTS / filename, delimiter=",", skiprows=1)


# ================================================================== 1. tank and earlier results
tank, _ = tank_outline()                             # outer outline, 310 mm
inner = tank.buffer(-WALL)                           # inner outline, where the water is
xmin, ymin, xmax, ymax = tank.bounds                 # limits of the outline: left, back, right, front
width, depth = xmax - xmin, ymax - ymin              # outer size of the tank, mm
saved = load_results()                               # all the numbers of the earlier steps
belt = saved["4_lung_area_belt"]["slices"][1]        # second row = belt level
volume = saved["5_lung_volume"]                      # volume and heights of the lungs (step 5)

# ================================================================== 2. lungs scaled to the tank
# The tank is a little smaller than the baby. With this factor, the lungs cover the same part of the
# tank section as in the CT. Square root: we compare areas, but we scale lengths.
factor = np.sqrt(tank.area / belt["thorax_mm2"])
lungs, summary = {}, {}                              # shapes for the drawing, numbers for the results
for side in ("right", "left"):                       # the same steps for both lungs
    # read the real outline, repair small errors with buffer(0), and scale it
    lung = scale(Polygon(read_points(f"lung_{side}_belt_real_size_mm.csv")).buffer(0), factor)
    lungs[side] = lung                               # keep it for the drawing and for Fusion
    points = np.array(lung.simplify(0.25).exterior.coords)[:-1]       # fewer points, easier to manufacture
    save_columns(f"lung_{side}_tank_mm.csv", "x_mm,y_mm", points, fmt="%.2f")    # file to manufacture the lung
    summary[side] = dict(
        area_mm2=round(lung.area),
        distance_to_inner_wall_mm=round(lung.distance(inner.exterior), 1),    # space for the electrode screws
        volume_ml=round(volume["volume_ml"][side] * factor ** 3, 1))          # a volume scales with length cubed
total = lungs["right"].area + lungs["left"].area     # section of both lungs in the tank, mm2


# ================================================================== 3. if the lungs are made first
def tank_for_lungs(lung_area_mm2):
    """Tank for lungs that already exist. Their final size is difficult to control, so it can be easier to
    make them first, measure both sections together (mm2) and then scale the tank."""
    area = lung_area_mm2 / LUNG_SHARE                # the lungs must cover 27 % of the tank
    factor = np.sqrt(area / tank.area)               # one number scales the complete outline
    perimeter = PERIMETER * factor                   # the perimeter is a length, so it grows with the factor
    # the same quantities that describe the 310 mm tank
    return dict(tank_area_mm2=round(area), perimeter_mm=round(perimeter, 1), scale=round(factor, 3),
                electrode_pitch_mm=round(perimeter / N_ELECTRODES, 2))


# ================================================================== 4. save the numbers
# Heights of the lungs in the tank: electrode plane + distance to the belt in the CT, scaled.
plane = HEIGHTS["electrode_plane"]
# highest point of each lung, from the inner floor
apex_z = {side: round(plane + mm * factor) for side, mm in volume["apex_above_belt_mm"].items()}
# lowest point that the CT shows; the real lung continues a little
lowest_z = round(plane - volume["last_slice_below_belt_mm"] * factor)
save_results("6_tank_design", dict(
    heights_mm=HEIGHTS,
    half_diameter_mm=dict(depth=round(depth / 2), width=round(width / 2)),       # the region that EIT sees
    water_volume_without_lungs_ml=round(inner.area * HEIGHTS["water"] / 1000),   # mm3 -> mL
    lung_scale_factor=round(factor, 3), lungs=summary, lungs_total_mm2=round(total),
    lungs_pct_of_outer_section=round(100 * total / tank.area, 1),
    lungs_pct_of_inner_section=round(100 * total / inner.area, 1),
    lung_apex_z_mm=apex_z, lowest_lung_seen_z_mm=lowest_z,
    example_tank_for_2000_mm2=tank_for_lungs(2000)))

# ================================================================== 5. geometry for the Fusion script
# Fusion has its own Python and the script is pasted into it, so it cannot read our CSV files.
# For this reason the points are written inside the script itself, in the line that starts with DATA.
electrodes = read_points("electrodes_32.csv")
data = dict(
    outline=read_points("tank_outline_mm.csv")[::3].round(3).tolist(),           # one of every 3 points: 120 are enough
    electrodes=np.delete(electrodes, 1, axis=1).tolist(),                        # without column 1 (arc_mm)
    lungs={side: np.array(lung.simplify(0.4).exterior.coords)[:-1].round(2).tolist() for side, lung in lungs.items()})
fusion = Path(__file__).with_name("fusion_build_tank.py")                        # same folder as this script
text = fusion.read_text(encoding="utf-8")            # read the complete Fusion script as text
# Find DATA = json.loads(r'''...''') and replace what is between the quotes. The new text is given with a
# lambda, so that re does not read the backslashes as commands. re.S: the text can have several lines.
new_line = "DATA = json.loads(r'''" + json.dumps(data) + "''')"
# only the DATA line changes, the program stays the same
new_text = re.sub(r"DATA = json\.loads\(r'''.*?'''\)", lambda match: new_line, text, flags=re.S)
if new_text != text:                                                             # write only if something changed
    fusion.write_text(new_text, encoding="utf-8")    # save the script with the new geometry

# ================================================================== 6. drawing, left: section seen from above
RED, DARK = "#A32D2D", "#5F5E5A"                     # electrodes, dimension lines
# two drawings; the right one is a little wider, because it has more text
fig, (a, b) = plt.subplots(1, 2, figsize=(8.6, 4.6), gridspec_kw=dict(width_ratios=[1, 1.15]))
arrow = dict(arrowstyle="<->", color=DARK, lw=0.9, shrinkA=0, shrinkB=0)         # shrink 0: arrows of exact length

a.plot(*closed(tank), color=GREEN, lw=1.8)           # outer face of the wall: thick line
a.plot(*closed(inner), color=GREEN, lw=1)            # inner face of the wall: thin line
for side, colour in [("right", BLUE), ("left", ORANGE)]:    # the two lungs, each one in its colour
    # alpha=0.25: transparent, so the text on it can be read
    a.fill(*closed(lungs[side]), color=colour, alpha=0.25, lw=0)
    centre = lungs[side].representative_point()      # a point that is always inside the lung (the centroid may not be)
    # name and area of the lung
    a.text(centre.x, centre.y, f"{side}\n{summary[side]['area_mm2']} mm²", ha="center", va="center", fontsize=7.5)
a.plot(electrodes[:, 2], electrodes[:, 3], "o", color=RED, ms=4)    # the 32 electrodes
for number, _, x, y, nx, ny in electrodes[::4]:      # label only one of every 4: with all of them it is not readable
    # label 5.5 mm outside the wall, in the direction of the hole
    a.text(x + 5.5 * nx, y + 5.5 * ny, f"E{int(number)}", fontsize=8, ha="center", va="center", color=RED)
# Dimension lines: width below the section, depth at its left.
a.annotate("", (xmin, ymin - 14), (xmax, ymin - 14), arrowprops=arrow)
a.text(0, ymin - 16, f"{width:.1f} mm", ha="center", va="top")    # the width, written below its arrow
a.annotate("", (xmin - 14, ymin), (xmin - 14, ymax), arrowprops=arrow)    # arrow of the depth, 14 mm from the wall
# the depth, written vertically next to its arrow
a.text(xmin - 16, (ymin + ymax) / 2, f"{depth:.1f} mm", rotation=90, ha="right", va="center")
a.text(0, ymax + 11, "front (sternum)", ha="center", fontsize=9, color=DARK)    # orientation of the section
# title with the values of the design
a.set_title(f"Section at the electrode plane, seen from above\nperimeter {tank.length:.0f} mm, wall {WALL:.0f} mm",
            fontsize=10.5)
a.set_xlim(-78, 64)                                  # space on the left for the depth arrow
a.set_ylim(-68, 60)                                  # space at the bottom for the width arrow

# ================================================================== 7. drawing, right: heights seen from the side
w = width / 2                                        # half of the width: the side view goes from -w to +w
# short names, to make the next lines easier to read
base, water, wall, lid = (HEIGHTS[name] for name in ("base", "water", "wall", "lid"))
b.fill_between([-w + WALL, w - WALL], 0, water, color=BLUE, alpha=0.10, lw=0)               # water
for x in (-w, w - WALL):                             # left wall and right wall
    b.add_patch(plt.Rectangle((x, 0), WALL, wall, color=GREEN, lw=0))                       # the two walls
b.add_patch(plt.Rectangle((-w, -base), width, base, color="0.75", lw=0))                    # base, below the floor
b.add_patch(plt.Rectangle((-w, wall), width, lid, color="0.75", lw=0))                      # lid, on top of the wall
b.fill_between([-w + 10, w - 10], lowest_z, apex_z["right"], color=ORANGE, alpha=0.18, lw=0)    # heights of the lungs
# below the electrode line, so they do not overlap
b.text(0, (plane + lowest_z) / 2, f"lungs, {lowest_z} to {apex_z['right']} mm", ha="center", va="center", fontsize=9)
b.plot([-w, w], [plane, plane], "--", color=RED, lw=1.3)    # dashed red line: electrode plane
b.plot([-w + WALL, w - WALL], [water, water], color=BLUE, lw=1.3)    # blue line: surface of the water, between the walls
# The numbers in the texts come from HEIGHTS, so the drawing is always correct if a height changes.
for z, label, colour in [(plane, "electrodes", RED), (water, "water level", "#185FA5"),
                         (wall, "top of the wall", "black"), (0, "inner floor", "black")]:
    # name and height, 4 mm to the right of the tank
    b.text(w + 4, z, f"{label}, {z:.0f} mm", va="center", fontsize=9, color=colour)
b.text(0, -base - 3, f"base {base:.0f} mm", ha="center", va="top", fontsize=9)    # thickness of the base, below it
b.text(0, wall + 8, f"lid {lid:.0f} mm", ha="center", fontsize=9)    # thickness of the lid, above it
# arrow from the bottom of the base to the top of the lid
b.annotate("", (-w - 9, -base), (-w - 9, wall + lid), arrowprops=arrow)
# total height = base + wall + lid
b.text(-w - 11, wall / 2, f"total {base + wall + lid:.0f} mm", rotation=90, ha="right", va="center")
b.set_title("Side section with the heights", fontsize=10.5)    # title of the right drawing
b.set_xlim(-74, 120)                                 # space on the right for the names of the heights
b.set_ylim(-16, 146)                                 # space for the texts of the base and the lid
for ax in (a, b):                                    # the same for both drawings
    ax.set_aspect("equal")                           # real proportions
    ax.axis("off")                                   # a drawing does not need axes: it has dimension lines
# Figure 8 of the report; bbox_inches="tight" cuts the empty border
save_figure("fig_tank_drawing.png", bbox_inches="tight")
