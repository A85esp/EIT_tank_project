"""
Step 1 - Shape model of the thorax.

Input : the three skin curves of the neonate (traced in 3D Slicer).
Output: geometry of each slice, Fourier coefficients c1..c8, mismatch Delta S,
        convex outline of the tank (310 mm) and the positions of the 32 electrodes.

WHY: the tank needs a formula that can be scaled to any size. This step finds the formula, checks
it against the CT, and changes it into points that can be manufactured.
"""
import numpy as np                                   # numpy: calculations with lists of numbers
from shapely.geometry import LineString, Polygon     # shapely: LineString = open line, Polygon = closed shape

# constants and functions shared with the other steps
from eit_common import (BLUE, CURVES, GREEN, GREY, N_ELECTRODES, NEONATE, ORANGE, RESULTS, WALL, closed,
                        depth_fraction_behind, fourier_coefficients, front_back_labels, mean_coefficients,
                        mirror, plt, polygon, predicted_circumference, radius, read_curve, same_area,
                        save_columns, save_figure, save_results, save_table, scale, shape_mismatch,
                        symmetrise, tank_outline, to_tank_axes, unit_shape, width_and_depth)

# ================================================================== 1. the final model
c_mean = mean_coefficients()                  # c1..c8, mean of the three slices
unit = polygon(unit_shape(c_mean))            # Fourier shape with a0 = 1
hull = unit.convex_hull                       # the same shape with the hollow parts filled

# ================================================================== 2. measure each slice and compare it with the model
# empty containers: contours and shapes by name, sizes (a0) and rows of the table
contours, polygons, sizes, table = {}, {}, [], []
# repeat for the three slices: name = "belt level"..., file = its curve
for name, file in NEONATE.items():
    # smooth curve in CT axes, height S and number of hand-made points
    lps, height, n_points = read_curve(CURVES / file)
    xy = to_tank_axes(lps)                           # centre at (0, 0), sternum towards +y
    r = radius(xy)                                   # the same contour as 720 radii
    a0, _ = fourier_coefficients(r)           # only the size of this slice; the shape is c_mean
    skin = Polygon(xy)                        # all the 4000 points: used for perimeter and area
    ct = polygon(r)                           # 720 radii, like the model: used for the comparisons
    symmetric = polygon(symmetrise(r))        # the baby made symmetric
    width, depth = width_and_depth(xy)               # left to right, and back to front, in mm

    # The model is compared with two references. The baby is not symmetric, so a symmetric tank can
    # never reach 0 % against the original contour. The fair test is against the symmetric version.
    fourier, convex = scale(unit, a0), scale(hull, a0)
    table.append(dict(
        # name, height in the CT, and number of points traced by hand
        slice=name, S_mm=round(height, 1), points=n_points,
        # real perimeter, and perimeter of a tight belt around the skin
        perimeter_mm=round(skin.length, 1), convex_perimeter_mm=round(skin.convex_hull.length, 1),
        # area and size of the section
        area_mm2=round(skin.area), width_mm=round(width, 1), depth_mm=round(depth, 1),
        # proportion: 1 = as deep as wide, smaller = flatter
        depth_width=round(depth / width, 2),
        # how far back the widest line is
        depth_fraction_behind=round(depth_fraction_behind(xy, n=1), 2),    # smooth curve: one point is enough
        # how asymmetric the baby is: compared with its mirror image...
        mismatch_with_mirror_pct=round(shape_mismatch(ct, polygon(mirror(r))), 1),
        # ...and compared with its symmetric version
        mismatch_with_symmetrised_pct=round(shape_mismatch(ct, symmetric), 1),
        # mean radius: the size of this slice
        a0_mm=round(a0, 2),
        # error of the Fourier model against the real contour...
        fourier_vs_CT_pct=round(shape_mismatch(ct, fourier), 1),
        # ...and against the symmetric contour (limit: 4 %)
        fourier_vs_symmetrised_pct=round(shape_mismatch(symmetric, fourier), 1),
        # the same two comparisons for the convex shape, the one that is manufactured
        convex_vs_CT_pct=round(shape_mismatch(ct, convex), 1),
        convex_vs_symmetrised_pct=round(shape_mismatch(symmetric, convex), 1)))

    contours[name], polygons[name] = xy, ct   # needed later for the figure and for the pairs
    # mean radius of this slice; the mean of the three is used in the figure
    sizes.append(a0)
# one row for each slice: this is the table of section 2.3 of the report
save_table("shape_slices.csv", table)

# Compare the slices with each other: how much does the shape change in 5 or 10 mm of height?
# All of them get the same area (1000 is arbitrary), so only the shape counts.
below, belt, above = NEONATE                  # the names of the three slices
pairs = {}                                           # results by pair of slices
# the two neighbours, and then the two outer slices
for first, second in [(below, belt), (belt, above), (below, above)]:
    # the key is, for example, "belt level / 5 mm above belt"
    pairs[f"{first} / {second}"] = round(
        shape_mismatch(same_area(polygons[first], 1000), same_area(polygons[second], 1000)), 1)

# Part of the Fourier outline that a tight belt would not touch: the part that is not on the hull.
# The hull line gets a very small thickness (1e-4) because two lines are never exactly equal.
hollow = unit.exterior.difference(hull.exterior.buffer(1e-4))

# ================================================================== 3. outline of the tank, 310 mm
tank, a0_tank = tank_outline()                       # convex model with a perimeter of 310 mm, and its size a0
inner = tank.buffer(-WALL)                    # negative buffer = move the outline 2 mm to the inside

# ring = the outline as a line. We walk along it clockwise (seen from above), so that the electrode
# numbers go from the sternum to the right side of the baby.
ring = tank.exterior
if ring.is_ccw:                               # ccw = counter-clockwise
    ring = ring.reverse()                            # the same line in the opposite direction
# Start of the walk = sternum = where a line from the centre to the front crosses the outline.
sternum = LineString([(0, 0), (0, 1000)]).intersection(ring)
start = ring.project(sternum)                 # position of the sternum along the line, in mm


def at_arc(length):
    """Point of the outline at a given distance from the sternum, measured along the wall (mm)."""
    point = ring.interpolate((start + length) % ring.length)    # %: after one turn, start again
    return np.array([point.x, point.y])              # from a shapely point to a pair of numbers


# Radius for every degree, to draw the tank and to check it with a caliper when it is finished.
degrees = np.arange(360)
phi = np.radians(degrees)                            # numpy uses radians in sin and cos
r_fourier = a0_tank * unit_shape(c_mean, phi)        # radius of the Fourier shape, in mm
# The hull has long straight sides with points only at the ends. segmentize adds a point at least
# every 0.01 mm; without them, the interpolation in radius() would bend the straight sides.
r_convex = radius(np.array(tank.segmentize(0.01).exterior.coords), phi)
# table with both radii; x and y are the position of the point on the convex wall
save_columns("tank_radius_310mm.csv", "phi_deg,r_fourier_mm,r_convex_mm,x_mm,y_mm",
             np.c_[degrees, r_fourier, r_convex, r_convex * np.sin(phi), r_convex * np.cos(phi)],
             fmt=["%d", "%.2f", "%.2f", "%.2f", "%.2f"])

# 360 points at equal distances along the wall, in mm and also in cm for Fusion (x, y, z = 0).
outline = np.array([at_arc(d) for d in np.linspace(0, tank.length, 360, endpoint=False)])
save_columns("tank_outline_mm.csv", "x_mm,y_mm", outline, fmt="%.3f")    # the outline in mm, with 3 decimals
np.savetxt(RESULTS / "tank_outline_fusion_cm.csv", np.c_[outline / 10, np.zeros(360)],
           fmt="%.4f", delimiter=",")         # no header: Fusion accepts only numbers

# ================================================================== 4. electrodes
# Equal distances along the wall and not equal angles, because this is how they sit on a belt.
pitch = tank.length / N_ELECTRODES
rows = []                                            # one row for each electrode
for i in range(N_ELECTRODES):                        # i goes from 0 to 31
    x, y = at_arc(i * pitch)                         # electrode i is i steps of 9.69 mm away from the sternum
    # Direction of the wall: from 1 mm before the electrode to 1 mm after it.
    tangent = at_arc(i * pitch + 1) - at_arc(i * pitch - 1)
    tx, ty = tangent / np.linalg.norm(tangent)       # length 1: only the direction matters
    rows.append([i + 1, i * pitch, x, y, -ty, tx])   # turned 90 degrees = outwards = drilling direction
electrodes = np.array(rows)                          # from a list to an array, so that complete columns can be used
# position and drilling direction of each electrode
save_columns("electrodes_32.csv", "electrode,arc_mm,x_mm,y_mm,normal_x,normal_y", electrodes,
             fmt=["%d", "%.2f", "%.2f", "%.2f", "%.4f", "%.4f"])

# ================================================================== 5. save the numbers
tank_x, tank_y = closed(tank)                        # x and y of the outline, to measure its width and depth below
save_results("1_shape_model", dict(
    slices=table,
    coefficients_c1_to_c8=[round(c, 3) for c in c_mean],
    perimeter_over_a0_fourier=round(unit.length, 2),      # a0 = 1, so the length is perimeter / a0
    perimeter_over_a0_convex=round(hull.length, 2),
    mismatch_between_slices_pct=pairs,
    convex_extra_area_pct=round(100 * (hull.area / unit.area - 1), 1),
    outline_not_touched_by_belt_pct=round(100 * hollow.length / unit.length),
    max_gap_fourier_convex_mm=round((r_convex - r_fourier).max(), 1),
    tank=dict(a0_mm=round(a0_tank, 2), perimeter_mm=round(tank.length, 1), area_mm2=round(tank.area),
              width_mm=round(np.ptp(tank_x), 1), depth_mm=round(np.ptp(tank_y), 1),
              inner_perimeter_mm=round(inner.length, 1), inner_area_mm2=round(inner.area),
              electrode_pitch_mm=round(pitch, 2)),
    # Check of the size: the weight formula should give about the 31 cm that were measured.
    predicted_circumference_2800g_cm=round(predicted_circumference(2800), 1)))

# ================================================================== 6. figure: contours and model
# two panels, one next to the other, with the same y axis
fig, (left, right) = plt.subplots(1, 2, figsize=(7.6, 3.7), sharey=True)
# one colour for each slice; belt level is black because it is the reference
for (name, xy), colour in zip(contours.items(), [BLUE, "black", ORANGE]):
    x, y = closed(Polygon(xy))                       # closed() repeats the first point, so the line has no gap
    left.plot(x, y, color=colour, lw=1.6, label=name)    # left panel: the three contours in colour
    right.plot(x, y, color="0.7", lw=1)                   # "0.7" = light grey
right.plot([], [], color="0.7", label="CT contours")      # empty line: only one legend entry for the three
# the model with the mean size of the three slices
right.plot(*closed(scale(unit, np.mean(sizes))), color=GREEN, lw=2.2, label="Fourier model, 8 harmonics")
left.set_title("Skin contours of the three slices", fontsize=10)    # title of the left panel
right.set_title("Final model over the contours", fontsize=10)    # title of the right panel
left.set_ylabel("y (mm)")                            # only on the left, because both panels share the y axis (sharey)
for ax in (left, right):                             # settings that are the same in both panels
    ax.set_aspect("equal")                                # 1 mm in x = 1 mm in y, so the shape is real
    ax.set_xlabel("x (mm), + = right side")          # name of the x axis; it also tells which side is the right one
    ax.set_ylim(-60, 60)                             # a little more than the contour, to leave space for the labels
    front_back_labels(ax, 48, -47)                   # heights of the two labels, in mm
    ax.legend(loc="center", fontsize=8.5)            # in the middle, where the contour is empty
save_figure("fig_contours_and_model.png")            # Figure 1 of the report

# ================================================================== 7. figure: outline and electrodes
fig, ax = plt.subplots(figsize=(6.6, 5.6))           # a new figure with one panel
# dashed: the real shape with its hollow parts, only for comparison
ax.plot(*closed(scale(unit, a0_tank)), "--", color=GREY, lw=1.3, label="Fourier shape")
# solid: the shape that is manufactured
ax.plot(*closed(tank), color=GREEN, lw=2.2, label="Convex outline of the tank (310 mm)")
# "o" = one circle for each electrode, without a line between them
ax.plot(electrodes[:, 2], electrodes[:, 3], "o", color=ORANGE, ms=5,
        label=f"32 electrodes, one every {pitch:.2f} mm")
for number, _, x, y, nx, ny in electrodes:                # the number goes 6 mm outside the wall
    ax.text(x + 6 * nx, y + 6 * ny, int(number), fontsize=8, ha="center", va="center")    # int: "1" and not "1.0"
ax.plot(0, 0, "k+", ms=9)                                 # centre of the tank
ax.set_aspect("equal")                               # 1 mm in x = 1 mm in y, so the shape is real
ax.set_xlabel("x (mm), + = right side of the baby")    # name of the x axis; it also tells which side is the right one
ax.set_ylabel("y (mm)")                              # name of the y axis
ax.set_xlim(-68, 68)                                 # free space at the sides for the electrode numbers
ax.set_ylim(-60, 60)                                 # free space at the top and the bottom for the labels
front_back_labels(ax, 53, -51)                       # heights of the two labels, in mm
ax.legend(loc="upper center", bbox_to_anchor=(0.5, -0.12), ncol=2, fontsize=9)    # below the drawing
save_figure("fig_outline_electrodes.png")            # Figure 7 of the report
