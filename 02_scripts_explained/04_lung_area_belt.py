"""
Step 4 - Area of each lung on the belt slice and on the slices 5 mm below and above.
    python 04_lung_area_belt.py --ct "path/to/CT DICOM data"

Input : the CT and the three skin curves.
Output: table with the lung areas, outline of each lung on the belt slice, and a figure.

WHY: the lungs of the tank must cover the same part of the section as in the baby (about 27 %).
"""
import numpy as np                                   # numpy: calculations with images and lists
from scipy import ndimage as nd                      # ndimage: operations with masks
from shapely.geometry import Polygon                 # Polygon: closed shape with centre and simplify()
from skimage import measure                          # find_contours: from a mask to an outline

from ct_lungs import CT, ct_folder, lungs_in_slice    # functions that read the CT and find the lungs
# constants and functions shared with the other steps
from eit_common import (BLUE, CURVES, GREEN, NEONATE, ORANGE, closed, plt, read_curve, save_columns,
                        save_figure, save_results, save_table)

ct = CT(ct_folder())                                 # read the 94 slices of the CT

# ================================================================== 1. areas on the three slices
rows, masks = [], {}                                 # rows of the table, and masks by name of the slice
for name, file in NEONATE.items():                   # repeat for the three slices
    curve, height, _ = read_curve(CURVES / file)     # the curve stays in CT axes here, to match the pixels of the image
    k = ct.nearest(height)                           # CT slice where the curve was traced
    thorax = ct.inside(curve)                        # mask of the pixels inside the skin
    right, left = lungs_in_slice(ct, k, thorax)      # the lungs, with the threshold of -75 HU

    # Area = number of pixels * area of one pixel.
    thorax_area, right_area, left_area = (mask.sum() * ct.pixel for mask in (thorax, right, left))
    total_area = right_area + left_area              # both lungs together, mm2

    def percent(area):                               # small function, because the same formula is used five times
        return round(100 * area / thorax_area, 1)    # part of the thorax, in % with one decimal

    # Repeat with two other limits. If the result changes little, the choice of -75 HU is not critical.
    at_minus100 = sum(mask.sum() for mask in lungs_in_slice(ct, k, thorax, -100)) * ct.pixel
    # the same with -50 HU, which accepts more tissue as lung
    at_minus50 = sum(mask.sum() for mask in lungs_in_slice(ct, k, thorax, -50)) * ct.pixel

    rows.append(dict(
        slice=name, S_mm=round(ct.s[k], 1), thorax_mm2=round(thorax_area),
        right_mm2=round(right_area), left_mm2=round(left_area), total_mm2=round(total_area),
        right_pct=percent(right_area), left_pct=percent(left_area), total_pct=percent(total_area),
        total_pct_at_minus100HU=percent(at_minus100), total_pct_at_minus50HU=percent(at_minus50),
        lung_median_HU=round(float(np.median(ct.hu[k][right | left])))))    # original image, not the smooth one
    masks[name] = (curve, k, thorax, right, left)    # the belt slice is used again below
save_table("lung_area_belt.csv", rows)               # table of section 4.2 of the report

# ================================================================== 2. more numbers of the belt slice
curve, k, thorax, right, left = masks["belt level"]    # take the saved masks of the belt slice
# Soft tissue = thorax without the fat and without the lungs (8 pixels more, because their edge is blurred).
# Its density is needed to justify the threshold, which lies between lung and soft tissue.
tissue = ct.shrink(thorax) & ~nd.binary_dilation(right | left, iterations=8)
size = {}                                            # width and depth of each lung
for name, mask in [("right", right), ("left", left)]:    # the same calculation for both
    # ptp = maximum - minimum of the positions of its pixels
    size[name] = dict(width_mm=round(np.ptp(ct.X[mask]), 1), depth_mm=round(np.ptp(ct.Y[mask]), 1))
# write everything in all_results.json
save_results("4_lung_area_belt", dict(
    slices=rows, soft_tissue_median_HU=round(float(np.median(ct.hu[k][tissue]))), lung_size_belt=size))

# ================================================================== 3. outline of each lung, for the tank
# Tank axes, real size of the baby. The origin is the centre of the THORAX and not of the lung,
# so the lungs keep their position inside the chest.
centre = Polygon(-curve).centroid                    # minus: CT axes -> tank axes, as in to_tank_axes()
for name, mask in [("right", right), ("left", left)]:    # repeat for both lungs
    contour = max(measure.find_contours(mask.astype(float), 0.5), key=len)[:-1]    # longest line, end not repeated
    x = ct.x[0] + contour[:, 1] * ct.dx              # column number -> mm
    y = ct.y[0] + contour[:, 0] * ct.dy              # row number -> mm
    # change to tank axes (minus) and move the origin to the centre of the thorax
    outline = Polygon(np.c_[-x - centre.x, -y - centre.y])
    # simplify removes points that change the outline by less than 0.15 mm (the steps of the pixels).
    points = np.array(outline.simplify(0.15).exterior.coords)[:-1]
    save_columns(f"lung_{name}_belt_real_size_mm.csv", "x_mm,y_mm", points, fmt="%.2f")    # step 6 reads these two files

# ================================================================== 4. figure: the segmentation over the CT
belt = rows[1]                                       # second row = belt level
fig, ax = plt.subplots(figsize=(6.4, 5.4))           # a new figure with one panel
# vmin and vmax: grey levels between -600 and 200 HU, where lung and tissue are easy to see.
ax.imshow(ct.hu[k], cmap="gray", vmin=-600, vmax=200, extent=[ct.x[0], ct.x[-1], ct.y[-1], ct.y[0]])
# skin curve in green, with the area in the legend
ax.plot(*closed(Polygon(curve)), color=GREEN, lw=1.8, label=f"Thorax (skin curve): {belt['thorax_mm2']} mm²")
for mask, colour, name in [(right, BLUE, "right"), (left, ORANGE, "left")]:    # the two lungs, each one in its colour
    ax.contour(ct.x, ct.y, mask.astype(float), [0.5], colors=colour, linewidths=1.8)    # 0.5 = edge of the mask
    ax.plot([], [], color=colour, lw=1.8,            # empty line: contour() cannot write in the legend
            label=f"{name.capitalize()} lung: {belt[name + '_mm2']} mm² ({belt[name + '_pct']} %)")
mx, my = curve.mean(axis=0)                          # centre of the picture
ax.set_xlim(mx - 62, mx + 62)                        # 62 mm to each side: the complete chest
ax.set_ylim(my + 50, my - 50)                        # y goes down, because in LPS + is the back
ax.axis("off")                                       # an image does not need axes
# In medical images the right side of the patient is on the left of the picture.
ax.text(mx - 60, my - 43, "R", color="w", fontsize=13)
ax.text(mx + 55, my - 43, "L", color="w", fontsize=13)    # left side of the baby, on the right of the picture
ax.legend(loc="upper center", bbox_to_anchor=(0.5, 0.0), fontsize=10)    # below the image, so it does not cover the CT
save_figure("fig_lungs_belt_slice.png")              # Figure 4 of the report
