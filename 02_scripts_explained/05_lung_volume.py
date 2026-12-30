"""
Step 5 - Volume and height of each lung, and lung area on every CT slice.
    python 05_lung_volume.py --ct "path/to/CT DICOM data"

Input : the CT and the belt-level skin curve.
Output: volume, height and density of the lungs, area at every height, and two figures.

WHY: step 4 gives the lungs only at the belt. To make them and to choose the height of the water, we
also need their volume and how far they reach above and below the electrodes.
"""
import numpy as np                                   # numpy: calculations with images and lists

from ct_lungs import CT, THRESHOLD, ct_folder, lungs_in_volume    # functions that read the CT and find the lungs
# constants and functions shared with the other steps
from eit_common import (BLUE, CURVES, GREEN, GREY, NEONATE, ORANGE, plt, read_curve, save_columns,
                        save_figure, save_results)

TISSUE_HU = 40.0                                     # density of soft tissue without gas
AIR_HU = -1000.0                                     # density of pure gas

ct = CT(ct_folder())                                 # read the 94 slices of the CT
curve, height, _ = read_curve(CURVES / NEONATE["belt level"])    # the skin curve that was traced at belt level
belt = ct.nearest(height)                            # number of the belt slice
thorax = ct.inside(curve)                            # mask of the pixels inside the skin

# ================================================================== 1. volume with three thresholds
# Volume = number of voxels * area of a pixel * distance between slices. 1000 mm3 = 1 mL.
# -100 and -50 HU show how much the volume depends on the limit.
volumes = {}
for threshold in (-100, THRESHOLD, -50):             # the chosen limit, and one below and one above it
    masks = lungs_in_volume(ct, belt, thorax, threshold)    # masks of the right and the left lung on all the slices
    # mL of each lung, with one decimal
    volumes[threshold] = [round(mask.sum() * ct.pixel * ct.dz / 1000, 1) for mask in masks]
    if threshold == THRESHOLD:                       # the lungs that are used for everything else
        right, left = masks                          # keep the masks; the ones of the other thresholds are not needed
volume_right, volume_left = volumes[THRESHOLD]       # the two volumes that are given in the report

# ================================================================== 2. area of each lung on every slice
area_right = right.sum(axis=(1, 2)) * ct.pixel       # axis=(1, 2): add rows and columns, keep one value per slice
area_left = left.sum(axis=(1, 2)) * ct.pixel         # the same for the left lung
rel = ct.s - ct.s[belt]                              # height relative to the belt: 0 = electrode plane
# one row for each of the 94 slices
save_columns("lung_area_by_height.csv", "S_mm,height_above_belt_mm,right_mm2,left_mm2,total_mm2",
             np.c_[ct.s, rel, area_right, area_left, area_right + area_left],
             fmt=["%.1f", "%.1f", "%.0f", "%.0f", "%.0f"])


def missing_below(area):
    """mL of lung below the last slice. The CT ends before the lungs do, so this part is estimated:
    we suppose that the area goes down to zero in a straight line, with the slope of the last 5 slices."""
    slope = (area[4] - area[0]) / (4 * ct.dz)        # mm2 per mm of height
    if slope <= 0:                                   # the area does not get smaller: no estimate is possible
        return 0.0                                   # nothing is added
    missing_height = area[0] / slope                 # height at which the area would be zero
    return area[0] * missing_height / 2 / 1000       # area of a triangle, then mm3 -> mL


def apex(area):
    """Height of the highest point above the belt. Less than 5 mm2 is noise."""
    highest = np.where(area > 5)[0].max()            # last slice with lung
    return round(rel[highest] + ct.dz / 2)           # + half a slice: rel is the middle of the slice


def largest(area):
    """Largest section of a lung and its height."""
    # argmax = number of the slice where the area is the largest
    return dict(area_mm2=round(area.max()), height_mm=round(rel[area.argmax()], 1))


# ================================================================== 3. gas inside the lungs
# The density says how much of the volume is gas: +40 HU = only tissue (0 %), -1000 HU = only gas (100 %).
mean_hu = float(ct.hu[right | left].mean())
# position between the two densities: 0 = tissue, 1 = gas
gas_fraction = round((TISSUE_HU - mean_hu) / (TISSUE_HU - AIR_HU), 2)

# ================================================================== 4. save the numbers
save_results("5_lung_volume", dict(
    volume_ml=dict(right=volume_right, left=volume_left, total=round(volume_right + volume_left, 1)),
    volume_ml_by_threshold={str(t): dict(right=r, left=l, total=round(r + l, 1)) for t, (r, l) in volumes.items()},
    missing_below_last_slice_ml=round(missing_below(area_right) + missing_below(area_left), 1),
    belt_slice_mm2=dict(right=round(area_right[belt]), left=round(area_left[belt])),
    apex_above_belt_mm=dict(right=apex(area_right), left=apex(area_left)),
    last_slice_below_belt_mm=round(-rel[0] + ct.dz / 2, 1),
    largest_section=dict(right=largest(area_right), left=largest(area_left)),
    mean_HU=round(mean_hu), gas_fraction=gas_fraction,
    # Height of a lung with the same section everywhere (easier to make) and the same volume.
    prism_height_same_volume_mm=dict(right=round(1000 * volume_right / area_right[belt]),
                                     left=round(1000 * volume_left / area_left[belt])),
    gas_volume_ml=round((volume_right + volume_left) * gas_fraction)))

# ================================================================== 5. figure: area of the lungs at every height
fig, ax = plt.subplots(figsize=(6.4, 4.8))           # a new figure with one panel
# one curve for each lung
for area, colour, name, volume in [(area_right, BLUE, "Right", volume_right), (area_left, ORANGE, "Left", volume_left)]:
    lung = area > 5                                  # draw only the heights where there is lung
    ax.plot(area[lung], rel[lung], color=colour, lw=2.2, label=f"{name} lung, {volume:.1f} mL")    # height is vertical
ax.axhline(0, color=GREEN, ls="--", lw=1.4)          # dashed line at the height of the belt
# name of the green line; ha="right": the text ends at x = 1840
ax.text(1840, 1.2, "belt = electrode plane", color=GREEN, ha="right", fontsize=9)
ax.axhline(rel[0], color=GREY, ls=":", lw=1.2)       # dotted line at the last slice of the CT
ax.text(1840, rel[0] + 1.2, "end of the CT", color="#5F5E5A", ha="right", fontsize=9)    # name of the dotted line
ax.set_xlim(0, 1850)                                 # the largest section is about 1700 mm2
ax.set_ylim(-46, 32)                                 # from below the end of the CT to above the apex
ax.set_xlabel("Lung section (mm²)")                  # name of the x axis
ax.set_ylabel("Height above the belt (mm)")          # name of the y axis
ax.legend(loc="upper right")                         # the corner without curves
save_figure("fig_lung_area_by_height.png")           # Figure 5 of the report

# ================================================================== 6. figure: the CT from the front (coronal view)
row = int(np.argmin(abs(ct.y + 98)))                 # y = -98 mm: a plane that goes through both lungs
mx = curve[:, 0].mean()                              # middle of the body
top = apex(area_right)                               # the right lung is the higher one
fig, ax = plt.subplots(figsize=(6.8, 5.6))           # a new figure with one panel
# hu[:, row] takes the same row of every slice: a vertical cut. origin="lower": the head is at the top.
ax.imshow(ct.hu[:, row], cmap="gray", vmin=-600, vmax=200, origin="lower",
          extent=[ct.x[0], ct.x[-1], rel[0], rel[-1]])
for mask, colour in [(right, BLUE), (left, ORANGE)]:    # the two lungs, each one in its colour
    # edge of the lung on this vertical cut
    ax.contour(ct.x, rel, mask[:, row].astype(float), [0.5], colors=colour, linewidths=1.6)
# EIT also sees about half a body diameter above and below the electrodes: 310 / pi / 2 = about 50 mm.
ax.axhspan(-50, 50, color=BLUE, alpha=0.08)
ax.axhline(0, color=GREEN, lw=2)                     # the electrode plane
ax.axhline(top, color=ORANGE, ls="--", lw=1.2)       # the highest point of the lungs
box = dict(facecolor="white", alpha=0.9, edgecolor="none", pad=1.5)    # white box: text readable over the CT
# name of the green line, 2 mm above it
ax.text(mx - 61, 2.0, "belt = electrode plane", color=GREEN, fontsize=9, bbox=box)
# name of the dashed line, with the calculated height
ax.text(mx - 61, top + 2, f"highest point of the lungs, +{top} mm", color=ORANGE, fontsize=9, bbox=box)
ax.text(mx - 61, 42, "region seen by EIT, about ±50 mm", color="#185FA5", fontsize=9)    # name of the blue band
# warning: the CT is shorter than the lungs
ax.text(mx - 61, rel[0] - 5, "end of the CT; the back of the lungs continues", color="#5F5E5A", fontsize=9, bbox=box)
ax.set_xlim(mx - 63, mx + 63)                        # 63 mm to each side of the middle of the body
ax.set_ylim(-54, 54)                                 # a little more than the +-50 mm that EIT sees
ax.set_xticks([])                                    # the x position is not important here, so it has no numbers
ax.set_ylabel("Height above the belt (mm)")          # name of the y axis
ax.set_xlabel("right side of the baby  ←  →  left side")    # the sides, as in a medical image: right side on the left
save_figure("fig_coronal_height.png")                # Figure 6 of the report
