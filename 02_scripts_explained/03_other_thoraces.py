"""
Step 3 - Comparison with other thoraces.

Input : two infants of the public collection Pediatric-CT-SEG (curves traced by hand at the 5th rib)
        and the ICRP 143 newborn reference phantom (4th intercostal space).
Output: a table with the proportions of each thorax and its mismatch with our model, and a figure.

WHY: our model comes from one baby. This step checks if it also represents other bodies.

The ICRP phantom is optional because the file is not ours. Download the electronic supplement of
ICRP Publication 143 and run:
    python 03_other_thoraces.py --icrp path/to/sj-zip-1-ani-49-1.zip
Without it, the phantom results that were saved before are kept, and the figure with only the real
babies goes to a different file (fig_other_thoraces_no_phantom.png).
"""
import argparse                                      # argparse: reads the option --icrp
import csv                                           # csv: reads the table with the data of the scans
import zipfile                                       # zipfile: reads the phantom without extracting it

import numpy as np                                   # numpy: calculations with lists of numbers
from scipy import ndimage as nd          # operations with images: label regions, fill holes, smooth
from shapely.geometry import Polygon                 # Polygon: closed shape with area, perimeter and centre

# constants and functions shared with the other steps
from eit_common import (BLUE, CURVES, NEONATE, ORANGE, PURPLE, ROOT, closed, depth_fraction_behind,
                        fourier_coefficients, front_back_labels, load_results, mean_coefficients, plt, polygon,
                        predicted_circumference, radius, read_curve, same_area, save_figure, save_results,
                        save_table, shape_mismatch, symmetrise, to_tank_axes, unit_shape, width_and_depth)

PHANTOM = "ICRP newborn phantom, 3.5 kg"             # name in the table; also used to find its saved row later

parser = argparse.ArgumentParser()                   # object that understands the command line
parser.add_argument("--icrp", help="zip file of the ICRP 143 supplement")    # optional: without it, args.icrp is None
args = parser.parse_args()                           # read what the user wrote

unit = polygon(unit_shape(mean_coefficients()))      # our final model, size 1


def describe(name, level, xy, points=""):
    """One row of the table: size, proportions and mismatch of a contour."""
    skin, r = Polygon(xy), radius(xy)                # skin for size, r for shape
    ct = polygon(r)                                  # shape with 720 directions, like the model
    a0, c = fourier_coefficients(r)                  # a Fourier model made only for this subject
    width, depth = width_and_depth(xy)               # left to right, and back to front, in mm
    return dict(
        subject=name, level=level, points=points,
        perimeter_mm=round(skin.length), area_mm2=round(skin.area),
        depth_width=round(depth / width, 2), depth_fraction_behind=round(depth_fraction_behind(xy), 2),
        # How asymmetric is this body? No symmetric model can do much better than this.
        mismatch_with_symmetrised_pct=round(shape_mismatch(ct, polygon(symmetrise(r))), 1),
        # Are 8 harmonics enough for this body, with its own coefficients?
        own_8_harmonics_pct=round(shape_mismatch(ct, polygon(a0 * unit_shape(c))), 1),
        # Does OUR shape represent this body? Same area, so the size does not count.
        our_model_same_area_pct=round(shape_mismatch(ct, same_area(unit, ct.area)), 1))


# ================================================================== the ICRP newborn phantom
VOXEL = 0.663                                        # mm, size of one voxel (small cube) of the phantom
# Each voxel contains the number of its tissue. These are the numbers in the ICRP list.
RIBS, LUNG_L, LUNG_R, HEART = [43, 44], [96, 97], [98, 99], [87, 88]
ARMS = [11, *range(13, 24), 59, 104, 108, 118, 124]    # tissues of the arms; range(13, 24) = 13, 14, ... 23


def fourth_intercostal_slice(body):
    """Number of the slice between ribs 4 and 5 at their front end. This is the level of the EIT belt."""
    # Separate the 24 ribs: voxels that touch each other, also by a corner (3x3x3), get the same label.
    labels, _ = nd.label(np.isin(body, RIBS), structure=np.ones((3, 3, 3)))
    ribs = []                                        # one pair of numbers for each rib
    for i, box in enumerate(nd.find_objects(labels), start=1):         # box = small block around rib i (faster)
        voxels = np.argwhere(labels[box] == i) + [b.start for b in box]    # positions (z, y, x) in the full body
        z, y = voxels[:, 0], voxels[:, 1]            # height and front-back position of each voxel of the rib
        front_end = z[y <= y.min() + 4]                                # small y = front of the body
        ribs.append((z.max(), front_end.mean()))                       # highest point, height of the front end
    ribs.sort(reverse=True)                                            # from the head to the feet
    # Ribs come in pairs (left, right): pair 4 is at places 6 and 7, pair 5 at places 8 and 9.
    rib4 = np.mean([ribs[6][1], ribs[7][1]])
    rib5 = np.mean([ribs[8][1], ribs[9][1]])         # the same for pair 5
    return int(round((rib4 + rib5) / 2))             # middle between both ribs; a slice number must be a whole number


def phantom_section(tissue):
    """On one slice: mask of the thorax without arms, and % of its area for lungs and heart."""
    labels, _ = nd.label((tissue > 0) & ~np.isin(tissue, ARMS))        # 0 = air outside the body
    size = np.bincount(labels.ravel())                                 # number of pixels of each region
    size[0] = 0                                                        # label 0 is the background
    thorax = nd.binary_fill_holes(labels == size.argmax())             # the largest region is the chest

    def percent(ids):                                # small function, because the same formula is used four times
        # pixels of these tissues inside the thorax / all the pixels of the thorax
        return round(100 * (np.isin(tissue, ids) & thorax).sum() / thorax.sum(), 1)

    # the mask, and the percentages with one decimal
    return thorax, dict(lungs=percent(LUNG_L + LUNG_R), right=percent(LUNG_R),
                        left=percent(LUNG_L), heart=percent(HEART))


def analyse_phantom(zip_path):
    """Contour of the phantom at belt level and measurements of its lungs."""
    from skimage import measure                                        # here, because only the phantom needs it

    with zipfile.ZipFile(zip_path) as z:                               # read inside the zip without extracting it
        name = next(n for n in z.namelist() if n.endswith("00F_binary.dat"))   # 00F = newborn, female
        # One byte per voxel. Shape: 716 slices from feet to head, 211 rows (front to back), 345 columns.
        body = np.frombuffer(z.read(name), dtype=np.uint8).reshape(716, 211, 345)
    z4 = fourth_intercostal_slice(body)              # number of the slice at belt level

    # Contour of the chest. The mask has steps like stairs, so it is smoothed a little first.
    # pad adds an empty border: the contour must not touch the edge of the image.
    thorax, _ = phantom_section(body[z4])
    # sigma 0.7 pixels: rounds the steps but keeps the shape
    smooth = nd.gaussian_filter(np.pad(thorax, 3).astype(float), 0.7)
    contour = max(measure.find_contours(smooth, 0.5), key=len)[:-1]    # longest line, without the repeated end
    xy = to_tank_axes(contour[:, ::-1] * VOXEL)                        # (row, column) -> (x, y) in mm

    # Lungs: their share of the section, their height and their volume, to compare with our baby.
    lung_slices = np.where(np.isin(body, LUNG_L + LUNG_R).any(axis=(1, 2)))[0]    # slices that contain lung
    # first and last slice with lung (slices are counted from the feet)
    bottom, top = lung_slices.min(), lung_slices.max()

    def millilitres(ids):                            # volume of a list of tissues: number of voxels * volume of a voxel
        return round(np.isin(body, ids).sum() * VOXEL ** 3 / 1000, 1)  # 1000 mm3 = 1 mL

    lungs = dict(
        # At belt level and 8 voxels (5.3 mm) above and below, like the three slices of the CT.
        section_pct={f"{round(dz * VOXEL, 1):+} mm": phantom_section(body[z4 + dz])[1] for dz in (8, 0, -8)},
        lung_height_mm=round((top - bottom + 1) * VOXEL),              # +1: count the first and the last slice
        apex_above_slice_mm=round((top - z4 + 0.5) * VOXEL),           # 0.5: from the middle of the belt slice
        base_below_slice_mm=round((z4 - bottom + 0.5) * VOXEL),
        volume_ml=dict(right=millilitres(LUNG_R), left=millilitres(LUNG_L), total=millilitres(LUNG_L + LUNG_R)))
    return xy, lungs                                 # contour for the table and the figure, numbers for the results


# ================================================================== 1. our neonate
table, shapes, results = [], {}, {}                  # rows, contours for the figure, numbers to save
lps, _, n_points = read_curve(CURVES / NEONATE["belt level"])    # _ = the height of the slice, which is not needed here
xy = to_tank_axes(lps)                               # centre at (0, 0), sternum towards +y
belt = polygon(radius(xy))                           # its area is the common size of all the contours in the figure
table.append(describe("Neonate, 2.8 kg", "4th intercostal space", xy, n_points))    # first row of the table
shapes["Neonate, 2.8 kg"] = (belt, "black")          # black: it is the reference

# ================================================================== 2. the two infants
with open(ROOT / "03_data" / "infant_scans_metadata.csv") as f:    # "with" closes the file automatically at the end
    scans = {row["patient"][-3:]: row for row in csv.DictReader(f)}    # key = last 3 digits: "356", "357"
for patient, colour in [("356", BLUE), ("357", ORANGE)]:
    # smooth curve in CT axes and number of hand-made points
    lps, _, n_points = read_curve(CURVES / f"infant_{patient}_5th_rib.mrk.json")
    scan = scans[patient]                            # weight and image limits of this infant

    # Check that the curve belongs to this scan: it must lie inside the field of the image.
    # Without this check, two exchanged files would give wrong results and no error.
    for axis, values in [("x", lps[:, 0]), ("y", lps[:, 1])]:
        # limits of the image, read as text and changed to numbers
        low, high = float(scan[f"image_{axis}_min_mm"]), float(scan[f"image_{axis}_max_mm"])
        # assert stops the script with this message if it is not true
        assert low <= values.min() and values.max() <= high, f"the curve does not fit in scan {patient}"

    xy = to_tank_axes(lps)                           # centre at (0, 0), sternum towards +y
    kg = float(scan["weight_kg"])                    # weight from the DICOM header
    row = describe(f"Infant {patient}, {kg} kg", "5th rib", xy, n_points)    # row with the same columns as our neonate
    # The weight is known, so these two infants are also a test of the weight formula.
    row["measured_circumference_cm"] = round(Polygon(xy).length / 10, 1)
    row["predicted_circumference_cm"] = round(predicted_circumference(1000 * kg), 1)    # the formula uses grams
    table.append(row)                                # one more row: this infant
    shapes[row["subject"]] = (polygon(radius(xy)), colour)    # keep the contour for the figure

# ================================================================== 3. the phantom
if args.icrp:                                        # only if the user gave the zip file
    xy, results["icrp_lungs"] = analyse_phantom(args.icrp)    # contour and lung measurements of the phantom
    # last row; it has no points, because it was not traced by hand
    table.append(describe(PHANTOM, "4th intercostal space", xy))
    shapes["ICRP newborn phantom"] = (polygon(radius(xy)), PURPLE)    # keep the contour for the figure
else:
    # Keep the phantom results of an earlier run. If not, running without the zip would delete them.
    saved = load_results().get("3_other_thoraces", {})
    # add the saved row of the phantom, if there is one
    table += [row for row in saved.get("subjects", []) if row["subject"] == PHANTOM]
    if "icrp_lungs" in saved:                        # the lung numbers may not exist, if the phantom was never analysed
        results["icrp_lungs"] = saved["icrp_lungs"]    # copy them to the new results

# ================================================================== 4. save the numbers
save_table("thorax_comparison.csv", table)           # table of section 3 of the report
results["subjects"] = table                          # all the rows of the table
save_results("3_other_thoraces", results)            # write them in all_results.json

# ================================================================== 5. figure: all the contours with the same area
fig, ax = plt.subplots(figsize=(6.6, 5.4))           # a new figure with one panel
for name, (shape, colour) in shapes.items():         # one line for each body
    thickness = 2.4 if colour == "black" else 1.6            # our baby is the reference: thicker line
    # same area for all: only the shape is different
    ax.plot(*closed(same_area(shape, belt.area)), color=colour, lw=thickness, label=name)
ax.set_aspect("equal")                               # 1 mm in x = 1 mm in y, so the shape is real
# the sizes in this figure are not real, so the label says it
ax.set_xlabel("x (mm), all contours scaled to the same area")
ax.set_ylabel("y (mm)")                              # name of the y axis
ax.set_ylim(-62, 62)                                 # free space for the labels
front_back_labels(ax, 52, -52)                       # heights of the two labels, in mm
ax.legend(loc="center", fontsize=9)                  # in the middle, where the contours are empty
# a different name without phantom, so the complete figure is not replaced
save_figure("fig_other_thoraces.png" if args.icrp else "fig_other_thoraces_no_phantom.png")
