"""
Shared functions for all the scripts of the neonatal EIT tank project.

WHY THIS FILE EXISTS
Every step needs the same things: read a curve, measure its radius, compare two shapes, save a
table. They are written once here, so all the steps calculate them in exactly the same way.

AXES (mm)
Origin = centroid of the thorax section, +y = sternum (front), +x = right side of the baby,
seen from above (from the head).
Angle phi: 0 deg = sternum, 90 deg = right side, 180 deg = spine.

WORDS USED IN THE COMMENTS
polygon      a closed shape of the library shapely. It knows its own .area, .length (perimeter),
             .centroid and .convex_hull, so we do not have to program these formulas.
r            the shape written as 720 radii, one for each direction in PHI.
unit shape   the shape with mean radius 1. Multiplied by a0 (in mm) it gets its real size.
"""
import csv                                      #tables
import json                                     # reads the 3D Slicer curves
from pathlib import Path                        # file paths that work on every computer

import matplotlib                                    
matplotlib.use("Agg")                           
import matplotlib.pyplot as plt                      

import numpy as np                                   
from scipy.interpolate import splev, splprep    # splprep fits a spline, splev evaluates it
from shapely import affinity                    # moves and scales polygons
from shapely.geometry import Polygon                 # Closed shape with area, perimeter and centre

# ================================================================== folders
# The paths start from the place of this file, so the scripts work from any folder.
ROOT = Path(__file__).resolve().parent.parent   # folder of the scripts -> project folder
CURVES = ROOT / "03_data" / "curves"                 # the hand-made curves are here
RESULTS = ROOT / "04_results"                        # tables and numbers go here
FIGURES = RESULTS / "figures"                        # images go here
FIGURES.mkdir(parents=True, exist_ok=True)      # create the folder if it does not exist yet

# ================================================================== constants of the project
# The three skin curves of the 2.8 kg neonate. Three slices are used instead of one to check that
# the shape does not depend on the exact height that was chosen.
NEONATE = {
    "5 mm below belt": "neonate_CC_5_5mm_below_belt.mrk.json",
    "belt level": "neonate_CC_4_belt.mrk.json",
    "5 mm above belt": "neonate_CC_6_5mm_above_belt.mrk.json",
}
N_HARMONICS = 8      # cosine terms of the model: enough to stay below the 4 % mismatch limit
PERIMETER = 310.0    # mm, chest circumference that was measured on the baby
N_ELECTRODES = 32    # electrodes of the EIT belt
WALL = 2.0           # mm, thickness of the tank wall

# 720 directions, one every 0.5 degrees, in radians and measured from the sternum.
# endpoint= 360º and 0º are the same the point and must not be counted twice.
PHI = np.linspace(0, 2 * np.pi, 720, endpoint=False)

# One colour for each thing, the same in all the figures, and one common style.
GREEN, BLUE, ORANGE, GREY, PURPLE = "#1D9E75", "#378ADD", "#D85A30", "#888780", "#534AB7"

# no lines at the top and the right, legends without a frame, 200 points per inch
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "savefig.dpi": 200})


# ================================================================== reading a curve
def read_curve(path, n_points=4000):
    """Read a closed curve from 3D Slicer and smooth it.

    Returns the points (x, y) in mm in the axes of the CT (called LPS: +x = left, +y = back),
    the height S of the slice, and how many points were placed by hand."""
    markup = json.loads(Path(path).read_text())["markups"][0]           # the file contains one curve
    assert markup["coordinateSystem"] == "LPS"                          # other axes would mirror the baby
    points = np.array([c["position"] for c in markup["controlPoints"]])  # one row per point: x, y, S

    # Remove points that are equal to the previous one (double clicks): the spline fails with them.
    step = np.linalg.norm(np.diff(points[:, :2], axis=0), axis=1)       # distance between neighbours
    points = points[np.r_[True, step > 1e-6]]                           # always keep the first point (first True)
    if np.linalg.norm(points[0, :2] - points[-1, :2]) < 1e-6:           # last point = first point?
        points = points[:-1]                         # remove it: the curve is closed later

    # A periodic cubic spline gives a smooth curve without a corner where the end meets the start.
    loop = np.vstack([points[:, :2], points[:1, :2]])           #  0 instead:1 don't work don't know why exactly     # repeat the first point to close it
    spline, _ = splprep(loop.T, s=0, per=True)                          # s=0: pass through every point, .T because splprep wants one row per dimension
    position = np.linspace(0, 1, n_points, endpoint=False)              # 0 = start of the curve, 1 = end
    xy = np.array(splev(position, spline)).T                            # 4000 points, one row each .T to obtain one row per point, not per dimension
    return xy, points[:, 2].mean(), len(points)      # the points, the mean height, and the number of hand-made points


def to_tank_axes(xy):
    """Change from CT axes (+x = left, +y = back) to tank axes (+x = right, +y = front)."""
    xy = -xy                                    # both axes point the opposite way, so both signs change
    centre = Polygon(xy).centroid               # centre of area; it does not depend on where the points are
    return xy - [centre.x, centre.y]            # move the centre to (0, 0)


# ================================================================== radius and polygons
def radius(xy, phi=PHI):
    """Distance from the centre to the contour in each direction phi."""
    angle = np.arctan2(xy[:, 0], xy[:, 1])      # x first, then y: this makes 0 deg = +y = sternum
    distance = np.hypot(xy[:, 0], xy[:, 1])     # sqrt(x^2 + y^2)
    # The points are not exactly at the angles we want, so we interpolate between neighbours.
    # period: after 360 deg comes 0 deg. With it, np.interp also sorts the angles.
    return np.interp(phi, angle, distance, period=2 * np.pi)


def polygon(r):
    """Opposite of radius(): build a shapely polygon from the 720 radii."""
    # buffer(0) repairs small errors of the outline, for example lines that touch each other.
    return Polygon(np.c_[r * np.sin(PHI), r * np.cos(PHI)]).buffer(0)       


def mirror(r):
    """Exchange the left and right sides: the value at phi moves to -phi."""
    return np.roll(r[::-1], 1)                  # reverse the list, then put 0 deg in first place again


def symmetrise(r):
    """Average of both sides. The tank must be symmetric, but the baby is not."""
    return (r + mirror(r)) / 2                       # mean of the radius at phi and at -phi, for each direction


def shape_mismatch(reference, model):
    """Delta S in %: area where the two shapes do not overlap / area of the reference.
    This is the criterion of Grychtol et al. (2012). The limit is 4 %."""
    # symmetric_difference = the parts that belong to only one of the two shapes
    return 100 * reference.symmetric_difference(model).area / reference.area


def scale(poly, factor):
    """Make a polygon larger or smaller without moving its centre from (0, 0)."""
    # the same factor in x and y, so the shape does not change
    return affinity.scale(poly, factor, factor, origin=(0, 0))


def same_area(poly, area):
    """Scale a polygon to a given area, to compare only the shape and not the size."""
    return scale(poly, np.sqrt(area / poly.area))    # square root: area grows with length squared


def width_and_depth(xy):
    """Size of the contour from left to right and from back to front."""
    return np.ptp(xy[:, 0]), np.ptp(xy[:, 1])        # ptp = maximum - minimum


def depth_fraction_behind(xy, n=10):
    """Part of the depth that lies behind the widest line (0.5 = the widest line is in the middle).

    n = how many points of each side are averaged. A flat side has many points with almost the same x,
    so one point alone could be anywhere on it. n=1 takes only the outermost point."""
    order = np.argsort(xy[:, 0])                     # points sorted from the left side to the right side
    # mean y of both sides = height of the widest line
    y_widest = (xy[order[:n], 1].mean() + xy[order[-n:], 1].mean()) / 2
    return (y_widest - xy[:, 1].min()) / np.ptp(xy[:, 1])    # distance from the back to the widest line / total depth


# ================================================================== Fourier model
def fourier_coefficients(r):
    """a0 and c1..c8 of the model r(phi) = a0 * (1 + c1 cos(phi) + ... + c8 cos(8 phi)).

    a0 is the size (mm) and the c values are the shape (no units)."""
    r = symmetrise(r)                                # only cosines are used, and they are symmetric
    a0 = r.mean()                                    # mean radius
    # Fourier formula: twice the mean of r * cos(k phi) is the size of wave number k.
    waves = [2 * np.mean(r * np.cos(k * PHI)) for k in range(1, N_HARMONICS + 1)]
    return a0, np.array(waves) / a0                  # divided by a0: the shape no longer depends on the size


def unit_shape(c, phi=PHI):
    """Radius of the model for a0 = 1: add the waves to a circle of radius 1."""
    # enumerate(start=1) gives k = 1, 2, ... 8 together with c1, c2, ... c8
    return 1 + sum(ck * np.cos(k * phi) for k, ck in enumerate(c, start=1))


def mean_coefficients():
    """Mean c1..c8 of the three slices of the neonate. This is the final model."""
    all_c = []                                       # one list of c1..c8 for each slice
    for file in NEONATE.values():                    # repeat for the three slices
        xy, _, _ = read_curve(CURVES / file)         # the height and the number of points are not needed
        _, c = fourier_coefficients(radius(to_tank_axes(xy)))    # only the shape c is needed, not the size a0
        all_c.append(c)                              # keep it for the average
    return np.mean(all_c, axis=0)                    # axis=0: average c1 with c1, c2 with c2, ...


def tank_outline(perimeter=PERIMETER):
    """Outer outline of the tank for a given perimeter. Returns (polygon, a0)."""
    # Convex hull: a tight belt does not enter the hollow parts, so electrodes there would not touch it.
    hull = polygon(unit_shape(mean_coefficients())).convex_hull
    a0 = perimeter / hull.length                     # the perimeter grows in proportion to a0
    return scale(hull, a0), a0                       # real size in mm, and the size number a0


def predicted_circumference(weight_g):
    """Chest circumference in cm from the body weight in g (Seifnaraghi et al. 2022)."""
    return 18.3735 * np.log(0.0012 * weight_g + 2.1010)    # np.log is the natural logarithm (ln)


# ================================================================== saving results
def load_results():
    """All the numbers saved until now, or an empty dictionary the first time."""
    path = RESULTS / "all_results.json"              # one file for the numbers of all the steps
    # from text to dictionary; {} the first time, when there is no file
    return json.loads(path.read_text()) if path.exists() else {}


def save_results(section, values):
    """Save the numbers of one step in all_results.json, without touching the other steps."""
    data = load_results()                            # read what the other steps have saved
    data[section] = values                           # replace only this section
    ordered = dict(sorted(data.items()))             # sections in the order 1, 2, 3...
    # default=float: json does not know the number types of numpy, so they are converted.
    (RESULTS / "all_results.json").write_text(json.dumps(ordered, indent=2, default=float))
    print(json.dumps(values, indent=1, default=float))    # also show them on the screen


def save_table(filename, rows):
    """Save a list of dictionaries as a CSV table. The keys are the column names."""
    columns = list(dict.fromkeys(key for row in rows for key in row))   # all the keys, without repeating
    with open(RESULTS / filename, "w", newline="") as f:                # newline="" avoids empty lines in Windows
        writer = csv.DictWriter(f, columns)                             # a missing value is left empty
        writer.writeheader()                         # first line: names of the columns
        writer.writerows(rows)                       # one line for each dictionary


def save_columns(filename, header, data, fmt):
    """Save an array of numbers as CSV. fmt gives the decimals, for example "%.2f"."""
    # comments="": without it, numpy writes a "#" before the header.
    np.savetxt(RESULTS / filename, data, fmt=fmt, delimiter=",", header=header, comments="")


def save_figure(filename, **options):
    """Save the current figure and close it, so it does not stay in memory."""
    plt.tight_layout()                               # avoid labels that are cut or overlap
    plt.savefig(FIGURES / filename, **options)       # options: for example bbox_inches="tight"
    plt.close()                                      # free the memory of this figure


def closed(poly):
    """x and y of a polygon, ready for plt.plot(*closed(poly))."""
    return np.array(poly.exterior.coords).T          # shapely already repeats the first point at the end


def front_back_labels(ax, top, bottom):
    """Write "front" and "back" on a figure, so the orientation is always clear."""
    # label above the contour, centred at x = 0
    ax.text(0, top, "front (sternum)", ha="center", fontsize=9, color="#5F5E5A")
    # label below the contour; va="top": the text hangs down from this height
    ax.text(0, bottom, "back (spine)", ha="center", va="top", fontsize=9, color="#5F5E5A")
