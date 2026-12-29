"""
Shared functions for all the scripts of the neonatal EIT tank project.

Axes used for the tank (mm): origin = centroid of the thorax section,
+y = sternum (front), +x = right side of the baby, seen from above (from the head).
Angle phi: 0 deg = sternum, 90 deg = right side, 180 deg = spine.
"""
import json
from pathlib import Path

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np
from scipy.interpolate import splev, splprep
from shapely import affinity
from shapely.geometry import Polygon

ROOT = Path(__file__).resolve().parent.parent
CURVES = ROOT / "03_data" / "curves"
RESULTS = ROOT / "04_results"
FIGURES = RESULTS / "figures"
FIGURES.mkdir(parents=True, exist_ok=True)

NEONATE = {                       # skin curves of the 2.8 kg neonate
    "5 mm below belt": "neonate_CC_5_5mm_below_belt.mrk.json",
    "belt level": "neonate_CC_4_belt.mrk.json",
    "5 mm above belt": "neonate_CC_6_5mm_above_belt.mrk.json",
}
N_HARMONICS = 8
PERIMETER = 310.0                 # mm, chest circumference given with the CT
N_ELECTRODES = 32
WALL = 2.0                        # mm, wall thickness

# 720 directions, one every 0.5 degrees. phi is measured from the sternum.
PHI = np.linspace(0, 2 * np.pi, 720, endpoint=False)

GREEN, BLUE, ORANGE, GREY, PURPLE = "#1D9E75", "#378ADD", "#D85A30", "#888780", "#534AB7"
plt.rcParams.update({"font.size": 10, "axes.spines.top": False, "axes.spines.right": False,
                     "legend.frameon": False, "savefig.dpi": 200})


# ------------------------------------------------------------------ curves
def read_curve(path, n_points=4000):
    """Read a closed curve from 3D Slicer (.mrk.json, LPS coordinates) and smooth it
    with a periodic cubic spline. Returns (x, y) in LPS mm, slice height S and the
    number of points that were placed by hand."""
    markup = json.loads(Path(path).read_text())["markups"][0]
    assert markup["coordinateSystem"] == "LPS"
    p = np.array([c["position"] for c in markup["controlPoints"]])
    step = np.hypot(*np.diff(p[:, :2], axis=0).T)
    p = p[np.r_[True, step > 1e-6]]                      # remove double clicks
    if np.hypot(*(p[0, :2] - p[-1, :2])) < 1e-6:
        p = p[:-1]
    closed = np.vstack([p[:, :2], p[:1, :2]])
    tck, _ = splprep(closed.T, s=0, per=True)
    xy = np.array(splev(np.linspace(0, 1, n_points, endpoint=False), tck)).T
    return xy, p[:, 2].mean(), len(p)


def to_tank_axes(xy):
    """LPS (x to the left, y to the back) -> tank axes (x to the right, y to the front),
    with the origin at the centroid."""
    q = np.c_[-xy[:, 0], -xy[:, 1]]
    c = Polygon(q).centroid
    return q - [c.x, c.y]


# ------------------------------------------------------------------ radius and polygons
def radius(xy):
    """Distance from the centroid to the contour in the 720 directions PHI."""
    ang = np.arctan2(xy[:, 0], xy[:, 1])
    o = np.argsort(ang)
    return np.interp(PHI, ang[o], np.hypot(*xy.T)[o], period=2 * np.pi)


def polygon(r, phi=PHI):
    return Polygon(np.c_[r * np.sin(phi), r * np.cos(phi)]).buffer(0)


def symmetrise(r):
    """Average of each side with its mirror image: r(phi) and r(-phi)."""
    return (r + np.interp(-PHI, PHI, r, period=2 * np.pi)) / 2


def mirror(r):
    return np.interp(-PHI, PHI, r, period=2 * np.pi)


def shape_mismatch(reference, model):
    """Delta S in %: area of the symmetric difference / area of the reference."""
    return 100 * reference.symmetric_difference(model).area / reference.area


def scale(poly, factor):
    return affinity.scale(poly, factor, factor, origin=(0, 0))


def same_area(poly, area):
    return scale(poly, np.sqrt(area / poly.area))


# ------------------------------------------------------------------ Fourier model
def fourier_coefficients(r):
    """a0 and c1..c8 of the symmetrised radius: r = a0 (1 + sum ck cos(k phi))."""
    rs = symmetrise(r)
    a0 = rs.mean()
    c = np.array([2 * np.mean(rs * np.cos(k * PHI)) for k in range(1, N_HARMONICS + 1)]) / a0
    return a0, c


def unit_shape(c, phi=PHI):
    return 1 + sum(ck * np.cos(k * phi) for k, ck in enumerate(c, start=1))


def mean_coefficients():
    """Mean c1..c8 of the three slices of the neonate (this is the final model)."""
    return np.mean([fourier_coefficients(radius(to_tank_axes(read_curve(CURVES / f)[0])))[1]
                    for f in NEONATE.values()], axis=0)


def tank_outline(perimeter=PERIMETER):
    """Convex hull of the Fourier model scaled to the given perimeter. Returns (polygon, a0)."""
    hull = polygon(unit_shape(mean_coefficients())).convex_hull
    a0 = perimeter / hull.length
    return scale(hull, a0), a0


def predicted_circumference(weight_g):
    """Chest circumference in cm from body weight (Seifnaraghi et al. 2022)."""
    return 18.3735 * np.log(0.0012 * weight_g + 2.1010)


def predicted_weight(circumference_cm):
    return (np.exp(circumference_cm / 18.3735) - 2.1010) / 0.0012


# ------------------------------------------------------------------ output
def save_results(section, values):
    """Add the numbers of one script to 04_results/all_results.json."""
    path = RESULTS / "all_results.json"
    data = json.loads(path.read_text()) if path.exists() else {}
    data[section] = values
    path.write_text(json.dumps(dict(sorted(data.items())), indent=2, default=float))


def closed(poly):
    return np.array(poly.exterior.coords).T


def front_back_labels(ax, top, bottom):
    ax.text(0, top, "front (sternum)", ha="center", fontsize=9, color="#5F5E5A")
    ax.text(0, bottom, "back (spine)", ha="center", va="top", fontsize=9, color="#5F5E5A")
