"""
Step 2 - First model from the literature: a superellipse made of two halves.

Input : belt-level curve of the neonate.
Output: mismatch of five models with the CT, and a figure with three of them.

WHY: this model was rejected, and this step shows the reason with numbers. Before the CT was
available, the shape came from published values. The front half has exponent n_front and the back
half n_back, because the back of a lying baby is flatter. lam is the part of the depth that lies
behind the widest line.
"""
import numpy as np                                   # numpy: calculations with lists of numbers
from scipy.optimize import differential_evolution, minimize    # two optimisers: global search and local search
from shapely import affinity                         # affinity: moves and scales polygons
from shapely.geometry import Polygon                 # Polygon: closed shape with area and perimeter

# constants and functions shared with the other steps
from eit_common import (CURVES, GREEN, NEONATE, ORANGE, PHI, PURPLE, closed, fourier_coefficients,
                        mean_coefficients, plt, polygon, predicted_circumference, radius, read_curve,
                        same_area, save_figure, save_results, scale, shape_mismatch, to_tank_axes, unit_shape)

T = np.linspace(0, 2 * np.pi, 1440, endpoint=False)      # the parameter that goes once around the curve


def superellipse(width, depth, lam, n_front, n_back):
    """Polygon of the two halves. n = 2 is an ellipse; a larger n is closer to a rectangle."""
    c, s = np.cos(T), np.sin(T)                      # cos goes from right to left, sin from front to back
    front = s >= 0                                       # True for the points of the front half
    n = np.where(front, n_front, n_back)                 # each half has its own exponent...
    b = np.where(front, (1 - lam) * depth, lam * depth)  # ...and its own depth
    # Equation of the superellipse. abs() and sign() are needed because a negative number
    # cannot be raised to a power with decimals.
    x = width / 2 * np.sign(c) * np.abs(c) ** (2 / n)
    y = b * np.sign(s) * np.abs(s) ** (2 / n)        # the same equation, with the depth of each half
    return Polygon(np.c_[x, y]).buffer(0)            # from points to a closed shape; buffer(0) repairs small errors


# ================================================================== the CT contour (reference)
# [0]: only the points; the height and the number of points are not needed
xy = to_tank_axes(read_curve(CURVES / NEONATE["belt level"])[0])
ct = Polygon(xy)                                     # the reference of all the comparisons in this step

# ================================================================== (a) superellipse with the values of the literature
# depth/width = 0.62, lam = 0.5, n = 2 (front) and 3 (back). The size comes from the weight.
literature = superellipse(1, 0.62, 0.5, 2, 3)
literature = scale(literature, 10 * predicted_circumference(2800) / literature.length)    # 10: cm to mm
# Its centre is not at the same height as the centre of the CT. We try 301 vertical positions and keep
# the best one, so the model is not punished for its position, only for its shape.
shifted = [affinity.translate(literature, 0, d) for d in np.linspace(-15, 15, 301)]
literature = min(shifted, key=lambda shape: shape_mismatch(ct, shape))    # keep the position with the smallest mismatch


# ================================================================== (b) superellipse with all the parameters free
def cost(p):
    """Number that the optimiser makes as small as possible: the mismatch with the CT."""
    width, depth, lam, n_front, n_back, dx, dy = p    # the optimiser gives one list; here each value gets its name
    # build the shape, move it by (dx, dy) and compare it with the CT
    return shape_mismatch(ct, affinity.translate(superellipse(width, depth, lam, n_front, n_back), dx, dy))


# Two searches, because one is not enough. A local search alone depends on where it starts: from most of
# the starting points that we tried it stops at 8.2 %, which is not the best solution. So first a global
# search looks everywhere, then a local search refines its result.
limits = [(95, 120), (70, 95), (0.15, 0.85), (1.2, 6), (1.2, 6), (-4, 4), (-30, 25)]
rough = differential_evolution(cost, limits, seed=1, maxiter=200, tol=1e-6, popsize=10,    # seed: same result every time
                               polish=False)             # no refinement here: the next line does it
# limits of width, depth, lam, n_front, n_back, dx, dy; None = no limit
wide_limits = [(60, 140), (50, 120), (0.05, 0.95), (1, 8), (1, 8), (None, None), (None, None)]
# local search: starts at the rough solution. xatol, fatol = how small the last changes must be
best = minimize(cost, rough.x, method="Nelder-Mead", bounds=wide_limits,
                options=dict(maxiter=5000, xatol=1e-4, fatol=1e-6))
fitted = affinity.translate(superellipse(*best.x[:5]), *best.x[5:])    # 5 shape values, then dx and dy

# ================================================================== (c) Fourier models and circle, for comparison
a0, c = fourier_coefficients(radius(xy))             # size and shape of this slice
fourier_own = polygon(a0 * unit_shape(c))                      # coefficients of this slice only
fourier_final = polygon(a0 * unit_shape(mean_coefficients()))  # mean of the three slices: the model we use
circle = same_area(polygon(np.ones(len(PHI))), ct.area)        # the simplest tank: the same radius everywhere

# ================================================================== save the numbers
mismatch = dict(
    circle=round(shape_mismatch(ct, circle), 1),
    superellipse_literature=round(shape_mismatch(ct, literature), 1),
    superellipse_fitted=round(best.fun, 1),                    # .fun = smallest cost that was found
    fourier_mean_of_three_slices=round(shape_mismatch(ct, fourier_final), 1),
    fourier_this_slice_only=round(shape_mismatch(ct, fourier_own), 1))
parameter_names = ["width_mm", "depth_mm", "lam", "n_front", "n_back"]    # names of the first five values of best.x
# zip joins each name with its value; dx and dy are not saved, because they are only a position
save_results("2_first_model", dict(
    mismatch_with_CT_pct=mismatch,
    fitted_parameters={name: round(value, 2) for name, value in zip(parameter_names, best.x)}))

# ================================================================== figure
# for each panel: title, name of the result, shape and colour
panels = [("Superellipse, literature values", "superellipse_literature", literature, ORANGE),
          ("Superellipse, fitted", "superellipse_fitted", fitted, PURPLE),
          ("Fourier model, 8 harmonics", "fourier_mean_of_three_slices", fourier_final, GREEN)]
fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.0), sharey=True)    # three panels in one row, with the same y axis
for ax, (title, key, model, colour) in zip(axes, panels):    # one model in each panel
    ax.fill(*closed(ct), color="0.83")                         # the CT in grey, the same in the three panels
    ax.plot(*closed(model), color=colour, lw=2)      # the model as a line over the grey CT
    # explanation in the empty centre of the contour
    ax.text(0, 0, "grey: CT, belt level\nline: model", ha="center", va="center", fontsize=8.5)
    ax.set_aspect("equal")                           # 1 mm in x = 1 mm in y, so the shape is real
    ax.set_xlim(-63, 63)                             # the same limits in the three panels, so the sizes can be compared
    ax.set_ylim(-48, 48)                             # the same for y
    # title with the mismatch that was calculated above
    ax.set_title(f"{title}\nmismatch {mismatch[key]} %", fontsize=9.5)
    ax.set_xlabel("x (mm)")                          # name of the x axis
axes[0].set_ylabel("y (mm)")                         # only on the first panel, because all share the y axis
save_figure("fig_model_comparison.png")              # Figure 2 of the report
