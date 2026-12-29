"""
Step 2 - First model from the literature: superellipse made of two halves.
Shows why it was rejected. Input: belt-level curve of the neonate.
The front half has exponent n_front and the back half n_back; lam is the part of
the depth that lies behind the widest line.
"""
from scipy.optimize import differential_evolution, minimize

from eit_common import *

T = np.linspace(0, 2 * np.pi, 1440, endpoint=False)


def superellipse(width, depth, lam, n_front, n_back):
    c, s = np.cos(T), np.sin(T)
    n = np.where(s >= 0, n_front, n_back)
    b = np.where(s >= 0, (1 - lam) * depth, lam * depth)
    x = width / 2 * np.sign(c) * np.abs(c) ** (2 / n)
    y = b * np.sign(s) * np.abs(s) ** (2 / n)
    return Polygon(np.c_[x, y]).buffer(0)


xy = to_tank_axes(read_curve(CURVES / NEONATE["belt level"])[0])
ct = Polygon(xy)
r = radius(xy)
a0, c = fourier_coefficients(r)

# (a) literature values: depth/width 0.62, lam 0.5, n = 2 (front) and 3 (back).
#     Size from the weight regression. Best vertical position.
lit = superellipse(1, 0.62, 0.5, 2, 3)
lit = scale(lit, 10 * predicted_circumference(2800) / lit.length)
shifts = np.linspace(-15, 15, 301)
errors = [shape_mismatch(ct, affinity.translate(lit, 0, d)) for d in shifts]
lit = affinity.translate(lit, 0, shifts[int(np.argmin(errors))])


# (b) all parameters free: smallest possible mismatch with this family of curves.
def cost(p):
    w, d, lam, nf, nb, dx, dy = p
    if not (60 < w < 140 and 50 < d < 120 and 0.05 < lam < 0.95 and 1 < nf < 8 and 1 < nb < 8):
        return 100.0
    return shape_mismatch(ct, affinity.translate(superellipse(w, d, lam, nf, nb), dx, dy))


first = differential_evolution(cost, [(95, 120), (70, 95), (0.15, 0.85), (1.2, 6), (1.2, 6), (-4, 4), (-30, 25)],
                               seed=1, maxiter=200, tol=1e-6, popsize=10)
best = minimize(cost, first.x, method="Nelder-Mead", options=dict(maxiter=5000, xatol=1e-4, fatol=1e-6))
fit = affinity.translate(superellipse(*best.x[:5]), *best.x[5:])

own = polygon(a0 * unit_shape(c))
final = polygon(a0 * unit_shape(mean_coefficients()))
circle = same_area(Polygon(np.c_[np.cos(T), np.sin(T)]), ct.area)
results = dict(mismatch_with_CT_pct=dict(
    circle=round(shape_mismatch(ct, circle), 1),
    superellipse_literature=round(min(errors), 1),
    superellipse_fitted=round(best.fun, 1),
    fourier_mean_of_three_slices=round(shape_mismatch(ct, final), 1),
    fourier_this_slice_only=round(shape_mismatch(ct, own), 1)),
    fitted_parameters=dict(zip(["width_mm", "depth_mm", "lam", "n_front", "n_back"], [round(v, 2) for v in best.x[:5]])))
save_results("2_first_model", results)
print(json.dumps(results, indent=1))

fig, axes = plt.subplots(1, 3, figsize=(7.6, 3.0), sharey=True)
m = results["mismatch_with_CT_pct"]
for ax, (title, model, col) in zip(axes, [
        (f"Superellipse, literature values\nmismatch {m['superellipse_literature']} %", lit, ORANGE),
        (f"Superellipse, fitted\nmismatch {m['superellipse_fitted']} %", fit, PURPLE),
        (f"Fourier model, 8 harmonics\nmismatch {m['fourier_mean_of_three_slices']} %", final, GREEN)]):
    ax.fill(*closed(ct), color="0.83")
    ax.plot(*closed(model), color=col, lw=2)
    ax.text(0, 0, "grey: CT, belt level\nline: model", ha="center", va="center", fontsize=8.5)
    ax.set_aspect("equal"); ax.set_xlim(-63, 63); ax.set_ylim(-48, 48)
    ax.set_title(title, fontsize=9.5); ax.set_xlabel("x (mm)")
axes[0].set_ylabel("y (mm)")
plt.tight_layout(); plt.savefig(FIGURES / "fig_model_comparison.png"); plt.close()
