"""
Step 3 - Comparison with other thoraces.
Two infants of the public collection Pediatric-CT-SEG (curves traced by hand at the
5th rib) and the ICRP 143 newborn reference phantom (4th intercostal space).

The ICRP phantom is optional because the file is not ours. Download the electronic
supplement of ICRP Publication 143 and run:
    python 03_other_thoraces.py --icrp path/to/sj-zip-1-ani-49-1.zip
Without it, only the two infants are analysed.
"""
import argparse
import csv
import zipfile

from scipy import ndimage as nd

from eit_common import *

parser = argparse.ArgumentParser()
parser.add_argument("--icrp", help="zip file of the ICRP 143 supplement")
args = parser.parse_args()

unit = polygon(unit_shape(mean_coefficients()))
belt = polygon(radius(to_tank_axes(read_curve(CURVES / NEONATE["belt level"])[0])))


def describe(name, level, xy, points=""):
    p, r = Polygon(xy), radius(xy)
    a0, c = fourier_coefficients(r)
    o = np.argsort(xy[:, 0])
    y_widest = (xy[o[:10], 1].mean() + xy[o[-10:], 1].mean()) / 2
    w, d = np.ptp(xy[:, 0]), np.ptp(xy[:, 1])
    return dict(subject=name, level=level, points=points, perimeter_mm=round(p.length), area_mm2=round(p.area),
                depth_width=round(d / w, 2), depth_fraction_behind=round((y_widest - xy[:, 1].min()) / d, 2),
                mismatch_with_symmetrised_pct=round(shape_mismatch(polygon(r), polygon(symmetrise(r))), 1),
                own_8_harmonics_pct=round(shape_mismatch(polygon(r), polygon(a0 * unit_shape(c))), 1),
                our_model_same_area_pct=round(shape_mismatch(polygon(r), same_area(unit, polygon(r).area)), 1))


table, shapes, results = [], {"Neonate, 2.8 kg": (belt, "black")}, {}
xy, _, n = read_curve(CURVES / NEONATE["belt level"])
table.append(describe("Neonate, 2.8 kg", "4th intercostal space", to_tank_axes(xy), n))

# ---------------------------------------------------------------- the two infants
with open(ROOT / "03_data" / "infant_scans_metadata.csv") as f:
    meta = {row["patient"][-3:]: row for row in csv.DictReader(f)}
for pid, col in [("356", BLUE), ("357", ORANGE)]:
    lps, _, n = read_curve(CURVES / f"infant_{pid}_5th_rib.mrk.json")
    m = meta[pid]
    # check that the curve really belongs to this scan: it must lie inside its image field
    inside = (float(m["image_x_min_mm"]) <= lps[:, 0].min() and lps[:, 0].max() <= float(m["image_x_max_mm"]) and
              float(m["image_y_min_mm"]) <= lps[:, 1].min() and lps[:, 1].max() <= float(m["image_y_max_mm"]))
    assert inside, f"the curve does not fit in the image field of scan {pid}"
    xy = to_tank_axes(lps)
    kg = float(m["weight_kg"])
    row = describe(f"Infant {pid}, {kg} kg", "5th rib", xy, n)
    row["measured_circumference_cm"] = round(Polygon(xy).length / 10, 1)
    row["predicted_circumference_cm"] = round(predicted_circumference(1000 * kg), 1)
    table.append(row)
    shapes[row["subject"]] = (polygon(radius(xy)), col)

# ---------------------------------------------------------------- ICRP newborn phantom
if args.icrp:
    from skimage import measure
    VOXEL = 0.663                                                  # mm; z goes from feet to head
    RIBS, LUNG_L, LUNG_R, HEART = [43, 44], [96, 97], [98, 99], [87, 88]
    ARMS = [11, *range(13, 24), 59, 104, 108, 118, 124]           # tissues of the arms
    with zipfile.ZipFile(args.icrp) as z:
        name = next(n for n in z.namelist() if n.endswith("00F_binary.dat"))
        body = np.frombuffer(z.read(name), dtype=np.uint8).reshape(716, 211, 345)
    labels, n = nd.label(np.isin(body, RIBS), structure=np.ones((3, 3, 3)))
    ribs = []
    for i, box in enumerate(nd.find_objects(labels), start=1):
        v = np.argwhere(labels[box] == i) + [b.start for b in box]
        front_end = v[v[:, 1] <= v[:, 1].min() + 4]
        ribs.append((v[:, 0].max(), front_end[:, 0].mean()))
    ribs.sort(reverse=True)                                        # from the 1st pair downwards
    front = [np.mean([ribs[2 * i][1], ribs[2 * i + 1][1]]) for i in range(12)]
    z4 = int(round((front[3] + front[4]) / 2))                     # between ribs 4 and 5

    def section(z):
        s = body[z]
        lab, _ = nd.label((s > 0) & ~np.isin(s, ARMS))
        thorax = nd.binary_fill_holes(lab == np.argmax(np.bincount(lab.ravel())[1:]) + 1)
        pct = lambda ids: round(100 * (np.isin(s, ids) & thorax).sum() / thorax.sum(), 1)
        return thorax, dict(lungs=pct(LUNG_L + LUNG_R), right=pct(LUNG_R), left=pct(LUNG_L), heart=pct(HEART))

    thorax, _ = section(z4)
    smooth = nd.gaussian_filter(np.pad(thorax, 3).astype(float), 0.7)
    c = max(measure.find_contours(smooth, 0.5), key=len)[:-1] * VOXEL
    xy = np.c_[-c[:, 1], -c[:, 0]]
    xy = xy - np.array(Polygon(xy).centroid.coords[0])
    table.append(describe("ICRP newborn phantom, 3.5 kg", "4th intercostal space", xy))
    shapes["ICRP newborn phantom"] = (polygon(radius(xy)), PURPLE)
    zl = np.where(np.isin(body, LUNG_L + LUNG_R).any(axis=(1, 2)))[0]
    ml = lambda ids: round(np.isin(body, ids).sum() * VOXEL ** 3 / 1000, 1)
    results["icrp_lungs"] = dict(
        section_pct={f"{round(dz * VOXEL, 1):+} mm": section(z4 + dz)[1] for dz in (8, 0, -8)},
        lung_height_mm=round((zl.max() - zl.min() + 1) * VOXEL),
        apex_above_slice_mm=round((zl.max() - z4 + 0.5) * VOXEL), base_below_slice_mm=round((z4 - zl.min() + 0.5) * VOXEL),
        volume_ml=dict(right=ml(LUNG_R), left=ml(LUNG_L), total=ml(LUNG_L + LUNG_R)))

keys = list(dict.fromkeys(k for row in table for k in row))
with open(RESULTS / "thorax_comparison.csv", "w", newline="") as f:
    w = csv.DictWriter(f, keys); w.writeheader(); w.writerows(table)
results["subjects"] = table
save_results("3_other_thoraces", results)
print(json.dumps(results, indent=1))

fig, ax = plt.subplots(figsize=(6.6, 5.4))
for name, (p, col) in shapes.items():
    ax.plot(*closed(same_area(p, belt.area)), color=col, lw=2.4 if col == "black" else 1.6, label=name)
ax.set_aspect("equal"); ax.set_xlabel("x (mm), all contours scaled to the same area"); ax.set_ylabel("y (mm)")
ax.set_ylim(-62, 62); front_back_labels(ax, 52, -52); ax.legend(loc="center", fontsize=9)
plt.tight_layout(); plt.savefig(FIGURES / "fig_other_thoraces.png"); plt.close()
