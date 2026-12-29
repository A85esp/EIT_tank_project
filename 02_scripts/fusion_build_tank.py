"""
Builds the neonatal EIT tank in Autodesk Fusion (mm, Y axis upwards).

How to run it: Utilities > Add-Ins > Scripts and Add-Ins > create a new Python script, paste this
file into it and run it in an empty design.

It creates:
  - User parameters: wall_t, wall_h, z_electrodes, h_water, base_t, lid_t.
  - Component "Wall": one continuous 2 mm wall, convex outline with a perimeter of 310 mm.
  - Components "Base" and "Lid" (5 mm).
  - Component "References": electrode plane, 32 drilling axes and lung outlines.
  - Component "Electrode marks (do not make)": 32 cylinders of 3.2 mm at the position of each hole.
Axes: sternum towards +Z, right side of the baby towards -X, height along +Y.
The outline is a spline with fixed points: the parameters change the heights and the thickness of
base and lid, but not the outline. DATA is written by 06_tank_design.py.
"""
import adsk.core, adsk.fusion, json

DATA = json.loads(r'''{"outline": [[-0.002, 41.529], [2.581, 41.529], [5.165, 41.529], [7.748, 41.529], [10.331, 41.529], [12.915, 41.529], [15.498, 41.529], [18.081, 41.529], [20.664, 41.516], [23.24, 41.329], [25.787, 40.901], [28.274, 40.208], [30.665, 39.234], [32.917, 37.972], [34.987, 36.43], [36.835, 34.628], [38.431, 32.599], [39.76, 30.386], [40.825, 28.033], [41.65, 25.586], [42.411, 23.117], [43.171, 20.648], [43.932, 18.18], [44.693, 15.711], [45.454, 13.242], [46.214, 10.773], [46.975, 8.304], [47.736, 5.836], [48.496, 3.367], [49.257, 0.898], [50.018, -1.571], [50.779, -4.04], [51.539, -6.508], [52.273, -8.985], [52.796, -11.513], [53.024, -14.085], [52.905, -16.663], [52.398, -19.194], [51.498, -21.612], [50.229, -23.859], [48.641, -25.894], [46.795, -27.699], [44.754, -29.281], [42.571, -30.66], [40.285, -31.863], [37.929, -32.919], [35.522, -33.859], [33.083, -34.71], [30.622, -35.493], [28.144, -36.224], [25.651, -36.903], [23.143, -37.52], [20.615, -38.051], [18.066, -38.469], [15.498, -38.749], [12.919, -38.883], [10.335, -38.898], [7.752, -38.898], [5.169, -38.898], [2.585, -38.898], [0.002, -38.898], [-2.581, -38.898], [-5.165, -38.898], [-7.748, -38.898], [-10.331, -38.898], [-12.914, -38.883], [-15.494, -38.749], [-18.062, -38.469], [-20.611, -38.052], [-23.139, -37.521], [-25.647, -36.904], [-28.14, -36.225], [-30.618, -35.495], [-33.079, -34.711], [-35.518, -33.861], [-37.925, -32.921], [-40.282, -31.865], [-42.567, -30.662], [-44.751, -29.283], [-46.792, -27.701], [-48.638, -25.897], [-50.227, -23.863], [-51.496, -21.616], [-52.397, -19.198], [-52.904, -16.667], [-53.025, -14.089], [-52.797, -11.518], [-52.274, -8.989], [-51.54, -6.512], [-50.78, -4.044], [-50.019, -1.575], [-49.258, 0.894], [-48.498, 3.363], [-47.737, 5.832], [-46.976, 8.3], [-46.216, 10.769], [-45.455, 13.238], [-44.694, 15.707], [-43.933, 18.176], [-43.173, 20.644], [-42.412, 23.113], [-41.651, 25.582], [-40.826, 28.029], [-39.762, 30.382], [-38.434, 32.595], [-36.838, 34.625], [-34.99, 36.427], [-32.921, 37.97], [-30.669, 39.232], [-28.278, 40.206], [-25.791, 40.9], [-23.244, 41.329], [-20.669, 41.516], [-18.085, 41.529], [-15.502, 41.529], [-12.919, 41.529], [-10.335, 41.529], [-7.752, 41.529], [-5.169, 41.529], [-2.585, 41.529]], "electrodes": [[1.0, -0.0, 41.53, -0.0, 1.0], [2.0, 9.69, 41.53, -0.0, 1.0], [3.0, 19.37, 41.53, 0.0033, 1.0], [4.0, 28.88, 39.99, 0.3493, 0.937], [5.0, 36.84, 34.63, 0.7439, 0.6683], [6.0, 41.46, 26.2, 0.953, 0.303], [7.0, 44.31, 16.95, 0.9557, 0.2945], [8.0, 47.17, 7.69, 0.9557, 0.2945], [9.0, 50.02, -1.57, 0.9557, 0.2945], [10.0, 52.69, -10.88, 0.9843, 0.1765], [11.0, 52.0, -20.42, 0.9373, -0.3484], [12.0, 46.3, -28.11, 0.6337, -0.7736], [13.0, 37.93, -32.92, 0.3848, -0.923], [14.0, 28.76, -36.05, 0.278, -0.9606], [15.0, 19.34, -38.28, 0.1618, -0.9868], [16.0, 9.69, -38.9, -0.0, -1.0], [17.0, 0.0, -38.9, 0.0, -1.0], [18.0, -9.69, -38.9, -0.0, -1.0], [19.0, -19.34, -38.28, -0.1617, -0.9868], [20.0, -28.76, -36.05, -0.278, -0.9606], [21.0, -37.92, -32.92, -0.3848, -0.923], [22.0, -46.3, -28.12, -0.6336, -0.7737], [23.0, -52.0, -20.43, -0.9373, -0.3486], [24.0, -52.69, -10.88, -0.9843, 0.1763], [25.0, -50.02, -1.57, -0.9557, 0.2945], [26.0, -47.17, 7.68, -0.9557, 0.2945], [27.0, -44.31, 16.94, -0.9557, 0.2945], [28.0, -41.46, 26.2, -0.953, 0.3029], [29.0, -36.84, 34.62, -0.744, 0.6682], [30.0, -28.89, 39.99, -0.3495, 0.9369], [31.0, -19.38, 41.53, -0.0034, 1.0], [32.0, -9.69, 41.53, -0.0, 1.0]], "lungs": {"right": [[18.59, -24.22], [15.99, -23.18], [12.61, -23.18], [11.7, -22.01], [11.44, -19.92], [8.18, -17.72], [4.67, -13.68], [4.67, -12.13], [8.84, -9.53], [12.22, -5.89], [12.61, -3.94], [14.16, -3.94], [14.82, -4.84], [14.56, -9.79], [15.47, -10.69], [16.76, -10.69], [17.68, -9.53], [16.37, -5.89], [17.94, -1.21], [16.37, 1.91], [16.12, 4.0], [12.74, 5.55], [13.0, 7.12], [16.63, 11.01], [17.68, 15.44], [17.15, 18.56], [16.5, 19.46], [8.44, 23.36], [6.24, 25.31], [6.24, 26.61], [11.57, 30.12], [18.07, 32.98], [22.74, 34.28], [26.65, 34.28], [31.06, 32.72], [33.02, 30.78], [34.05, 28.17], [34.05, 24.8], [36.66, 16.73], [36.66, 7.63], [35.62, -4.33], [33.8, -12.13], [31.71, -14.47], [29.38, -18.63], [25.6, -22.65]], "left": [[-17.81, -21.1], [-22.75, -20.06], [-25.09, -17.2], [-28.86, -14.99], [-33.03, -6.15], [-33.55, 3.74], [-32.5, 11.53], [-30.95, 16.99], [-29.12, 21.42], [-24.45, 28.69], [-23.92, 31.29], [-19.89, 34.02], [-16.25, 34.28], [-11.31, 33.25], [-10.66, 32.33], [-10.66, 30.52], [-12.36, 29.08], [-15.48, 28.3], [-20.02, 25.06], [-22.88, 17.51], [-22.11, 13.35], [-22.62, 10.24], [-20.02, 6.07], [-17.42, 3.74], [-17.42, 2.69], [-20.28, -0.17], [-19.76, -2.51], [-20.8, -4.07], [-20.8, -5.63], [-19.89, -6.54], [-17.03, -6.02], [-14.95, -7.83], [-12.36, -7.32], [-10.92, -9.53], [-8.32, -11.61], [-7.8, -14.73], [-9.76, -16.67], [-13.39, -17.98], [-15.48, -20.84]]}}''')

def P(xt, yt, h=0.0):
    # tank (mm): xt = right side, yt = sternum, h = height -> model (cm), Y upwards, sternum towards +Z
    return adsk.core.Point3D.create(-xt/10.0, h/10.0, yt/10.0)

def V(s):
    return adsk.core.ValueInput.createByString(s)

def contour_sketch(comp, name, offset=False):
    sk = comp.sketches.add(comp.xZConstructionPlane)
    sk.name = name
    pts = adsk.core.ObjectCollection.create()
    for x, y in DATA['outline']:
        pts.add(sk.modelToSketchSpace(P(x, y)))
    sp = sk.sketchCurves.sketchFittedSplines.add(pts)
    sp.isClosed = True
    if offset:
        col = adsk.core.ObjectCollection.create(); col.add(sp)
        sk.offset(col, sk.modelToSketchSpace(P(0, 0)), comp.parentDesign.userParameters.itemByName('wall_t').value)
    return sk

def prof(sk, loops):
    best = None
    for p in sk.profiles:
        if p.profileLoops.count == loops:
            if best is None or p.areaProperties().area > best.areaProperties().area:
                best = p
    return best

def extrude(comp, profile, start, length, name):
    ex = comp.features.extrudeFeatures
    inp = ex.createInput(profile, adsk.fusion.FeatureOperations.NewBodyFeatureOperation)
    inp.setOneSideExtent(adsk.fusion.DistanceExtentDefinition.create(V(length)), adsk.fusion.ExtentDirections.PositiveExtentDirection)
    if start != '0 mm':
        inp.startExtent = adsk.fusion.OffsetStartDefinition.create(V(start))
    f = ex.add(inp)
    b = f.bodies.item(0); b.name = name
    return b

def new_comp(root, name):
    occ = root.occurrences.addNewComponent(adsk.core.Matrix3D.create())
    occ.component.name = name
    return occ.component

def run(_context: str):
    app = adsk.core.Application.get()
    des = adsk.fusion.Design.cast(app.activeProduct)
    root = des.rootComponent
    up = des.userParameters
    for n, v, c in [('wall_t', '2 mm', 'Wall thickness'), ('wall_h', '130 mm', 'Wall height'),
                    ('z_electrodes', '55 mm', 'Electrode plane'), ('h_water', '110 mm', 'Water level'),
                    ('base_t', '5 mm', 'Base thickness'), ('lid_t', '5 mm', 'Lid thickness')]:
        if up.itemByName(n) is None:
            up.add(n, V(v), 'mm', c)

    wall = new_comp(root, 'Wall')
    sk = contour_sketch(wall, 'Outline wall', offset=True)
    extrude(wall, prof(sk, 2), '0 mm', 'wall_h', 'Wall')
    cp = wall.constructionPlanes.createInput(); cp.setByOffset(wall.xZConstructionPlane, V('h_water'))
    pa = wall.constructionPlanes.add(cp); pa.name = 'Water level (overflow)'

    ref = new_comp(root, 'References')
    cp = ref.constructionPlanes.createInput(); cp.setByOffset(ref.xZConstructionPlane, V('z_electrodes'))
    pe = ref.constructionPlanes.add(cp); pe.name = 'Electrode plane'
    ske = ref.sketches.add(pe); ske.name = 'Electrodes 32 (axes)'
    h = up.itemByName('z_electrodes').value * 10.0
    for n, x, y, nx, ny in DATA['electrodes']:
        ske.sketchPoints.add(ske.modelToSketchSpace(P(x, y, h)))
        a = ske.modelToSketchSpace(P(x + 3*nx, y + 3*ny, h)); b = ske.modelToSketchSpace(P(x - 4*nx, y - 4*ny, h))
        ske.sketchCurves.sketchLines.addByTwoPoints(a, b).isConstruction = True
    skp = ref.sketches.add(pe); skp.name = 'Lungs (reference)'
    for k, pts in DATA['lungs'].items():
        col = adsk.core.ObjectCollection.create()
        for x, y in pts:
            col.add(skp.modelToSketchSpace(P(x, y, h)))
        skp.sketchCurves.sketchFittedSplines.add(col).isClosed = True

    ba = new_comp(root, 'Base')
    skb = contour_sketch(ba, 'Outline base')
    fb = ba.features.extrudeFeatures
    inp = fb.createInput(prof(skb, 1), adsk.fusion.FeatureOperations.NewBodyFeatureOperation)
    inp.setOneSideExtent(adsk.fusion.DistanceExtentDefinition.create(V('base_t')), adsk.fusion.ExtentDirections.NegativeExtentDirection)
    fb.add(inp).bodies.item(0).name = 'Base'
    ta = new_comp(root, 'Lid')
    skt = contour_sketch(ta, 'Outline lid')
    extrude(ta, prof(skt, 1), 'wall_h', 'lid_t', 'Lid')

    mk = new_comp(root, 'Electrode marks (do not make)')
    tb = adsk.fusion.TemporaryBRepManager.get()
    bf = mk.features.baseFeatures.add(); bf.startEdit()
    for n, x, y, nx, ny in DATA['electrodes']:
        cyl = tb.createCylinderOrCone(P(x + 3*nx, y + 3*ny, h), 0.16, P(x - 5*nx, y - 5*ny, h), 0.16)
        mk.bRepBodies.add(cyl, bf).name = 'E%02d' % int(n)
    bf.finishEdit()

    lib = app.materialLibraries.item(0)
    def look(name_part, bodies):
        for i in range(lib.appearances.count):
            a0 = lib.appearances.item(i)
            if name_part in a0.name:
                a = des.appearances.itemByName(a0.name) or des.appearances.addByCopy(a0, a0.name)
                for b in bodies: b.appearance = a
                return
    for name in ('(rojo)', '(Red)'):                       # appearance names in Spanish and English
        look(name, list(mk.bRepBodies))
    for name in ('(claro)', '(Clear)'):
        look(name, list(wall.bRepBodies) + list(ba.bRepBodies) + list(ta.bRepBodies))
    for o in root.occurrences:
        for pl in o.component.constructionPlanes: pl.isLightBulbOn = False
        for s in o.component.sketches:
            if s.name.startswith('Outline') or s.name.startswith('Electrodes'): s.isVisible = False
    app.activeViewport.fit()
    app.userInterface.messageBox('Tank created')
