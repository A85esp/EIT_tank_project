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
# Words of the Fusion API used below:
#   component = a part of the tank    sketch = a 2D drawing    profile = a closed area of a sketch
#   extrude = give height to a profile    body = the 3D result    occurrence = a component placed in the design
# adsk.core and adsk.fusion exist only inside Fusion, so this file does not run in a normal Python.
import adsk.core, adsk.fusion, json

# All the geometry, in mm: outline (x, y), electrodes (number, x, y, normal_x, normal_y) and lungs (x, y).
# It is inside this file because the script is pasted into Fusion. Do not edit this line by hand:
# 06_tank_design.py writes it again every time.
DATA = json.loads(r'''{"outline": [[-0.002, 41.529], [2.581, 41.529], [5.165, 41.529], [7.748, 41.529], [10.331, 41.529], [12.915, 41.529], [15.498, 41.529], [18.081, 41.529], [20.664, 41.516], [23.24, 41.329], [25.787, 40.901], [28.274, 40.208], [30.665, 39.234], [32.917, 37.972], [34.987, 36.43], [36.835, 34.628], [38.431, 32.599], [39.76, 30.386], [40.825, 28.033], [41.65, 25.586], [42.411, 23.117], [43.171, 20.648], [43.932, 18.18], [44.693, 15.711], [45.454, 13.242], [46.214, 10.773], [46.975, 8.304], [47.736, 5.836], [48.496, 3.367], [49.257, 0.898], [50.018, -1.571], [50.779, -4.04], [51.539, -6.508], [52.273, -8.985], [52.796, -11.513], [53.024, -14.085], [52.905, -16.663], [52.398, -19.194], [51.498, -21.612], [50.229, -23.859], [48.641, -25.894], [46.795, -27.699], [44.754, -29.281], [42.571, -30.66], [40.285, -31.863], [37.929, -32.919], [35.522, -33.859], [33.083, -34.71], [30.622, -35.493], [28.144, -36.224], [25.651, -36.903], [23.143, -37.52], [20.615, -38.051], [18.066, -38.469], [15.498, -38.749], [12.919, -38.883], [10.335, -38.898], [7.752, -38.898], [5.169, -38.898], [2.585, -38.898], [0.002, -38.898], [-2.581, -38.898], [-5.165, -38.898], [-7.748, -38.898], [-10.331, -38.898], [-12.914, -38.883], [-15.494, -38.749], [-18.062, -38.469], [-20.611, -38.052], [-23.139, -37.521], [-25.647, -36.904], [-28.14, -36.225], [-30.618, -35.495], [-33.079, -34.711], [-35.518, -33.861], [-37.925, -32.921], [-40.282, -31.865], [-42.567, -30.662], [-44.751, -29.283], [-46.792, -27.701], [-48.638, -25.897], [-50.227, -23.863], [-51.496, -21.616], [-52.397, -19.198], [-52.904, -16.667], [-53.025, -14.089], [-52.797, -11.518], [-52.274, -8.989], [-51.54, -6.512], [-50.78, -4.044], [-50.019, -1.575], [-49.258, 0.894], [-48.498, 3.363], [-47.737, 5.832], [-46.976, 8.3], [-46.216, 10.769], [-45.455, 13.238], [-44.694, 15.707], [-43.933, 18.176], [-43.173, 20.644], [-42.412, 23.113], [-41.651, 25.582], [-40.826, 28.029], [-39.762, 30.382], [-38.434, 32.595], [-36.838, 34.625], [-34.99, 36.427], [-32.921, 37.97], [-30.669, 39.232], [-28.278, 40.206], [-25.791, 40.9], [-23.244, 41.329], [-20.669, 41.516], [-18.085, 41.529], [-15.502, 41.529], [-12.919, 41.529], [-10.335, 41.529], [-7.752, 41.529], [-5.169, 41.529], [-2.585, 41.529]], "electrodes": [[1.0, -0.0, 41.53, -0.0, 1.0], [2.0, 9.69, 41.53, -0.0, 1.0], [3.0, 19.37, 41.53, 0.0033, 1.0], [4.0, 28.88, 39.99, 0.3493, 0.937], [5.0, 36.84, 34.63, 0.7439, 0.6683], [6.0, 41.46, 26.2, 0.953, 0.303], [7.0, 44.31, 16.95, 0.9557, 0.2945], [8.0, 47.17, 7.69, 0.9557, 0.2945], [9.0, 50.02, -1.57, 0.9557, 0.2945], [10.0, 52.69, -10.88, 0.9843, 0.1765], [11.0, 52.0, -20.42, 0.9373, -0.3484], [12.0, 46.3, -28.11, 0.6337, -0.7736], [13.0, 37.93, -32.92, 0.3848, -0.923], [14.0, 28.76, -36.05, 0.278, -0.9606], [15.0, 19.34, -38.28, 0.1618, -0.9868], [16.0, 9.69, -38.9, -0.0, -1.0], [17.0, 0.0, -38.9, 0.0, -1.0], [18.0, -9.69, -38.9, -0.0, -1.0], [19.0, -19.34, -38.28, -0.1617, -0.9868], [20.0, -28.76, -36.05, -0.278, -0.9606], [21.0, -37.92, -32.92, -0.3848, -0.923], [22.0, -46.3, -28.12, -0.6336, -0.7737], [23.0, -52.0, -20.43, -0.9373, -0.3486], [24.0, -52.69, -10.88, -0.9843, 0.1763], [25.0, -50.02, -1.57, -0.9557, 0.2945], [26.0, -47.17, 7.68, -0.9557, 0.2945], [27.0, -44.31, 16.94, -0.9557, 0.2945], [28.0, -41.46, 26.2, -0.953, 0.3029], [29.0, -36.84, 34.62, -0.744, 0.6682], [30.0, -28.89, 39.99, -0.3495, 0.9369], [31.0, -19.38, 41.53, -0.0034, 1.0], [32.0, -9.69, 41.53, -0.0, 1.0]], "lungs": {"right": [[18.59, -24.22], [15.99, -23.18], [12.61, -23.18], [11.7, -22.01], [11.44, -19.92], [8.18, -17.72], [4.67, -13.68], [4.67, -12.13], [8.84, -9.53], [12.22, -5.89], [12.61, -3.94], [14.16, -3.94], [14.82, -4.84], [14.56, -9.79], [15.47, -10.69], [16.76, -10.69], [17.68, -9.53], [16.37, -5.89], [17.94, -1.21], [16.37, 1.91], [16.12, 4.0], [12.74, 5.55], [13.0, 7.12], [16.63, 11.01], [17.68, 15.44], [17.15, 18.56], [16.5, 19.46], [8.44, 23.36], [6.24, 25.31], [6.24, 26.61], [11.57, 30.12], [18.07, 32.98], [22.74, 34.28], [26.65, 34.28], [31.06, 32.72], [33.02, 30.78], [34.05, 28.17], [34.05, 24.8], [36.66, 16.73], [36.66, 7.63], [35.62, -4.33], [33.8, -12.13], [31.71, -14.47], [29.38, -18.63], [25.6, -22.65]], "left": [[-17.81, -21.1], [-22.75, -20.06], [-25.09, -17.2], [-28.86, -14.99], [-33.03, -6.15], [-33.55, 3.74], [-32.5, 11.53], [-30.95, 16.99], [-29.12, 21.42], [-24.45, 28.69], [-23.92, 31.29], [-19.89, 34.02], [-16.25, 34.28], [-11.31, 33.25], [-10.66, 32.33], [-10.66, 30.52], [-12.36, 29.08], [-15.48, 28.3], [-20.02, 25.06], [-22.88, 17.51], [-22.11, 13.35], [-22.62, 10.24], [-20.02, 6.07], [-17.42, 3.74], [-17.42, 2.69], [-20.28, -0.17], [-19.76, -2.51], [-20.8, -4.07], [-20.8, -5.63], [-19.89, -6.54], [-17.03, -6.02], [-14.95, -7.83], [-12.36, -7.32], [-10.92, -9.53], [-8.32, -11.61], [-7.8, -14.73], [-9.76, -16.67], [-13.39, -17.98], [-15.48, -20.84]]}}''')

def P(xt, yt, h=0.0):
    # tank (mm): xt = right side, yt = sternum, h = height -> model (cm), Y upwards, sternum towards +Z
    # /10: the Fusion API always works in cm. Minus: it keeps right and left correct with these axes.
    return adsk.core.Point3D.create(-xt/10.0, h/10.0, yt/10.0)

def V(s):
    # A value written as text, for example '2 mm' or 'wall_h'. With the name of a parameter, the model
    # changes when the user changes that parameter.
    return adsk.core.ValueInput.createByString(s)

def contour_sketch(comp, name, offset=False):
    # Draws the outline of the tank on the horizontal plane. Wall, base and lid use the same outline.
    sk = comp.sketches.add(comp.xZConstructionPlane)
    sk.name = name                                   # name in the browser of Fusion
    pts = adsk.core.ObjectCollection.create()             # the list type that Fusion needs
    for x, y in DATA['outline']:                     # all the points of the outline
        pts.add(sk.modelToSketchSpace(P(x, y)))           # a sketch has its own axes, so each point is converted
    sp = sk.sketchCurves.sketchFittedSplines.add(pts)     # smooth curve through all the points
    sp.isClosed = True                               # join the last point with the first one
    if offset:                                            # only the wall needs a second line, 2 mm inside
        col = adsk.core.ObjectCollection.create(); col.add(sp)    # offset() needs a list, also for one curve
        # The point (0, 0) tells Fusion the direction of the offset: towards the centre.
        sk.offset(col, sk.modelToSketchSpace(P(0, 0)), comp.parentDesign.userParameters.itemByName('wall_t').value)
    return sk                                        # the sketch, ready to be extruded

def prof(sk, loops):
    # Chooses the area to extrude. A ring (the wall) has 2 loops, outside and inside; a full plate has 1.
    # If there are several, the largest one is taken.
    best = None
    for p in sk.profiles:                            # look at all the closed areas of the sketch
        if p.profileLoops.count == loops:            # only the areas with the number of lines that we want
            # is it the first one, or larger than the best one until now?
            if best is None or p.areaProperties().area > best.areaProperties().area:
                best = p                             # then this is the new best area
    return best                                      # None if no area was found

def extrude(comp, profile, start, length, name):
    # Gives height to a profile, upwards, starting at the height "start". Returns the new body.
    ex = comp.features.extrudeFeatures
    inp = ex.createInput(profile, adsk.fusion.FeatureOperations.NewBodyFeatureOperation)      # new body: not joined to others
    # one direction, with the given length, upwards
    inp.setOneSideExtent(adsk.fusion.DistanceExtentDefinition.create(V(length)), adsk.fusion.ExtentDirections.PositiveExtentDirection)
    if start != '0 mm':                                   # an offset is needed only if it does not start at the floor
        inp.startExtent = adsk.fusion.OffsetStartDefinition.create(V(start))    # the extrusion starts at this height
    f = ex.add(inp)                                  # create the 3D feature
    b = f.bodies.item(0); b.name = name              # one profile gives one body; give it its name
    return b                                         # the body can be used later, for example to colour it

def new_comp(root, name):
    # Creates an empty component. An empty Matrix3D means: no movement and no rotation.
    occ = root.occurrences.addNewComponent(adsk.core.Matrix3D.create())
    occ.component.name = name                        # name in the browser of Fusion
    return occ.component                             # the component, where sketches and bodies are created

def run(_context: str):
    # Fusion calls this function when the script starts.
    app = adsk.core.Application.get()                     # the open program
    des = adsk.fusion.Design.cast(app.activeProduct)      # the open design
    root = des.rootComponent                              # the main component, which contains all the others
    # ---------------------------------------------------- user parameters
    # They can be changed later in Modify > Change Parameters, without running the script again.
    up = des.userParameters
    # name, value and explanation of each parameter
    for n, v, c in [('wall_t', '2 mm', 'Wall thickness'), ('wall_h', '130 mm', 'Wall height'),
                    ('z_electrodes', '55 mm', 'Electrode plane'), ('h_water', '110 mm', 'Water level'),
                    ('base_t', '5 mm', 'Base thickness'), ('lid_t', '5 mm', 'Lid thickness')]:
        if up.itemByName(n) is None:                      # Fusion gives an error if the name already exists
            up.add(n, V(v), 'mm', c)                 # create the parameter in mm

    # ---------------------------------------------------- wall
    # One continuous piece: a separate ring for the electrodes would need two joints that could leak.
    wall = new_comp(root, 'Wall')
    sk = contour_sketch(wall, 'Outline wall', offset=True)    # outline + a second line 2 mm inside
    # 2 loops = the ring between both lines; from the floor to wall_h
    extrude(wall, prof(sk, 2), '0 mm', 'wall_h', 'Wall')
    # A plane that shows the water level. It is only a reference, not a part.
    cp = wall.constructionPlanes.createInput(); cp.setByOffset(wall.xZConstructionPlane, V('h_water'))
    pa = wall.constructionPlanes.add(cp); pa.name = 'Water level (overflow)'    # create the plane and give it a name

    # ---------------------------------------------------- references: electrode plane, axes and lungs
    ref = new_comp(root, 'References')               # component only for help lines; it is not manufactured
    # horizontal plane at the height of the electrodes
    cp = ref.constructionPlanes.createInput(); cp.setByOffset(ref.xZConstructionPlane, V('z_electrodes'))
    pe = ref.constructionPlanes.add(cp); pe.name = 'Electrode plane'    # create the plane and give it a name
    ske = ref.sketches.add(pe); ske.name = 'Electrodes 32 (axes)'    # sketch on that plane, for the drilling axes
    h = up.itemByName('z_electrodes').value * 10.0        # .value is in cm, and P() needs mm
    for n, x, y, nx, ny in DATA['electrodes']:       # number, position and normal of each electrode
        ske.sketchPoints.add(ske.modelToSketchSpace(P(x, y, h)))      # centre of the hole, on the outer face
        # Drilling axis: from 3 mm outside to 4 mm inside, perpendicular to the wall.
        a = ske.modelToSketchSpace(P(x + 3*nx, y + 3*ny, h)); b = ske.modelToSketchSpace(P(x - 4*nx, y - 4*ny, h))
        ske.sketchCurves.sketchLines.addByTwoPoints(a, b).isConstruction = True    # construction = help line
    skp = ref.sketches.add(pe); skp.name = 'Lungs (reference)'    # second sketch on the same plane, for the lungs
    for k, pts in DATA['lungs'].items():                  # one closed curve for each lung
        col = adsk.core.ObjectCollection.create()    # a new list of points for each lung
        for x, y in pts:                             # the points of this lung
            col.add(skp.modelToSketchSpace(P(x, y, h)))    # converted to the axes of the sketch, at electrode height
        skp.sketchCurves.sketchFittedSplines.add(col).isClosed = True    # smooth and closed curve through the points

    # ---------------------------------------------------- base and lid
    # The base goes downwards (negative direction), so that height 0 is the inner floor. extrude() only
    # goes upwards, and for this reason the steps are written here again.
    ba = new_comp(root, 'Base')
    skb = contour_sketch(ba, 'Outline base')         # the same outline as the wall, without the inner line
    fb = ba.features.extrudeFeatures                 # tool that creates extrusions
    # 1 loop = full plate; it is a new body
    inp = fb.createInput(prof(skb, 1), adsk.fusion.FeatureOperations.NewBodyFeatureOperation)
    # thickness base_t, downwards
    inp.setOneSideExtent(adsk.fusion.DistanceExtentDefinition.create(V('base_t')), adsk.fusion.ExtentDirections.NegativeExtentDirection)
    fb.add(inp).bodies.item(0).name = 'Base'         # create the plate and give it a name
    # The lid starts at the top of the wall. If wall_h changes, the lid moves with it.
    ta = new_comp(root, 'Lid')
    skt = contour_sketch(ta, 'Outline lid')          # the same outline as the wall, without the inner line
    extrude(ta, prof(skt, 1), 'wall_h', 'lid_t', 'Lid')    # full plate that starts at wall_h and has the thickness lid_t

    # ---------------------------------------------------- electrode marks
    # Cylinders of 3.2 mm (M3 screw), from 3 mm outside to 5 mm inside, so they go through the wall.
    # They are marks: the holes are not cut, but the cylinders can be used later to cut them.
    # A temporary body is faster than 32 sketches with 32 extrusions. A base feature is needed to add it.
    mk = new_comp(root, 'Electrode marks (do not make)')
    tb = adsk.fusion.TemporaryBRepManager.get()      # tool that creates bodies without a sketch
    bf = mk.features.baseFeatures.add(); bf.startEdit()    # open the base feature: the bodies are added until finishEdit
    for n, x, y, nx, ny in DATA['electrodes']:       # one cylinder for each electrode
        cyl = tb.createCylinderOrCone(P(x + 3*nx, y + 3*ny, h), 0.16, P(x - 5*nx, y - 5*ny, h), 0.16)    # radius 0.16 cm
        mk.bRepBodies.add(cyl, bf).name = 'E%02d' % int(n)            # E01, E02, ... E32
    bf.finishEdit()                                  # close the base feature that was opened above

    # ---------------------------------------------------- colours
    lib = app.materialLibraries.item(0)                   # first library of materials of Fusion
    def look(name_part, bodies):
        # Finds the first appearance whose name contains name_part and gives it to the bodies.
        for i in range(lib.appearances.count):
            a0 = lib.appearances.item(i)             # appearance number i of the library
            if name_part in a0.name:
                # An appearance must be copied from the library to the design before it can be used.
                a = des.appearances.itemByName(a0.name) or des.appearances.addByCopy(a0, a0.name)
                for b in bodies: b.appearance = a    # give the appearance to each body
                return                               # stop at the first one that was found
    for name in ('(rojo)', '(Red)'):                       # appearance names in Spanish and English
        look(name, list(mk.bRepBodies))              # red marks: easy to see
    for name in ('(claro)', '(Clear)'):                    # transparent, like the real acrylic
        look(name, list(wall.bRepBodies) + list(ba.bRepBodies) + list(ta.bRepBodies))    # wall, base and lid together
    # ---------------------------------------------------- hide the help planes and sketches
    for o in root.occurrences:
        # hide the water plane and the electrode plane
        for pl in o.component.constructionPlanes: pl.isLightBulbOn = False
        for s in o.component.sketches:               # look at all the sketches of the component
            # hide the help sketches; the lungs stay visible
            if s.name.startswith('Outline') or s.name.startswith('Electrodes'): s.isVisible = False
    app.activeViewport.fit()                              # zoom to see the complete tank
    app.userInterface.messageBox('Tank created')     # message for the user: the script has finished
