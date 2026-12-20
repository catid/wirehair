"""Wirehair — Blender 5.3.1 Cycles / OptiX.

Run in a fresh background session.

blender -b --factory-startup --python-exit-code 1 \
    -P render_wirehair_blender.py -- --frames 24,39,72,123,177,222

All state is a function of the zero-based frame.
The projection and timeline are usable from CPython without Blender.
"""

import argparse
import math
import os
import sys
from pathlib import Path

try:
    import bpy
    import bmesh
except ImportError:
    bpy = None


WIDTH, HEIGHT, FPS, TOTAL_FRAMES = 840, 276, 18, 270
BG, INK = "0f172a", "090e1a"
FONTS = Path("/usr/share/fonts/truetype/dejavu")

LAUNCH = dict(enumerate(
    (6, 16, 27, 38, 48, 59, 69, 80, 93, 105, 117), 1
))
DROPPED = (2, 5, 7)
GATE = {i: t + 18 for i, t in LAUNCH.items()}
DOCK = {
    i: t + 36 for i, t in LAUNCH.items()
    if i not in DROPPED
}

# Draw start/end, retract start/end, recovery rise start. Each tip
# lands on the first frame its jewel clears the visibility threshold.
SOLVE = {
    2: (154, 165, 183, 194, 162),
    5: (158, 170, 186, 195, 167),
    7: (162, 174, 188, 195, 171),
}

PITCH = math.radians(17)
C, S = math.cos(PITCH), math.sin(PITCH)
LENS = 58
FOCAL = WIDTH * LENS / 36
DIST = FOCAL / 40
CAMERA = (0, -DIST*C, DIST*S)

RACK = 7.25
ROWS = ((1.12, .92), (0, -.095), (-1.12, -1.11))
BLOCK = (.89, .82, .87)
REPAIR = (1.03, .82, .87)
FOUNTAIN = (-6.18, -1.12, -1.11)


def project(x, y, z):
    k = FOCAL / (DIST + C*y - S*z)
    return WIDTH/2 + k*x, HEIGHT/2 - k*(S*y + C*z)


ZONES = tuple(project(x, 0, 0)[0] for x in (-RACK, 0, RACK))


def label(i):
    return str(i) if i <= 8 else f"R{i-8}"


def seat(i, sender=False):
    if sender and i > 8:
        return FOUNTAIN

    row, col = divmod(i-1, 4)
    offset = (col-1.5)*1.1 if i <= 8 else (col-1)*1.38
    return ((-RACK if sender else RACK) + offset, *ROWS[row])


def ease(x):
    t = min(1., max(0., x))
    return t*t*t*(10 + t*(-15 + 6*t))


def ramp(f, a, b):
    return ease((f-a)/(b-a))


def mix(a, b, t):
    return a + (b-a)*t


def reset(f):
    return ramp(f, 257, 269)


def get_hud_state(frame):
    if not 0 <= frame < TOTAL_FRAMES:
        raise ValueError(f"Frame {frame} outside 0..269")

    # Return to the opening HUD when the sender takes over on reset.
    if reset(frame) >= .5:
        frame = 0

    lost = tuple(i for i in DROPPED if frame >= GATE[i])
    n = sum(frame >= t for t in DOCK.values())
    pill = f"RECEIVED: {n} / 8"

    if frame < GATE[2]:
        msg = "Streaming K = 8 original blocks across a lossy network..."
        color = "#38bdf8"

    elif frame < LAUNCH[9]:
        ids = ", ".join(f"#{i}" for i in lost)
        msg = ("Block " if len(lost) == 1 else "Blocks ") + ids
        msg += (
            " dropped — no ACKs, no retransmits"
            if len(lost) == 3 else
            " dropped in transit — surviving blocks keep arriving"
        )
        color = "#fb7185"

    elif frame < DOCK[11]:
        msg = "Repair Fountain streaming R1, R2, R3 — zero retransmits"
        color = "#fbbf24"

    elif frame < 195:
        msg = "Wirehair solving: 5 original + 3 repair = 8 → filling #2, #5, #7"
        color, pill = "#fbbf24", "SOLVING (8 / 8)"

    else:
        msg = "5 original + 3 repair reconstruct all 8 blocks"
        color = "#34d399"
        pill = "✓ 8 / 8 RECOVERED — 0 RETRANSMITS"

    return dict(
        received=n,
        dropped=lost,
        narrative=msg,
        color=color,
        pill=pill,
    )


def integral(t):
    """Integral of clamped smootherstep for continuous gate velocity."""
    if t >= 1:
        return t - .5

    return max(t, 0)**4 * (2.5 - 3*t + t*t)


def flight(i, age):
    # Evaluate each half from its dock. Both halves reach x=0
    # with identical velocity and zero acceleration.
    inbound = age > 18
    t = 36-age if inbound else age
    x, y, z = seat(i, not inbound)

    v = (abs(x)-.9)/14
    travel = 4*(
        v*integral(t/4) + (.45-v)*integral((t-14)/4)
    )

    if not inbound:
        travel += .40*ramp(t, 3, 8)*(1-ramp(t, 8, 17))

    x += (-1 if inbound else 1)*travel

    off = ramp(t, 0, 4)
    on = ramp(t, 7, 16)
    lane = (-.24, -1.54, -1.58)[(i-1)//4]
    # R2 and R3 pass in front of earlier arrivals before turning
    # into their own docks. Compensate for the extra depth in Z.
    bypass = inbound and i in (10, 11)
    if bypass:
        lane = -2.16
        off = ramp(t, 0, 3.1)

    # Lower lanes rise clear of the deck before merging onto the
    # centerline, leaving daylight above the low emitter shoes.
    y = mix(
        mix(y, lane, off),
        -.50,
        on if i <= 4 else ramp(t, 10.75, 14.5),
    )

    if i > 8 and not inbound:
        z += .56*(1-ramp(t, 3, 9))

    if inbound and i > 8:
        # Stay high until the final approach, then ease onto the sill.
        if bypass:
            z += .29*off
        z = mix(z, .54, ramp(t, 0, 9))
    else:
        z = mix(
            z + .13*off,
            .54,
            on if i <= 4 else ramp(t, 5, 13),
        )

    return (x, y, z), .16*off*(1-.4*on)


def cushion(t):
    """Single compression followed by a critically damped return."""
    if t <= 0 or t >= 8:
        return 0.

    if t < 2:
        return .038*ease(t/2)

    u = (t-2)/6
    return .038*(1+7*u)*math.exp(-7*u)*(1-ease(u))


def recovery_scale(i, f):
    start = SOLVE[i][-1]
    # Spread the middle of the quintic rise over more frames. Even
    # the last digit clears its recessed mark by the shared reveal.
    t = min(1., max(0., (f-start)/15))
    return ease(t+.8*t*(1-t)*(1-2*t))*(1-reset(f))


def pose(i, f, recovered=False):
    """Return center, XYZ scale and yaw, or None for hidden packets."""
    age = f-LAUNCH[i]
    yaw, k, squash = 0., 1., 0.

    if recovered:
        k = recovery_scale(i, f)
        if k < .08:
            return None

        x, y, z = seat(i)
        return (x, y, z-.18*(1-k)), (k, k, k), 0.

    elif f > 257:
        if i in DROPPED:
            return None

        pos, k = seat(i), 1-reset(f)

    elif age < 0:
        if i > 8:
            return None

        pos = seat(i, True)

    elif i in DROPPED and age >= 18:
        return None

    elif age < 36:
        pos, yaw = flight(i, age)

        if i > 8:
            k = ease(age/5)

    else:
        pos = seat(i)
        squash = cushion(age-36)

    return grounded(pos, k, squash, yaw)


def grounded(pos, k, squash=0., yaw=0.):
    if k <= .0001:
        return None

    x, y, z = pos
    h = k*(1-squash)
    return (x, y, z+BLOCK[2]/2*(h-1)), (k, k, h), yaw


# ---------------------------------------------------------------------
# Exact scene-linear colors and flat Cycles materials.
# ---------------------------------------------------------------------

def rgba(h):
    def channel(i):
        v = int(h[i:i+2], 16)/255

        return (
            v/12.92 if v <= .04045
            else ((v+.055)/1.055)**2.4
        )

    return (channel(0), channel(2), channel(4), 1.)


def blend(a, b, t):
    if t <= 0:
        return a
    if t >= 1:
        return b
    return tuple(mix(x, y, t) for x, y in zip(a, b))


def tint(a, b, t):
    return blend(rgba(a), rgba(b), t)


def node(tree, kind, *inputs):
    n = tree.nodes.new("ShaderNode"+kind)

    for socket, value in zip(n.inputs, inputs):
        if isinstance(value, bpy.types.NodeSocket):
            tree.links.new(value, socket)
        elif value is not None:
            socket.default_value = value

    return n


def emission(name, color, alpha=None):
    mat = bpy.data.materials.new(name)

    if mat.node_tree is None:
        mat.use_nodes = True

    tree = mat.node_tree
    tree.nodes.clear()

    light = node(tree, "Emission", rgba(color), 1.)
    light.name = "Flat"
    out = light.outputs[0]

    if alpha is not None:
        clear = node(
            tree, "BsdfTransparent", (1., 1., 1., 1.)
        )

        glass = node(
            tree, "MixShader", alpha, clear.outputs[0], out
        )
        glass.name = "Opacity"
        out = glass.outputs[0]

    node(tree, "OutputMaterial", out)
    return mat


def recolor(mat, color):
    mat.node_tree.nodes["Flat"].inputs[0].default_value = color


def axis(tree, source):
    geo = node(tree, "NewGeometry")
    return node(
        tree, "SeparateXYZ", geo.outputs[source]
    ).outputs[:3]


def op(tree, mode, a, b):
    n = node(tree, "Math", a, b)
    n.operation = mode
    return n.outputs[0]


def make_flat3d_material(
    name, top_hex, bevel_hex, front_hex, side_hex, shadow_hex
):
    mat = emission(name, shadow_hex)
    tree = mat.node_tree

    x, y, z = axis(tree, "Normal")

    high = op(tree, "GREATER_THAN", z, .25)

    side = op(
        tree, "MAXIMUM", high,
        op(
            tree, "GREATER_THAN",
            op(tree, "ABSOLUTE", x, None), .65,
        ),
    )

    edge = op(
        tree, "MULTIPLY", high,
        op(tree, "LESS_THAN", y, -.15),
    )

    # Apply the masks from lowest to highest priority.
    rgb = rgba(shadow_hex)

    masks = (
        (side, side_hex),
        (op(tree, "LESS_THAN", y, -.78), front_hex),
        (edge, bevel_hex),
        (op(tree, "GREATER_THAN", z, .82), top_hex),
    )

    for mask, color in masks:
        rgb = node(
            tree, "MixRGB", mask, rgb, rgba(color)
        ).outputs[0]

    tree.links.new(rgb, tree.nodes["Flat"].inputs[0])

    return mat


def ruby():
    mat = emission("Shattered ruby", "f43f5e")
    tree = mat.node_tree

    key = (-.30, -.55, .78)
    normal = node(tree, "NewGeometry").outputs["Normal"]

    dot = node(
        tree, "VectorMath", normal,
        tuple(v/math.hypot(*key) for v in key),
    )
    dot.operation = 'DOT_PRODUCT'

    ramp_node = node(tree, "ValToRGB", dot.outputs["Value"])
    cr = ramp_node.color_ramp
    cr.interpolation = 'CONSTANT'

    cr.elements[0].color = rgba("be123c")
    cr.elements[1].position = .81
    cr.elements[1].color = rgba("fda4af")

    for pos, h in ((.13, "f43f5e"), (.54, "fb7185")):
        cr.elements.new(pos).color = rgba(h)

    tree.links.new(
        ramp_node.outputs[0],
        tree.nodes["Flat"].inputs[0],
    )

    return mat


# ---------------------------------------------------------------------
# Geometry primitives.
# ---------------------------------------------------------------------

def link(name, data, pos=(0, 0, 0), mat=None, parent=None):
    obj = bpy.data.objects.new(name, data)
    bpy.context.scene.collection.objects.link(obj)

    obj.parent = parent
    obj.location = pos

    if mat:
        data.materials.append(mat)

    return obj


def mesh(
    name, pos, verts, faces, mat, parent=None, bevel=0
):
    data = bpy.data.meshes.new(name)
    data.from_pydata(verts, [], faces)

    if bevel:
        bm = bmesh.new()
        bm.from_mesh(data)

        bmesh.ops.bevel(
            bm,
            geom=list(bm.edges),
            offset=bevel,
            segments=1,
            affect='EDGES',
            clamp_overlap=True,
        )

        bm.to_mesh(data)
        bm.free()

    for poly in data.polygons:
        poly.use_smooth = False

    data.update()

    return link(name, data, pos, mat, parent)


def box(name, pos, size, mat, bevel=.04, parent=None):
    x, y, z = (n/2 for n in size)

    verts = [
        (a*x, b*y, c*z)
        for c in (-1, 1)
        for a, b in (
            (-1, -1), (1, -1), (1, 1), (-1, 1)
        )
    ]

    faces = [(3, 2, 1, 0), (4, 5, 6, 7)]
    faces += [
        (i, (i+1)%4, (i+1)%4+4, i+4)
        for i in range(4)
    ]

    return mesh(
        name, pos, verts, faces, mat, parent, bevel
    )


def text3d(body, pos, height, width, mat, parent=None):
    data = bpy.data.curves.new("Type "+body, 'FONT')

    data.font = FONT
    data.body = body
    data.align_x = 'CENTER'
    data.align_y = 'CENTER'
    data.extrude = .007
    data.resolution_u = 8

    obj = link("Type "+body, data, pos, mat, parent)

    bpy.context.view_layer.update()

    # Fit the actual glyph bounds independently of font bearings.
    xs, ys, _ = zip(*obj.bound_box)

    sx = width/(max(xs)-min(xs))
    sy = height/(max(ys)-min(ys))

    sx = min(sx, sy)

    obj.scale = (sx, sy, 1)
    obj.rotation_euler.x = math.pi/2
    obj.location.x -= sx*(max(xs)+min(xs))/2
    obj.location.z -= sy*(max(ys)+min(ys))/2

    return obj


def packet(i, mat):
    root = link("Carrier "+label(i), None)
    size = BLOCK if i <= 8 else REPAIR

    body = box(
        label(i), (0, 0, 0),
        size,
        mat, .061, root,
    )

    glyph = text3d(
        label(i), (0, -size[1]/2-.013, 0),
        .51 if i <= 8 else .47,
        .825, WHITE, root,
    )

    return root, body, glyph


def place(parts, state):
    root, body, glyph = parts

    body.hide_render = glyph.hide_render = state is None

    if state:
        root.location, root.scale, root.rotation_euler.z = state


# ---------------------------------------------------------------------
# Stepped Sender and Receiver consoles.
# ---------------------------------------------------------------------

def docks(sender):
    x = -RACK if sender else RACK

    box(
        "Undercut", (x, .015, -1.86),
        (4.62, 3.5, .16), SHADOW, .075,
    )

    for y, z in ROWS:
        front = y-.54

        box(
            "Step", (x, (1.72+front)/2, z-.583),
            (4.66, 1.72-front, .30),
            SLATE, .068,
        )

        if y > -1:
            box(
                "Riser", (x, y+.02, z-1.09),
                (4.54, 1.02, .74), SLATE,
            )

        band = (
            (CYAN if sender else ACCENT)
            if y < -1 else RAIL
        )

        box(
            "Inlay", (x, front-.008, z-.575),
            (4.22, .022, .059), band, .009,
        )

    for i in range(1, 9 if sender else 12):
        cx, cy, cz = seat(i, sender)
        w = .95 if i <= 8 else 1.1

        rim, digit = (GHOST if sender else RAIL), DIM

        if not sender and i in DROPPED:
            rim = emission("Socket "+label(i), "475569")
            digit = emission("Mark "+label(i), "64748b")
            LOST[i] = (rim, digit)

        box(
            "Socket rim", (cx, cy+.23, cz),
            (w, .17, .91), rim, .044,
        )

        box(
            "Well", (cx, cy+.142, cz),
            (w-.09, .04, .812), WELL, .015,
        )

        text3d(
            label(i), (cx, cy+.105, cz),
            .395, .77, digit,
        )

        box(
            "Sill", (cx, cy-.12, cz-.427),
            (w, .59, .04), rim, .017,
        )

    if sender:
        y, z = -1.12, -1.11

        box(
            "Fountain", (x, y, z-.177),
            (4.12, .91, .52), METAL, .078,
        )

        box(
            "Fascia", (x-.59, y-.46, z-.17),
            (2.58, .035, .366), WELL, .015,
        )

        text3d(
            "REPAIR FOUNTAIN",
            (x-.59, y-.49, z-.17),
            .198, 2.32, GOLD,
        )

        for j in (-1, 0, 1):
            lamp = emission("Launch "+label(10+j), "f59e0b")
            LAMPS[10+j] = lamp
            box(
                "Fountain core",
                (FOUNTAIN[0]+.23+j*.26, y-.46, z-.17),
                (.163, .051, .23 if j else .34),
                lamp, .02,
            )

        box(
            "Emitter", (FOUNTAIN[0], y, z+.086),
            (1.19, .67, .08), CORE, .038,
        )


def network():
    # Split the deck and both runners, leaving the mouth of the
    # chute open all the way through the front fascia.
    mouth = .85
    lining = emission("Chute lining", "881337")
    recess = emission("Chute recess", "260f21")

    for sign in (-1, 1):
        def span(name, edge, y, z, depth, height, mat, bevel):
            box(
                name, (sign*(edge+mouth)/2, y, z),
                (edge-mouth, depth, height), mat, bevel,
            )

        span("Track shadow", 4.87, -.48, -.57, 1.19, .15, SHADOW, .04)
        span("Track", 4.835, -.49, -.327, 1.08, .41, METAL, .063)
        span("Channel", 4.81, -.49, -.123, .70, .04, WELL, .016)

        for y in (-.934, -.05):
            span("Runner", 4.815, y, -.07, .15, .135, TRACK, .031)

        box(
            "Chute jamb", (sign*(mouth-.027), -.49, -.39),
            (.054, 1.07, .74), lining, .012,
        )

    box("Chute throat", (0, .04, -.39), (1.68, .10, .75), recess)
    box("Chute bed", (0, -.49, -.75), (1.70, 1.08, .12), WELL)
    box("Chute lip", (0, -1.03, -.738), (1.68, .04, .06), lining, .012)

    for x in (-3.45, -1.95, 1.95, 3.45):
        mat = emission("Chevron", "2b4c73")

        pts = [
            (-.19, .12), (-.045, .12),
            (.15, 0), (-.045, -.12),
            (-.19, -.12), (.005, 0),
        ]

        arrow = mesh(
            "Flow", (x, -1.04, -.325),
            [(a, 0, b) for a, b in pts],
            [(5, 4, 3, 2), (0, 5, 2, 1)],
            mat,
        )

        ARROWS.append((arrow, x, mat))

    # Two cantilevers over the rails carry the sign in front of
    # the traffic. Only the low emitter shoes project into its lane.
    for sign in (-1, 1):
        x = sign*1.15
        box(
            "Pier", (x, .16, .62),
            (.31, .30, 2.04), METAL, .055,
        )
        box(
            "Laser pin", (x-sign*.123, -.002, .744),
            (.068, .05, 1.48), TRIM, .012,
        )
        box(
            "Footing", (x, .16, -.155),
            (.49, .48, .395), TRACK, .06,
        )
        box(
            "Canopy arm", (x, -.41, 1.58),
            (.312, 1.14, .235), TRACK, .052,
        )
        box(
            "Canopy inlay", (x, -.34, 1.697),
            (.072, .925, .02), TRIM, .008,
        )
        box(
            "Emitter shoe", (sign*1.06, -.96, -.02),
            (.39, .27, .163), lining, .032,
        )
        box(
            "Emitter slit", (sign*1.06, -.993, .045),
            (.276, .196, .046), TRIM, .012,
        )

    box(
        "Lintel", (0, -.92, 1.60),
        (2.73, .32, .385), METAL, .052,
    )
    text3d(
        "PACKET LOSS", (0, -1.094, 1.60),
        .209, 2.37, emission("Gate legend", "fda4af"),
    )

    # The pane and all three beams sit behind even the back of
    # passing packets, keeping the white face lettering unobstructed.
    mesh(
        "Ruby pane", (0, .12, 0),
        [
            (-1, 0, -.045), (1, 0, -.045),
            (1, 0, 1.32), (-1, 0, 1.32),
        ],
        [(0, 1, 2, 3)], PANE,
    )

    for z in (.20, .56, .92):
        box(
            "Laser", (0, .089, z),
            (2.03, .03, .035), TRIM, .008,
        )


# ---------------------------------------------------------------------
# Packet loss.
# ---------------------------------------------------------------------

def gem(name, mat, skew=0.):
    verts = [
        (1, 0, 0), (0, .8, .08),
        (-1, 0, 0), (0, -.8, -.08),
        (skew, 0, 1.27), (-.19, .06, -1.13),
    ]

    faces = [
        (i, (i+1)%4, 4) for i in range(4)
    ] + [
        ((i+1)%4, i, 5) for i in range(4)
    ]

    return mesh(name, (0, 0, 0), verts, faces, mat)


def impacts():
    red = ruby()

    for _ in range(6):
        CHIPS.append(gem("Shard", red, .55))

    sides = 24
    verts = [
        (
            math.cos(j*math.tau/sides)*r,
            0,
            math.sin(j*math.tau/sides)*r,
        )
        for r in (1., .87)
        for j in range(sides)
    ]

    faces = [
        (i, (i+1)%sides, sides+(i+1)%sides, sides+i)
        for i in range(sides)
    ]

    return mesh("Wave", (0, 0, 0), verts, faces, PINK)


def impact(f):
    age = min(
        (f-GATE[i] for i in DROPPED if f >= GATE[i]),
        default=99,
    )

    pulse = max(
        ramp(f, GATE[i]-4, GATE[i]+2)
        * (1-ramp(f, GATE[i]+2, GATE[i]+14))
        for i in DROPPED
    )

    recolor(TRIM, tint("f43f5e", "fb7185", pulse))

    PANE.node_tree.nodes["Opacity"].inputs[0].default_value = (
        .22+.14*pulse
    )

    RING.hide_render = age >= 15

    if age < 15:
        k = 1-(1-ease(age/15))**3

        RING.location = (0, -1.43, mix(.50, .15, ease(age/15)))
        RING.scale = (.34+.56*k, 1., .34+.56*k)

        opacity = RING.data.materials[0].node_tree.nodes["Opacity"]
        opacity.inputs[0].default_value = 1-ramp(age, 8, 15)

    # Fan out on contact, then pull the fragments back inside the
    # cutout as they fall. The next loss is at least 21 frames away.
    fan = ramp(age, 0, 6)
    drift = ramp(age, 5, 20)
    fall = .29*ramp(age, 0, 10)+.71*drift
    spread = (.15+.405*fan)*(1-.65*drift)

    for j, obj in enumerate(CHIPS):
        obj.hide_render = age >= 20
        if obj.hide_render:
            continue

        theta = j*math.pi/3+.32

        obj.location = (
            math.cos(theta)*spread,
            mix(-1.14, -.55, drift)-.09*math.cos(2*theta),
            .54+.39*math.sin(theta)*fan*(1-drift)-1.23*fall,
        )

        obj.rotation_euler = (
            theta+2*drift,
            theta-2.7*drift,
            .5+theta+1.6*drift,
        )

        k = (.168-.014*(j%3))*(1-ramp(age, 7, 20))
        obj.scale = (k, k*.75, k*1.27)


# ---------------------------------------------------------------------
# Golden-to-emerald recovery ribbons.
# ---------------------------------------------------------------------

# Compose cubic handles in the camera image, then back-project them
# to different depths to create genuine spatial curves.
PATHS = {
    2: ((644, 183), (592, 138), (595, 38), (678, 80)),
    5: ((712, 182), (704, 157), (616, 184), (632, 141)),
    7: ((793, 182), (824, 142), (793, 102), (750, 133)),
}

# Fan the threads away from their own main arcs, sharing both ends.
THREAD_HANDLES = {
    2: ((-10, 3), (-3, -9)),
    5: ((-1, 7), (-8, 4)),
    7: ((7, 1), (5, -7)),
}


def unproject(u, v, y):
    h = (HEIGHT/2-v)/FOCAL
    z = (h*(DIST+C*y)-S*y)/(C+h*S)

    return (u-WIDTH/2)*(DIST+C*y-S*z)/FOCAL, y, z


def cubic(pts, t):
    v = 1-t
    weights = (v**3, 3*v*v*t, 3*v*t*t, t**3)
    return tuple(
        sum(w*x for w, x in zip(weights, axis_))
        for axis_ in zip(*pts)
    )


def split_cubic(pts, t):
    """de Casteljau subdivision keeps each band tangent to the next."""
    def lerp(a, b):
        return tuple(mix(x, y, t) for x, y in zip(a, b))

    a, b, c, d = pts
    ab, bc, cd = lerp(a, b), lerp(b, c), lerp(c, d)
    left, right = lerp(ab, bc), lerp(bc, cd)
    joint = lerp(left, right)
    return (a, ab, left, joint), (joint, right, cd, d)


def arc_thirds(pts):
    # Measure the projected arc once, independent of draw progress.
    # A height mask would switch colors twice on a hooked path.
    steps = 128
    prev = project(*pts[0])
    lengths = [0.]
    for j in range(1, steps+1):
        uv = project(*cubic(pts, j/steps))
        lengths.append(lengths[-1]+math.dist(prev, uv))
        prev = uv

    lo, rest = 0., pts
    for part in (1, 2):
        target = lengths[-1]*part/3
        j = next(j for j, s in enumerate(lengths) if s >= target)
        frac = (target-lengths[j-1])/(lengths[j]-lengths[j-1])
        hi = (j-1+frac)/steps
        band, rest = split_cubic(rest, (hi-lo)/(1-lo))
        yield lo, hi, band
        lo = hi
    yield lo, 1., rest


def ribbon_band(pts, thread, mat):
    data = bpy.data.curves.new("Solve", 'CURVE')
    data.dimensions = '3D'
    data.resolution_u = 64
    data.bevel_depth = .014 if thread else .043
    data.bevel_resolution = 2
    data.use_fill_caps = True
    data.bevel_factor_mapping_end = 'RESOLUTION'

    spline = data.splines.new('BEZIER')
    spline.bezier_points.add(1)

    a, b = spline.bezier_points

    a.handle_left_type = a.handle_right_type = 'FREE'
    b.handle_left_type = b.handle_right_type = 'FREE'

    a.co, a.handle_right, b.handle_left, b.co = pts

    return link("Coupling" if thread else "Solve", data, mat=mat)


def ribbon(i, thread):
    path = list(PATHS[i])
    if thread:
        for j, (du, dv) in enumerate(THREAD_HANDLES[i], 1):
            u, v = path[j]
            path[j] = (u+du, v+dv)

    pts = tuple(
        unproject(u, v, y)
        for (u, v), y in zip(path, (-1.65, -2.38, -2.2, -1.69))
    )
    bands = [
        (lo, hi, ribbon_band(section, thread, mat))
        for (lo, hi, section), mat in zip(arc_thirds(pts), BANDS)
    ]
    spark = None if thread else gem("Tip", SPARK)
    return i, bands, pts, spark


def draw_ribbon(i, bands, pts, spark, f):
    a, b, c, d, _ = SOLVE[i]
    t = ramp(f, a, b)*(1-ramp(f, c, d))

    for lo, hi, obj in bands:
        progress = min(1., max(0., (t-lo)/(hi-lo)))
        obj.hide_render = progress < .0001
        obj.data.bevel_factor_end = progress

    if spark:
        spark.hide_render = t < .0001
        spark.location = cubic(pts, t)
        spark.scale = (.125*ease(t/.16),)*3
        spark.rotation_euler = (.34, .6*t, .54+t)


# ---------------------------------------------------------------------
# Scene construction and procedural evaluation.
# ---------------------------------------------------------------------

def build():
    global FONT, SLATE, METAL, TRACK, WHITE, SHADOW
    global WELL, GHOST, DIM, RAIL, TRIM, PANE, PINK
    global CORE, GOLD, ACCENT, CYAN, SPARK, RING, LAMPS, BANDS
    global ARROWS, LOST, CHIPS, PACKETS, REFILL, GREEN, RIBBONS

    FONT = bpy.data.fonts.load(
        str(FONTS/"DejaVuSans-Bold.ttf")
    )

    flat = make_flat3d_material

    SLATE = flat(
        "Console", "24324a", "334155",
        "1e293b", "172033", "111827",
    )

    METAL = flat(
        "Metal", "2b3b55", "3b4d6b",
        "1e293b", "162032", "111827",
    )

    TRACK = flat(
        "Track", "475569", "64748b",
        "334155", "334155", "162032",
    )

    blue = flat(
        "Data", "38bdf8", "7dd3fc",
        "0284c7", "0369a1", "075985",
    )

    amber = flat(
        "Repair", "fcd34d", "fef08a",
        "d97706", "b45309", "92400e",
    )

    green = flat(
        "Solved", "4ade80", "86efac",
        "16a34a", "059669", "047857",
    )

    SPARK = flat(
        "Spark", "fef08a", "fcd34d",
        "34d399", "10b981", "059669",
    )

    WHITE, SHADOW, WELL, GHOST, DIM, RAIL, GOLD, CYAN = (
        emission(h, h) for h in (
            "ffffff", INK, "0d1424", "1e3a5f",
            "64748b", "475569", "fbbf24", "38bdf8",
        )
    )

    ACCENT = emission("Status", "475569")
    CORE = emission("Core", "f59e0b")
    TRIM = emission("Reveal", "f43f5e")
    PANE = emission("Glass", "f43f5e", .22)
    PINK = emission("Ripple", "fb7185", 1.)

    BANDS = (GOLD, emission("Lime", "a3e635"), emission("Mint", "34d399"))
    ARROWS, LOST, CHIPS, LAMPS = [], {}, [], {}

    docks(True)
    docks(False)
    network()

    RING = impacts()

    PACKETS = {
        i: packet(i, blue if i <= 8 else amber)
        for i in LAUNCH
    }

    REFILL = {
        i: packet(i, blue) for i in range(1, 9)
    }

    GREEN = {
        i: packet(i, green) for i in DROPPED
    }

    RIBBONS = [
        ribbon(i, thread)
        for i in SOLVE
        for thread in (False, True)
    ]


def update_scene(f):
    for i, parts in PACKETS.items():
        place(parts, pose(i, f))

    for i, parts in REFILL.items():
        place(parts, grounded(seat(i, True), reset(f)))

    for i, parts in GREEN.items():
        place(parts, pose(i, f, True))

        rim, mark = LOST[i]
        lost = ramp(f, GATE[i]-1, GATE[i]+2)
        solved = ramp(f, 180, 190)
        edge = blend(tint("475569", "f43f5e", lost), rgba("22c55e"), solved)
        recolor(rim, blend(edge, rgba("475569"), reset(f)))

        # Blank the recessed digit in step with the growing face.
        blank = ramp(recovery_scale(i, f), .15, .35)
        recolor(
            mark,
            blend(tint("64748b", "fb7185", lost*(1-solved)), rgba("0d1424"), blank),
        )

    impact(f)

    for parts in RIBBONS:
        draw_ribbon(*parts, f)

    active = ramp(f, 6, 18)*(1-ramp(f, 140, 153))
    for j, (obj, x, mat) in enumerate(ARROWS):
        phase = math.tau*((f-6)/49-.135*j)
        t = active*(.5-.5*math.cos(phase))
        obj.location.x = x+.13*t
        recolor(mat, tint("2b4c73", "38bdf8", .69*t))

    for i, lamp in LAMPS.items():
        lit = (1-ramp(f, 127, 139)) if f >= LAUNCH[i] else 0.
        recolor(lamp, tint("f59e0b", "fef08a", lit))

    warm = ramp(f, 84, 90)*(1-ramp(f, 129, 140))
    gold = ramp(f, 91, 98)*(1-ramp(f, 119, 128))

    recolor(
        CORE,
        blend(tint("f59e0b", "fbbf24", warm), rgba("fcd34d"), gold),
    )

    recolor(
        ACCENT,
        tint(
            "475569", "22c55e",
            ramp(f, 190, 195)*(1-reset(f)),
        ),
    )


# ---------------------------------------------------------------------
# Cycles / OptiX configuration and render loop.
# ---------------------------------------------------------------------

def setup(args):
    # Work in an isolated scene.
    scene = bpy.data.scenes.new("Wirehair")
    bpy.context.window.scene = scene

    render = scene.render
    render.engine = 'CYCLES'

    cy = scene.cycles
    cy.device = 'GPU'

    prefs = bpy.context.preferences.addons['cycles'].preferences
    prefs.compute_device_type = 'OPTIX'
    prefs.get_devices()

    for d in prefs.devices:
        d.use = d.type == 'OPTIX'

    if not any(
        d.use and d.type == 'OPTIX'
        for d in prefs.devices
    ):
        raise RuntimeError("No Cycles OptiX device found")

    cy.samples = args.samples
    cy.use_denoising = False
    cy.use_adaptive_sampling = False
    cy.use_animated_seed = False
    cy.seed = 0

    cy.pixel_filter_type = 'BLACKMAN_HARRIS'
    cy.filter_width = 1.15

    cy.max_bounces = 0
    cy.diffuse_bounces = 0
    cy.glossy_bounces = 0
    cy.transmission_bounces = 0
    cy.transparent_max_bounces = 6
    cy.caustics_reflective = False
    cy.caustics_refractive = False

    render.dither_intensity = 0
    render.film_transparent = False
    render.use_motion_blur = False

    render.resolution_x = args.width
    render.resolution_y = args.height
    render.resolution_percentage = 100

    render.pixel_aspect_x = 1
    render.pixel_aspect_y = 1

    render.fps = FPS
    render.fps_base = 1.

    scene.frame_start = 0
    scene.frame_end = TOTAL_FRAMES-1

    img = render.image_settings
    img.file_format = 'PNG'
    img.color_mode = 'RGB'
    img.color_depth = '8'
    img.compression = 15

    scene.display_settings.display_device = 'sRGB'

    view = scene.view_settings
    view.view_transform = 'Standard'
    view.look = 'None'
    view.exposure = 0.
    view.gamma = 1.

    world = bpy.data.worlds.new("Slate")
    scene.world = world

    if world.node_tree is None:
        world.use_nodes = True

    tree = world.node_tree
    tree.nodes.clear()

    sky = node(tree, "Background", rgba(BG), 1.)
    node(tree, "OutputWorld", sky.outputs[0])

    data = bpy.data.cameras.new(f"{LENS} mm")
    data.type = 'PERSP'
    data.lens = LENS
    data.sensor_width = 36
    data.sensor_fit = 'HORIZONTAL'

    scene.camera = link("Camera", data, CAMERA)
    scene.camera.rotation_euler = (
        math.pi/2-PITCH, 0, 0
    )

    return scene


def parse_frames(s):
    frames = list(dict.fromkeys(
        int(v.strip()) for v in s.split(",")
    ))

    if any(not 0 <= f < TOTAL_FRAMES for f in frames):
        raise argparse.ArgumentTypeError(
            "Expected frames in 0..269"
        )

    return frames


def main():
    p = argparse.ArgumentParser(description=__doc__)

    p.add_argument(
        "--output-dir",
        default="/tmp/wh3_blender/frames_raw",
    )
    p.add_argument("--start-frame", type=int, default=0)
    p.add_argument(
        "--end-frame", type=int, default=TOTAL_FRAMES-1
    )
    p.add_argument("--frames", type=parse_frames)
    p.add_argument("--samples", type=int, default=24)
    p.add_argument("--width", type=int, default=WIDTH)
    p.add_argument("--height", type=int, default=HEIGHT)

    argv = sys.argv

    args = p.parse_args(
        argv[argv.index("--")+1:]
        if "--" in argv
        else ([] if bpy else argv[1:])
    )

    if not args.frames and not (
        0 <= args.start_frame <= args.end_frame < TOTAL_FRAMES
    ):
        p.error("Expected an inclusive frame range in 0..269")

    if min(args.samples, args.width, args.height) < 1:
        p.error("Samples and dimensions must be positive")

    if bpy is None:
        p.error("Use Blender's Python for rendering")

    scene = setup(args)
    build()

    os.makedirs(args.output_dir, exist_ok=True)

    frames = args.frames or range(
        args.start_frame, args.end_frame+1
    )

    for f in frames:
        update_scene(f)
        bpy.context.view_layer.update()

        scene.render.filepath = os.path.join(
            args.output_dir, f"frame_{f:04d}.png"
        )

        bpy.ops.render.render(write_still=True)


if __name__ == "__main__":
    main()
