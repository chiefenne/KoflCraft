"""Write the STEP fixtures of the block benchmark (B2, block grids on
exact CAD faces): elbow.step and barrel_chamber.step.

**elbow.step.** The elbow is the one of the `elbow` template in the benchmark (radius 50 mm,
bend radius 150 mm, 90 degrees, straight legs of 150 mm): an inlet cylinder
along +x from x = -150 to 0, a torus about the z axis through (0, 150, 0)
from the inlet to the outlet, an outlet cylinder along +y from y = 150 to
300 at x = 150, and two planar discs. Lengths are in millimetres (the
reader converts them to metres), so the grid on it must match the
template's grid on its analytic cylinders and torus.

Faces in the order the reader numbers them: 0 inlet cylinder, 1 torus,
2 outlet cylinder, 3 inlet disc, 4 outlet disc. The lateral faces are
seamless (two full-circle loops each), as Parasolid-based systems write
them, so the classifier's wrapping loops are exercised. Every loop runs
with its face on the left seen from outside (ISO 10303-42).

**barrel_chamber.step.** A box chamber [0, 2] x [0, 1] x [0, 0.6] m under
a barrel roof: a cylinder about the x axis through (y, z) = (0.5, zc) whose
arc rises 0.15 above the eaves (z = 0.6) in the middle. Faces 0 roof
(cylinder), 1 floor, 2 side y = 0, 3 side y = 1, 4 end x = 0, 5 end x = 2.
The roof meets each end wall at a circular arc, a sharp curved edge (75
degrees at the eaves, 90 in the middle) that a straight block edge between
its ends must follow and grid nodes on it must slide along; the eaves and
the box edges are straight sharp edges. In metres.

barrel_chamber.json is the benchmark's block topology on it: two blocks,
every wall face on one `step` surface of all six faces.

**split_chamber.step.** The box chamber under the barrel roof again, with
the edges a CAD model adds that the flow does not care about (keep or
relax, B2 step 3): the roof is two cylinder faces split at x = 1 (as
Fusion splits cylinders), the floor two plane faces split at x = 1, and
the edge between the floor and the side y = 0 is a 45 degree chamfer 10 mm
high and deep (a face 14 mm wide, narrower than the grid's 62.5 mm cells).
Faces 0 roof x < 1, 1 roof x > 1, 2 floor x < 1, 3 floor x > 1, 4
chamfer, 5 side y = 0, 6 side y = 1, 7 end x = 0, 8 end x = 2; 21 edges:
two split lines, the chamfer's five edges (three along it, two 14 mm
slivers at its ends) and fourteen sharp box edges. In metres.

split_chamber.json: the barrel topology on it, its bottom corners at the
chamfer's top edge (y = 0, z = 10 mm).

Run: python3 make_step_cases.py (writes the five files beside this script).
"""

import json
import os

HERE = os.path.dirname(os.path.abspath(__file__))


def num(c):
    """A STEP real: the shortest text that reads back as the same double."""
    text = repr(float(c))
    assert "e" not in text and "." in text, text
    return text


class Step:
    def __init__(self):
        self.lines = []

    def add(self, text):
        self.lines.append(text)
        return "#%d" % len(self.lines)

    def point(self, p):
        return self.add("CARTESIAN_POINT('',(%s));" % ",".join(num(c) for c in p))

    def direction(self, d):
        return self.add("DIRECTION('',(%s));" % ",".join(num(c) for c in d))

    def placement(self, origin, axis, ref):
        return self.add(
            "AXIS2_PLACEMENT_3D('',%s,%s,%s);"
            % (self.point(origin), self.direction(axis), self.direction(ref))
        )

    def circle_edge(self, centre, axis, ref, radius):
        """A full circle as one closed edge on one vertex (at centre + r ref)."""
        circle = self.add(
            "CIRCLE('',%s,%.1f);" % (self.placement(centre, axis, ref), radius)
        )
        start = [c + radius * r for c, r in zip(centre, ref)]
        vertex = self.add("VERTEX_POINT('',%s);" % self.point(start))
        return self.add("EDGE_CURVE('',%s,%s,%s,.T.);" % (vertex, vertex, circle))

    def bound(self, edge, forward, outer):
        oriented = self.add(
            "ORIENTED_EDGE('',*,*,%s,%s);" % (edge, ".T." if forward else ".F.")
        )
        loop = self.add("EDGE_LOOP('',(%s));" % oriented)
        kind = "FACE_OUTER_BOUND" if outer else "FACE_BOUND"
        return self.add("%s('',%s,.T.);" % (kind, loop))

    def vertex(self, p):
        return self.add("VERTEX_POINT('',%s);" % self.point(p))

    def line_edge(self, a, b, va, vb):
        """The straight edge from vertex va at a to vb at b."""
        d = [y - x for x, y in zip(a, b)]
        n = sum(c * c for c in d) ** 0.5
        vec = self.add(
            "VECTOR('',%s,%s);" % (self.direction([c / n for c in d]), num(n))
        )
        line = self.add("LINE('',%s,%s);" % (self.point(a), vec))
        return self.add("EDGE_CURVE('',%s,%s,%s,.T.);" % (va, vb, line))

    def arc_edge(self, placement, radius, va, vb):
        """The arc of a circle from va to vb, counter-clockwise about the
        placement's axis."""
        circle = self.add("CIRCLE('',%s,%s);" % (placement, num(radius)))
        return self.add("EDGE_CURVE('',%s,%s,%s,.T.);" % (va, vb, circle))

    def loop(self, edges, outer=True):
        """A face bound of oriented edges [(edge, forward)]."""
        oriented = [
            self.add("ORIENTED_EDGE('',*,*,%s,%s);" % (e, ".T." if f else ".F."))
            for e, f in edges
        ]
        loop = self.add("EDGE_LOOP('',(%s));" % ",".join(oriented))
        kind = "FACE_OUTER_BOUND" if outer else "FACE_BOUND"
        return self.add("%s('',%s,.T.);" % (kind, loop))

    def face(self, name, bounds, surface):
        return self.add(
            "ADVANCED_FACE('%s',(%s),%s,.T.);" % (name, ",".join(bounds), surface)
        )


def elbow():
    s = Step()
    r, bend, leg = 50.0, 150.0, 150.0
    c_in = s.circle_edge((-leg, 0, 0), (1, 0, 0), (0, 0, 1), r)
    c_bend_in = s.circle_edge((0, 0, 0), (1, 0, 0), (0, 0, 1), r)
    c_bend_out = s.circle_edge((bend, bend, 0), (0, 1, 0), (0, 0, 1), r)
    c_out = s.circle_edge((bend, bend + leg, 0), (0, 1, 0), (0, 0, 1), r)
    inlet_cyl = s.add(
        "CYLINDRICAL_SURFACE('',%s,%.1f);"
        % (s.placement((-leg, 0, 0), (1, 0, 0), (0, 0, 1)), r)
    )
    torus = s.add(
        "TOROIDAL_SURFACE('',%s,%.1f,%.1f);"
        % (s.placement((0, bend, 0), (0, 0, 1), (1, 0, 0)), bend, r)
    )
    outlet_cyl = s.add(
        "CYLINDRICAL_SURFACE('',%s,%.1f);"
        % (s.placement((bend, bend, 0), (0, 1, 0), (0, 0, 1)), r)
    )
    inlet_plane = s.add(
        "PLANE('',%s);" % s.placement((-leg, 0, 0), (-1, 0, 0), (0, 0, 1))
    )
    outlet_plane = s.add(
        "PLANE('',%s);" % s.placement((bend, bend + leg, 0), (0, 1, 0), (0, 0, 1))
    )
    # loop directions: see the module text (face left of its loops)
    faces = [
        s.face(
            "inlet_leg",
            [s.bound(c_in, True, True), s.bound(c_bend_in, False, False)],
            inlet_cyl,
        ),
        s.face(
            "bend",
            [s.bound(c_bend_in, True, True), s.bound(c_bend_out, False, False)],
            torus,
        ),
        s.face(
            "outlet_leg",
            [s.bound(c_bend_out, True, True), s.bound(c_out, False, False)],
            outlet_cyl,
        ),
        s.face("inlet", [s.bound(c_in, False, True)], inlet_plane),
        s.face("outlet", [s.bound(c_out, True, True)], outlet_plane),
    ]
    write(s, faces, "elbow", "elbow.step", "90 degree elbow fluid", ".MILLI.")


def barrel_chamber():
    s = Step()
    L, W, h, a = 2.0, 1.0, 0.6, 0.15
    R = (0.25 * W * W + a * a) / (2 * a)
    zc = h + a - R
    A, B, C, D = (0, 0, 0), (L, 0, 0), (L, W, 0), (0, W, 0)
    E, F, G, H = (0, 0, h), (L, 0, h), (L, W, h), (0, W, h)
    v = {k: s.vertex(p) for k, p in zip("ABCDEFGH", (A, B, C, D, E, F, G, H))}
    P = dict(zip("ABCDEFGH", (A, B, C, D, E, F, G, H)))

    def line(x, y):
        return s.line_edge(P[x], P[y], v[x], v[y])

    ab, bc, cd, da = line("A", "B"), line("B", "C"), line("C", "D"), line("D", "A")
    ae, bf, cg, dh = line("A", "E"), line("B", "F"), line("C", "G"), line("D", "H")
    ef, hg = line("E", "F"), line("H", "G")
    # the arcs from y = 0 to y = 1 run counter-clockwise about -x (seen
    # from x < 0 the rise is to the left): placement axis -x
    eh = s.arc_edge(s.placement((0, 0.5 * W, zc), (-1, 0, 0), (0, 0, 1)), R, v["E"], v["H"])
    fg = s.arc_edge(s.placement((L, 0.5 * W, zc), (-1, 0, 0), (0, 0, 1)), R, v["F"], v["G"])
    roof_surface = s.add(
        "CYLINDRICAL_SURFACE('',%s,%s);"
        % (s.placement((0, 0.5 * W, zc), (1, 0, 0), (0, 0, 1)), num(R))
    )

    def plane(origin, normal, ref):
        return s.add("PLANE('',%s);" % s.placement(origin, normal, ref))

    # every loop counter-clockwise seen from outside (the face's normal)
    faces = [
        s.face("roof", [s.loop([(ef, True), (fg, True), (hg, False), (eh, False)])],
               roof_surface),
        s.face("floor", [s.loop([(da, False), (cd, False), (bc, False), (ab, False)])],
               plane(A, (0, 0, -1), (1, 0, 0))),
        s.face("side_y0", [s.loop([(ab, True), (bf, True), (ef, False), (ae, False)])],
               plane(A, (0, -1, 0), (1, 0, 0))),
        s.face("side_y1", [s.loop([(cd, True), (dh, True), (hg, True), (cg, False)])],
               plane(D, (0, 1, 0), (1, 0, 0))),
        s.face("end_x0", [s.loop([(ae, True), (eh, True), (dh, False), (da, True)])],
               plane(A, (-1, 0, 0), (0, 1, 0))),
        s.face("end_x2", [s.loop([(bc, True), (cg, True), (fg, False), (bf, False)])],
               plane(B, (1, 0, 0), (0, 1, 0))),
    ]
    write(s, faces, "chamber", "barrel_chamber.step", "box chamber under a barrel roof", "$")


def split_chamber():
    s = Step()
    L, W, h, a, c = 2.0, 1.0, 0.6, 0.15, 0.01
    R = (0.25 * W * W + a * a) / (2 * a)
    zc = h + a - R
    P = {}
    for i, x in enumerate((0.0, 1.0, 2.0)):
        P["P%d" % i] = (x, c, 0.0)  # floor meets chamfer
        P["D%d" % i] = (x, W, 0.0)  # floor meets side y = 1
        P["E%d" % i] = (x, 0.0, h)  # eaves y = 0
        P["H%d" % i] = (x, W, h)  # eaves y = 1
    for i in (0, 2):
        P["Q%d" % i] = (float(i), 0.0, c)  # chamfer meets side
    v = {k: s.vertex(p) for k, p in sorted(P.items())}
    edges = {}

    def line(x, y):
        edges[(x, y)] = s.line_edge(P[x], P[y], v[x], v[y])

    def arc(x, y, at):
        # from y = 0 to y = 1, counter-clockwise about -x (as the barrel)
        edges[(x, y)] = s.arc_edge(
            s.placement((at, 0.5 * W, zc), (-1, 0, 0), (0, 0, 1)), R, v[x], v[y]
        )

    for x, y in [("P0", "P1"), ("P1", "P2"), ("D0", "D1"), ("D1", "D2"), ("E0", "E1"),
                 ("E1", "E2"), ("H0", "H1"), ("H1", "H2"), ("P1", "D1"), ("Q0", "Q2"),
                 ("P0", "Q0"), ("Q0", "E0"), ("H0", "D0"), ("D0", "P0"),
                 ("P2", "Q2"), ("Q2", "E2"), ("H2", "D2"), ("D2", "P2")]:
        line(x, y)
    arc("E0", "H0", 0.0)
    arc("E1", "H1", 1.0)
    arc("E2", "H2", 2.0)

    def loop(names):
        """A face bound through the vertices `names` in order (closed)."""
        out = []
        for x, y in zip(names, names[1:] + names[:1]):
            if (x, y) in edges:
                out.append((edges[(x, y)], True))
            else:
                out.append((edges[(y, x)], False))
        return s.loop(out)

    def plane(origin, normal, ref):
        return s.add("PLANE('',%s);" % s.placement(origin, normal, ref))

    def roof():
        return s.add(
            "CYLINDRICAL_SURFACE('',%s,%s);"
            % (s.placement((0, 0.5 * W, zc), (1, 0, 0), (0, 0, 1)), num(R))
        )

    k = 0.5 ** 0.5
    # every loop counter-clockwise seen from outside (the face's normal)
    faces = [
        s.face("roof_a", [loop(["E0", "E1", "H1", "H0"])], roof()),
        s.face("roof_b", [loop(["E1", "E2", "H2", "H1"])], roof()),
        s.face("floor_a", [loop(["P0", "D0", "D1", "P1"])],
               plane((0, 0, 0), (0, 0, -1), (1, 0, 0))),
        s.face("floor_b", [loop(["P1", "D1", "D2", "P2"])],
               plane((0, 0, 0), (0, 0, -1), (1, 0, 0))),
        s.face("chamfer", [loop(["Q2", "Q0", "P0", "P1", "P2"])],
               plane((0, 0, c), (0, -k, -k), (1, 0, 0))),
        s.face("side_y0", [loop(["Q0", "Q2", "E2", "E1", "E0"])],
               plane((0, 0, 0), (0, -1, 0), (1, 0, 0))),
        s.face("side_y1", [loop(["D2", "D1", "D0", "H0", "H1", "H2"])],
               plane((0, W, 0), (0, 1, 0), (1, 0, 0))),
        s.face("end_x0", [loop(["P0", "Q0", "E0", "H0", "D0"])],
               plane((0, 0, 0), (-1, 0, 0), (0, 1, 0))),
        s.face("end_x2", [loop(["P2", "D2", "H2", "E2", "Q2"])],
               plane((L, 0, 0), (1, 0, 0), (0, 1, 0))),
    ]
    write(s, faces, "chamber", "split_chamber.step",
          "box chamber under a split barrel roof with a narrow chamfer", "$")


def write(s, faces, name, file_name, description, prefix):
    shell = s.add("CLOSED_SHELL('',(%s));" % ",".join(faces))
    solid = s.add("MANIFOLD_SOLID_BREP('%s',%s);" % (name, shell))
    origin = s.placement((0, 0, 0), (0, 0, 1), (1, 0, 0))
    length = s.add("(LENGTH_UNIT()NAMED_UNIT(*)SI_UNIT(%s,.METRE.));" % prefix)
    angle = s.add("(NAMED_UNIT(*)PLANE_ANGLE_UNIT()SI_UNIT($,.RADIAN.));")
    solid_angle = s.add("(NAMED_UNIT(*)SI_UNIT($,.STERADIAN.)SOLID_ANGLE_UNIT());")
    uncertainty = s.add(
        "UNCERTAINTY_MEASURE_WITH_UNIT(LENGTH_MEASURE(1.E-5),%s,'distance_accuracy_value','');"
        % length
    )
    context = s.add(
        "(GEOMETRIC_REPRESENTATION_CONTEXT(3)GLOBAL_UNCERTAINTY_ASSIGNED_CONTEXT((%s))"
        "GLOBAL_UNIT_ASSIGNED_CONTEXT((%s,%s,%s))REPRESENTATION_CONTEXT('',''));"
        % (uncertainty, length, angle, solid_angle)
    )
    shape = s.add(
        "ADVANCED_BREP_SHAPE_REPRESENTATION('%s',(%s,%s),%s);" % (name, solid, origin, context)
    )
    app = s.add("APPLICATION_CONTEXT('managed model based 3d engineering');")
    product_context = s.add("PRODUCT_CONTEXT('',%s,'mechanical');" % app)
    product = s.add("PRODUCT('%s','%s','',(%s));" % (name, name, product_context))
    formation = s.add("PRODUCT_DEFINITION_FORMATION('','',%s);" % product)
    definition_context = s.add(
        "PRODUCT_DEFINITION_CONTEXT('part definition',%s,'design');" % app
    )
    definition = s.add(
        "PRODUCT_DEFINITION('design','',%s,%s);" % (formation, definition_context)
    )
    pds = s.add("PRODUCT_DEFINITION_SHAPE('','',%s);" % definition)
    s.add("SHAPE_DEFINITION_REPRESENTATION(%s,%s);" % (pds, shape))
    s.add(
        "APPLICATION_PROTOCOL_DEFINITION('international standard',"
        "'ap242_managed_model_based_3d_engineering',2014,%s);" % app
    )
    header = """ISO-10303-21;
HEADER;
FILE_DESCRIPTION(('KoflCraft block benchmark: %s'),'2;1');
FILE_NAME('%s','2026-12-06T00:00:00',(''),(''),'make_step_cases.py','KoflCraft test fixture','');
FILE_SCHEMA(('AP242_MANAGED_MODEL_BASED_3D_ENGINEERING_MIM_LF { 1 0 10303 442 1 1 4 }'));
ENDSEC;
DATA;
""" % (description, file_name)
    body = "".join("#%d=%s\n" % (k + 1, line) for k, line in enumerate(s.lines))
    with open(os.path.join(HERE, file_name), "w") as f:
        f.write(header + body + "ENDSEC;\nEND-ISO-10303-21;\n")


def barrel_topology():
    """barrel_chamber.json: two blocks (x = 0..1, 1..2) whose every wall
    face is on the STEP surface of all six faces of barrel_chamber.step."""
    h = 0.6
    vertices = [[0, 0, 0], [1, 0, 0], [1, 1, 0], [0, 1, 0], [0, 0, h], [1, 0, h],
                [1, 1, h], [0, 1, h], [2, 0, 0], [2, 1, 0], [2, 0, h], [2, 1, h]]
    cells = [16, 16, 12]
    faces = [[4, 5, 6, 7], [5, 10, 11, 6], [0, 1, 2, 3], [1, 8, 9, 2], [0, 3, 7, 4],
             [8, 9, 11, 10], [0, 1, 5, 4], [1, 8, 10, 5], [3, 2, 6, 7], [2, 9, 11, 6]]
    topology = {
        "format": "koflcraft.block-topology",
        "format_version": "1.0",
        "vertices": vertices,
        "edges": [],
        "blocks": [
            {"vertices": [0, 1, 2, 3, 4, 5, 6, 7], "cells": cells},
            {"vertices": [1, 8, 9, 2, 5, 10, 11, 6], "cells": cells},
        ],
        "patches": [{"name": "walls", "faces": faces}],
        "surfaces": [
            {"name": "chamber", "shape": {"kind": "step", "file": "barrel_chamber.step"},
             "faces": faces}
        ],
    }
    with open(os.path.join(HERE, "barrel_chamber.json"), "w") as f:
        json.dump(topology, f, indent=1)
        f.write("\n")


def split_topology():
    """split_chamber.json: the barrel topology on split_chamber.step, its
    bottom corners on the chamfer's top edge (y = 0, z = 10 mm)."""
    with open(os.path.join(HERE, "barrel_chamber.json")) as f:
        topology = json.load(f)
    for p in topology["vertices"]:
        if p[1] == 0 and p[2] == 0:
            p[2] = 0.01
    topology["surfaces"][0]["shape"]["file"] = "split_chamber.step"
    with open(os.path.join(HERE, "split_chamber.json"), "w") as f:
        json.dump(topology, f, indent=1)
        f.write("\n")


if __name__ == "__main__":
    elbow()
    barrel_chamber()
    barrel_topology()
    split_chamber()
    split_topology()
