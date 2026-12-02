# MIT License
# Copyright (c) 2026 qantip
#
# Tessellates Brep faces into triangles when the .3dm carries no render mesh.
# Per face: sample trim loops in UV (adaptive to a 3D chord tolerance), add an
# interior UV grid sized by surface curvature, run Blender's constrained Delaunay
# triangulation in (roughly length-normalized) UV space, then evaluate to 3D.

import math

from mathutils import Vector
from mathutils.geometry import delaunay_2d_cdt

from .brep_trims import read_face_loops, LOOP_SLIT

MAX_DEPTH = 10      # trim refinement: at most 2**10 segments per initial segment
MAX_SEGS = 64       # interior grid: segments per knot span, per direction
MAX_GRID = 256      # interior grid: lines per direction


def _p(face, u, v):
    pt = face.PointAt(u, v)
    return (pt.X, pt.Y, pt.Z)


def _dist_mid(a, b, m):
    return math.dist(m, ((a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5, (a[2] + b[2]) * 0.5))


def _sample_trim(face, curve, t0, t1, rev, tol):
    """Polyline of UV points along a trim, refined until the 3D chord error <= tol."""
    dom = curve.Domain
    lo, hi = min(t0, t1), max(t0, t1)
    if not (hi > lo):
        lo, hi = dom.T0, dom.T1
    n0 = 1 if curve.IsLinear() else max(4, curve.SpanCount * max(curve.Degree, 1) * 2)

    def uv(t):
        q = curve.PointAt(t)
        return (q.X, q.Y)

    out = [uv(lo)]

    def refine(ta, tb, ua, ub, depth):
        tm = (ta + tb) * 0.5
        um = uv(tm)
        if depth < MAX_DEPTH and _dist_mid(_p(face, *ua), _p(face, *ub), _p(face, *um)) > tol:
            refine(ta, tm, ua, um, depth + 1)
            refine(tm, tb, um, ub, depth + 1)
        else:
            out.append(ub)

    for i in range(n0):
        ta = lo + (hi - lo) * i / n0
        tb = lo + (hi - lo) * (i + 1) / n0
        refine(ta, tb, uv(ta), uv(tb), 0)
    if rev:
        out.reverse()
    return out


def _grid_params(face, direction, tol):
    """Interior parameters along one direction: knot spans split by curvature."""
    spans = list(face.GetSpanVector(direction))
    other = face.Domain(1 - direction)
    probes = [other.T0 + (other.T1 - other.T0) * k / 4 for k in range(5)]

    def pt(s, o):
        return _p(face, s, o) if direction == 0 else _p(face, o, s)

    params = []
    for a, b in zip(spans, spans[1:]):
        m = (a + b) * 0.5
        dev = max(_dist_mid(pt(a, o), pt(b, o), pt(m, o)) for o in probes)
        n = min(MAX_SEGS, max(1, math.ceil(math.sqrt(dev / tol)))) if dev > tol else 1
        params.extend(a + (b - a) * k / n for k in range(n))
    params.append(spans[-1])
    if len(params) > MAX_GRID:
        step = len(params) / MAX_GRID
        params = [params[int(i * step)] for i in range(MAX_GRID)] + [params[-1]]
    return params[1:-1]  # domain edges are covered by the trim loops


def _length_scale(face, direction):
    """Average 3D length per unit parameter, so the CDT works on near-isotropic coords."""
    dom, other = face.Domain(direction), face.Domain(1 - direction)
    total = 0.0
    for o in (other.T0, (other.T0 + other.T1) * 0.5, other.T1):
        prev = None
        for k in range(9):
            s = dom.T0 + (dom.T1 - dom.T0) * k / 8
            p = _p(face, s, o) if direction == 0 else _p(face, o, s)
            if prev:
                total += math.dist(prev, p)
            prev = p
    length = dom.T1 - dom.T0
    return (total / 3.0) / length if length > 0 and total > 0 else 1.0


def tessellate_face(face, loops, tol):
    """Return (points3d, uvs_normalized, triangles) for one Brep face."""
    du, dv = face.Domain(0), face.Domain(1)
    su, sv = _length_scale(face, 0), _length_scale(face, 1)

    coords, polys = [], []
    for ltype, trims in loops:
        if ltype == LOOP_SLIT:
            continue
        poly = []
        for curve, t0, t1, rev in trims:
            pts = _sample_trim(face, curve, t0, t1, rev, tol)
            poly.extend(pts[:-1])  # last point starts the next trim
        if len(poly) < 3:
            continue
        polys.append(list(range(len(coords), len(coords) + len(poly))))
        coords.extend(poly)
    if not polys:
        return [], [], []

    if not face.IsPlanar():
        vs = _grid_params(face, 1, tol)
        coords.extend((u, v) for u in _grid_params(face, 0, tol) for v in vs)

    vin = [Vector((u * su, v * sv)) for u, v in coords]
    # output_type 2: keep faces inside constraint loops, inner loops become holes
    vout, _e, tris, *_ = delaunay_2d_cdt(vin, [], polys, 2, tol * 1e-3)

    pts, uvs = [], []
    for c in vout:
        u, v = c.x / su, c.y / sv
        pts.append(_p(face, u, v))
        uvs.append(((u - du.T0) / (du.T1 - du.T0 or 1.0), (v - dv.T0) / (dv.T1 - dv.T0 or 1.0)))

    flip = face.OrientationIsReversed
    out = []
    for f in tris:
        f = list(f)
        if flip:
            f.reverse()
        for i in range(1, len(f) - 1):  # CDT gives triangles; fan just in case
            out.append([f[0], f[i], f[i + 1]])
    return pts, uvs, out


def tessellate_brep(brep, rel_tol, faces=None):
    """Tessellate the given face indices (default: all).

    rel_tol is the chord tolerance as a fraction of the Brep's bounding-box diagonal.
    Returns {face_index: (points3d, uvs, triangles)}; empty if the trims can't be read.
    """
    loops = read_face_loops(brep)
    if not loops:
        return {}
    bb = brep.GetBoundingBox()
    diag = math.dist((bb.Min.X, bb.Min.Y, bb.Min.Z), (bb.Max.X, bb.Max.Y, bb.Max.Z))
    tol = max(diag * rel_tol, 1e-9)
    result = {}
    for fi in faces if faces is not None else range(len(brep.Faces)):
        if fi in loops:
            result[fi] = tessellate_face(brep.Faces[fi], loops[fi], tol)
    return result
