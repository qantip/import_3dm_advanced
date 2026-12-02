# MIT License
# Copyright (c) 2026 qantip
#
# Watertight tessellation of Brep NURBS data, in the spirit of Rhino's _Mesh:
# * every Brep edge is sampled once in 3D; all faces that use the edge get exactly
#   those points, so neighbouring faces share vertices (no cracks / T-junctions);
# * each face is triangulated in (length-normalized) UV space with Blender's
#   constrained Delaunay, from its shared boundary points plus an interior grid;
# * the result is one mesh per Brep with per-corner UVs and surface normals, and
#   the Brep edges reported so the importer can mark them sharp.

import math
from dataclasses import dataclass

from mathutils import Vector
from mathutils.geometry import delaunay_2d_cdt
from mathutils.kdtree import KDTree

from .brep_trims import read_face_loops, LOOP_SLIT

MAX_DEPTH = 12      # edge refinement depth
MAX_SEGS = 64       # interior grid segments per knot span
MAX_GRID = 400      # interior grid lines per direction
GOLDEN = (math.sqrt(5) - 1) / 2


@dataclass
class MeshParams:
    """Mirrors Rhino's detailed mesh options. Lengths are in file units; 0 disables."""
    rel_tol: float = 0.001          # chord tolerance as fraction of bbox diagonal (used when max_distance == 0)
    max_distance: float = 0.0       # max edge-to-surface distance
    max_angle: float = 0.0          # degrees
    max_aspect: float = 0.0
    min_edge: float = 0.0001
    max_edge: float = 0.0
    min_grid_quads: int = 0
    simple_planes: bool = False


def _xyz(p):
    return (p.X, p.Y, p.Z)


def _mid_dev(a, b, m):
    return math.dist(m, ((a[0] + b[0]) * 0.5, (a[1] + b[1]) * 0.5, (a[2] + b[2]) * 0.5))


def _angle(n1, n2):
    l1 = math.sqrt(n1[0] ** 2 + n1[1] ** 2 + n1[2] ** 2)
    l2 = math.sqrt(n2[0] ** 2 + n2[1] ** 2 + n2[2] ** 2)
    if l1 == 0 or l2 == 0:
        return 0.0
    c = (n1[0] * n2[0] + n1[1] * n2[1] + n1[2] * n2[2]) / (l1 * l2)
    return math.acos(max(-1.0, min(1.0, c)))


def _segments_needed(pa, pb, pm, na, nb, prm):
    """How many pieces a sampled segment should be split into (1 = fine as is)."""
    length = math.dist(pa, pb)
    if length <= prm.min_edge:
        return 1
    n = 1
    dev = _mid_dev(pa, pb, pm)
    if dev > prm.tol:
        n = max(n, math.ceil(math.sqrt(dev / prm.tol)))  # chord error ~ 1/n^2
    if prm.max_angle_rad > 0 and na is not None:
        n = max(n, math.ceil(_angle(na, nb) / prm.max_angle_rad))
    if prm.max_edge > 0:
        n = max(n, math.ceil(length / prm.max_edge))
    if prm.min_edge > 0:
        n = min(n, max(1, int(length / prm.min_edge)))
    return n


class _Builder:
    def __init__(self, brep, prm):
        self.brep = brep
        self.prm = prm
        self.index = {}         # key -> global vertex index
        self.verts = []
        self.edge_cache = {}    # ei -> [(t, key, xyz)]
        self.sharp = set()

    def vid(self, key, xyz):
        i = self.index.get(key)
        if i is None:
            i = self.index[key] = len(self.verts)
            self.verts.append(xyz)
        return i

    def vertex_xyz(self, vi):
        return _xyz(self.brep.Vertices[vi].Location)

    def edge_samples(self, ei, vi_start, vi_end):
        """Sample Brep edge ei once (adaptively, in 3D); cached for every face that uses it."""
        if ei in self.edge_cache:
            return self.edge_cache[ei]
        edge = self.brep.Edges[ei]
        dom = edge.Domain
        prm = self.prm

        def pt(t):
            return _xyz(edge.PointAt(t))

        def tan(t):
            return _xyz(edge.TangentAt(t)) if prm.max_angle_rad > 0 else None

        ts = []
        n0 = 1 if edge.IsLinear() else max(2, edge.SpanCount * max(edge.Degree, 1))

        def refine(ta, tb, depth):
            tm = (ta + tb) * 0.5
            n = _segments_needed(pt(ta), pt(tb), pt(tm), tan(ta), tan(tb), prm)
            if n > 1 and depth < MAX_DEPTH:
                refine(ta, tm, depth + 1)
                refine(tm, tb, depth + 1)
            else:
                ts.append(tb)

        ts.append(dom.T0)
        for i in range(n0):
            refine(dom.T0 + (dom.T1 - dom.T0) * i / n0, dom.T0 + (dom.T1 - dom.T0) * (i + 1) / n0, 0)

        samples = []
        for k, t in enumerate(ts):
            if k == 0:
                key, xyz = ("v", vi_start), self.vertex_xyz(vi_start)
            elif k == len(ts) - 1:
                key, xyz = ("v", vi_end), self.vertex_xyz(vi_end)
            else:
                key, xyz = ("e", ei, k), pt(t)
            samples.append((t, key, xyz))
        ids = [self.vid(key, xyz) for _t, key, xyz in samples]
        for a, b in zip(ids, ids[1:]):
            if a != b:
                self.sharp.add((min(a, b), max(a, b)))
        self.edge_cache[ei] = samples
        return samples


def _trim_uv_fn(trim):
    """Map trim traversal fraction f in [0,1] to (u, v)."""
    lo, hi = trim.t0, trim.t1
    if not (hi > lo):
        lo, hi = trim.curve.Domain.T0, trim.curve.Domain.T1

    def uv(f):
        s = hi - f * (hi - lo) if trim.rev else lo + f * (hi - lo)
        q = trim.curve.PointAt(s)
        return (q.X, q.Y)
    return uv


def _boundary_points(face, trim, bld):
    """[(uv, key, xyz)] along a trim, start included, end excluded."""
    uv = _trim_uv_fn(trim)
    if trim.ei < 0:
        # singular trim (pole): many UV points, one 3D vertex
        key, xyz = ("v", trim.vi0), bld.vertex_xyz(trim.vi0)
        return [(uv(k / 8), key, xyz) for k in range(8)]

    if trim.rev3d:
        samples = bld.edge_samples(trim.ei, trim.vi1, trim.vi0)[::-1]
    else:
        samples = bld.edge_samples(trim.ei, trim.vi0, trim.vi1)
    if len(samples) <= 2:
        return [(uv(0.0), samples[0][1], samples[0][2])]

    # 3D arc length along the trim (through the surface) gives a good fraction guess
    def S(f):
        u, v = uv(f)
        return _xyz(face.PointAt(u, v))

    m = max(16, 8 * len(samples))
    fr = [k / m for k in range(m + 1)]
    pts = [S(f) for f in fr]
    trim_len = [0.0]
    for a, b in zip(pts, pts[1:]):
        trim_len.append(trim_len[-1] + math.dist(a, b))
    edge_len = [0.0]
    for a, b in zip(samples, samples[1:]):
        edge_len.append(edge_len[-1] + math.dist(a[2], b[2]))

    out = [(uv(0.0), samples[0][1], samples[0][2])]
    f_prev = 0.0
    j = 0
    for k in range(1, len(samples) - 1):
        if edge_len[-1] > 0:
            target = edge_len[k] / edge_len[-1] * trim_len[-1]
        else:
            target = k / (len(samples) - 1) * trim_len[-1]
        while j < m - 1 and trim_len[j + 1] < target:
            j += 1
        seg = trim_len[j + 1] - trim_len[j]
        guess = fr[j] + (fr[j + 1] - fr[j]) * ((target - trim_len[j]) / seg if seg > 0 else 0.0)
        # golden-section refine: closest trim point to the shared edge sample
        P = samples[k][2]
        a, b = max(f_prev, guess - 1.5 / m), min(1.0, guess + 1.5 / m)
        c, d = b - GOLDEN * (b - a), a + GOLDEN * (b - a)
        fc, fd = math.dist(S(c), P), math.dist(S(d), P)
        for _ in range(20):
            if fc < fd:
                b, d, fd = d, c, fc
                c = b - GOLDEN * (b - a)
                fc = math.dist(S(c), P)
            else:
                a, c, fc = c, d, fd
                d = a + GOLDEN * (b - a)
                fd = math.dist(S(d), P)
        f_prev = (a + b) * 0.5
        out.append((uv(f_prev), samples[k][1], samples[k][2]))
    return out


def _grid_params(face, direction, prm, planar):
    """Parameters along one direction: knot spans split by curvature/angle/length."""
    spans = list(face.GetSpanVector(direction))
    other = face.Domain(1 - direction)
    probes = [other.T0 + (other.T1 - other.T0) * k / 4 for k in range(5)]

    def uv(s, o):
        return (s, o) if direction == 0 else (o, s)

    params = []
    for a, b in zip(spans, spans[1:]):
        m = (a + b) * 0.5
        n = 1
        for o in probes:
            pa, pb, pm = (_xyz(face.PointAt(*uv(x, o))) for x in (a, b, m))
            na = nb = None
            if prm.max_angle_rad > 0 and not planar:
                na, nb = _xyz(face.NormalAt(*uv(a, o))), _xyz(face.NormalAt(*uv(b, o)))
            n = max(n, _segments_needed(pa, pb, pm, na, nb, prm))
        n = min(n, MAX_SEGS)
        params.extend(a + (b - a) * k / n for k in range(n))
    params.append(spans[-1])
    return params


def _subdivide(params, factor):
    out = []
    for a, b in zip(params, params[1:]):
        out.extend(a + (b - a) * k / factor for k in range(factor))
    out.append(params[-1])
    return out


def _thin(params):
    if len(params) <= MAX_GRID:
        return params
    step = (len(params) - 1) / (MAX_GRID - 1)
    return [params[round(i * step)] for i in range(MAX_GRID)]


def _length_scale(face, direction):
    """Average 3D length per unit parameter, so the CDT works on near-isotropic coords."""
    dom, other = face.Domain(direction), face.Domain(1 - direction)
    total = 0.0
    for o in (other.T0, (other.T0 + other.T1) * 0.5, other.T1):
        prev = None
        for k in range(9):
            s = dom.T0 + (dom.T1 - dom.T0) * k / 8
            p = _xyz(face.PointAt(s, o) if direction == 0 else face.PointAt(o, s))
            if prev:
                total += math.dist(prev, p)
            prev = p
    length = dom.T1 - dom.T0
    return (total / 3.0) / length if length > 0 and total > 0 else 1.0


def _grid_points(face, prm, planar, du, dv, su, sv, coords, polys):
    """Interior grid (u, v) points, minus those hugging the boundary (they only make slivers)."""
    us, vs = _grid_params(face, 0, prm, planar), _grid_params(face, 1, prm, planar)
    while prm.min_grid_quads > 0 and (len(us) - 1) * (len(vs) - 1) < prm.min_grid_quads:
        us, vs = _subdivide(us, 2), _subdivide(vs, 2)
    if prm.max_aspect > 0:
        hu = (du.T1 - du.T0) * su / (len(us) - 1)
        hv = (dv.T1 - dv.T0) * sv / (len(vs) - 1)
        if hv > 0 and hu / hv > prm.max_aspect:
            us = _subdivide(us, math.ceil(hu / hv / prm.max_aspect))
        elif hu > 0 and hv / hu > prm.max_aspect:
            vs = _subdivide(vs, math.ceil(hv / hu / prm.max_aspect))
    us, vs = _thin(us), _thin(vs)
    h = min(min((b - a) * su for a, b in zip(us, us[1:])),
            min((b - a) * sv for a, b in zip(vs, vs[1:])))
    us, vs = us[1:-1], vs[1:-1]  # domain edges come from the trims
    if not (us and vs) or h <= 0:
        return []

    dense = []
    for poly in polys:
        ring = poly + poly[:1]
        for i0, i1 in zip(ring, ring[1:]):
            (u0, v0), (u1, v1) = coords[i0], coords[i1]
            n = max(1, math.ceil(math.hypot((u1 - u0) * su, (v1 - v0) * sv) / (h * 0.25)))
            dense.extend((u0 + (u1 - u0) * k / n, v0 + (v1 - v0) * k / n) for k in range(n))
    kd = KDTree(len(dense))
    for i, (u, v) in enumerate(dense):
        kd.insert((u * su, v * sv, 0.0), i)
    kd.balance()
    return [(u, v) for u in us for v in vs if kd.find((u * su, v * sv, 0.0))[2] > h * 0.4]


def _tessellate_face(fi, face, loops, bld, tris, corner_uv, corner_nrm):
    prm = bld.prm
    du, dv = face.Domain(0), face.Domain(1)
    su, sv = _length_scale(face, 0), _length_scale(face, 1)

    coords, keys, polys = [], [], []
    for ltype, trims in loops:
        if ltype == LOOP_SLIT:
            continue
        poly = []
        for trim in trims:
            poly.extend(_boundary_points(face, trim, bld))
        if len(poly) < 3:
            continue
        polys.append(list(range(len(coords), len(coords) + len(poly))))
        for uvp, key, xyz in poly:
            coords.append(uvp)
            keys.append((key, xyz))
    if not polys:
        return
    n_boundary = len(coords)

    planar = face.IsPlanar()
    if not (planar and prm.simple_planes):
        coords.extend(_grid_points(face, prm, planar, du, dv, su, sv, coords, polys))

    vin = [Vector((u * su, v * sv)) for u, v in coords]
    # output_type 2: keep faces inside constraint loops, inner loops become holes
    vout, _e, cdt_faces, orig_verts, _oe, _of = delaunay_2d_cdt(vin, [], polys, 2, prm.tol * 1e-4, True)

    local_uv = [(c.x / su, c.y / sv) for c in vout]
    gid_cache = {}

    def gid(j):
        # only vertices of kept triangles become mesh vertices; the CDT also returns
        # grid points lying in trimmed-away regions, which would be left loose
        g = gid_cache.get(j)
        if g is None:
            src = next((i for i in orig_verts[j] if i < n_boundary), None)
            if src is not None:
                g = bld.vid(*keys[src])
            else:
                g = bld.vid(("f", fi, j), _xyz(face.PointAt(*local_uv[j])))
            gid_cache[j] = g
        return g

    flip = face.OrientationIsReversed
    w_u = (du.T1 - du.T0) or 1.0
    w_v = (dv.T1 - dv.T0) or 1.0
    for f in cdt_faces:
        f = list(f)
        if flip:
            f.reverse()
        for i in range(1, len(f) - 1):  # CDT gives triangles; fan just in case
            tri = (f[0], f[i], f[i + 1])
            g = [gid(x) for x in tri]
            if len(set(g)) < 3:
                continue  # collapsed at a pole
            tris.append(g)
            for x in tri:
                u, v = local_uv[x]
                corner_uv.append(((u - du.T0) / w_u, (v - dv.T0) / w_v))
                n = face.NormalAt(u, v)
                corner_nrm.append((-n.X, -n.Y, -n.Z) if flip else (n.X, n.Y, n.Z))


def tessellate_brep(brep, prm, faces=None):
    """Tessellate the given face indices (default: all) into one shared-vertex mesh.

    Returns dict(verts, tris, corner_uv, corner_nrm, sharp) or None if the trims
    can't be read. sharp holds (i, j) vertex pairs lying on Brep edges.
    """
    loops = read_face_loops(brep)
    if not loops:
        return None
    bb = brep.GetBoundingBox()
    diag = math.dist(_xyz(bb.Min), _xyz(bb.Max))
    prm.tol = prm.max_distance if prm.max_distance > 0 else max(diag * prm.rel_tol, 1e-9)
    prm.max_angle_rad = math.radians(prm.max_angle)

    bld = _Builder(brep, prm)
    tris, corner_uv, corner_nrm = [], [], []
    for fi in faces if faces is not None else range(len(brep.Faces)):
        if fi in loops:
            _tessellate_face(fi, brep.Faces[fi], loops[fi], bld, tris, corner_uv, corner_nrm)
    if not tris:
        return None
    return dict(verts=bld.verts, tris=tris, corner_uv=corner_uv, corner_nrm=corner_nrm, sharp=bld.sharp)
