# MIT License
# Copyright (c) 2026 qantip
#
# Reads Brep trim loops that rhino3dm's Python API does not expose.
# rhino3dm can Encode() a Brep to its openNURBS binary archive; this module walks
# that archive (layout per opennurbs_brep_io.cpp, ON_Brep::Write chunk version 3.x)
# and returns, per face, its loops as lists of 2D trim curves in face parameter space.

import base64
import struct
from collections import namedtuple

import rhino3dm as r3d

TCODE_SHORT = 0x80000000
TCODE_OPENNURBS_CLASS = 0x00027FFA
TCODE_OPENNURBS_CLASS_DATA = 0x0002FFFC

LOOP_OUTER, LOOP_INNER, LOOP_SLIT = 1, 2, 3

# curve2d over [t0, t1] (traversed backwards if rev); ei = Brep edge (-1 for
# singular trims at poles); vi0/vi1 = Brep vertices at trim start/end;
# rev3d = trim runs opposite to its edge.
Trim = namedtuple("Trim", "curve t0 t1 rev ei vi0 vi1 rev3d")


class _Reader:
    def __init__(self, buf, pos=0, len8=True):
        self.buf = buf
        self.pos = pos
        self.len8 = len8

    def take(self, fmt):
        vals = struct.unpack_from("<" + fmt, self.buf, self.pos)
        self.pos += struct.calcsize("<" + fmt)
        return vals

    def int(self):
        return self.take("i")[0]

    def ints(self):
        n = self.int()
        return list(self.take("%di" % n)) if n > 0 else []

    def interval(self):
        return self.take("2d")

    def version(self):
        v = self.take("B")[0]
        return v >> 4, v & 15

    def chunk(self):
        """Read a chunk header; return (typecode, body_start, body_end)."""
        tcode = self.take("I")[0]
        value = self.take("q" if self.len8 else "i")[0]
        start = self.pos
        if tcode & TCODE_SHORT:
            return tcode, start, start  # value is data, no body
        self.pos = start + value
        return tcode, start, start + value


def _decode_curve(encoded, class_bytes):
    """Rebuild a rhino3dm curve from one TCODE_OPENNURBS_CLASS chunk."""
    d = dict(encoded)
    d["data"] = base64.b64encode(class_bytes).decode("ascii")
    return r3d.CommonObject.Decode(d)


def read_face_loops(brep):
    """Return {face_index: [(loop_type, [trim, ...]), ...]}.

    Each trim is a Trim tuple. Trims in a loop are in loop order;
    outer loops run counter-clockwise, inner loops clockwise in UV.
    Returns None if the archive layout is not one this reader understands.
    """
    encoded = brep.Encode()
    buf = base64.b64decode(encoded["data"])
    len8 = int(encoded.get("archive3dm", 60)) >= 50

    rd = _Reader(buf, 0, len8)
    tcode, start, end = rd.chunk()
    if tcode != TCODE_OPENNURBS_CLASS:
        return None
    rd.pos = start
    # class chunk holds: UUID chunk, DATA chunk, optional userdata, END chunk
    data = None
    while rd.pos < end:
        tc, s, e = rd.chunk()
        if tc == TCODE_OPENNURBS_CLASS_DATA:
            data = (s, e)
            break
    if data is None:
        return None

    rd.pos = data[0]
    major, _minor = rd.version()
    if major != 3:
        return None  # shortcut: legacy v2 Breps (pre-2002 files) unsupported

    # Brep body is 8 anonymous chunks: C2, C3, S, V, E, T, L, F
    sections = []
    for _ in range(8):
        _tc, s, e = rd.chunk()
        sections.append((s, e))

    # 2D curves
    rd.pos = sections[0][0]
    rd.version()
    curves2d = []
    for _ in range(rd.int()):
        if rd.int() != 1:
            curves2d.append(None)
            continue
        cls_start = rd.pos
        rd.chunk()
        curves2d.append(_decode_curve(encoded, buf[cls_start:rd.pos]))

    # trims (ON_BrepTrim::Write, archive version >= 3)
    rd.pos = sections[5][0]
    rd.version()
    trims = []
    for _ in range(rd.int()):
        _ti, c2i = rd.take("2i")
        proxy_dom = rd.interval()
        ei, vi0, vi1, rev3d, _ttype, _iso, _li = rd.take("7i")
        rd.take("2d")               # tolerance[2]
        rd.interval()               # trim domain (reparametrization only)
        flags = rd.take("8B")
        rd.take("24B")
        rd.take("2d")               # legacy tolerances
        trims.append((c2i, proxy_dom[0], proxy_dom[1], flags[0] == 1, ei, vi0, vi1, rev3d != 0))

    # loops
    rd.pos = sections[6][0]
    rd.version()
    faces = {}
    for _ in range(rd.int()):
        rd.int()                    # loop index
        tis = rd.ints()
        ltype = rd.int()
        fi = rd.int()
        loop = []
        for ti in tis:
            c2i, *rest = trims[ti]
            if 0 <= c2i < len(curves2d) and curves2d[c2i] is not None:
                loop.append(Trim(curves2d[c2i], *rest))
        faces.setdefault(fi, []).append((ltype, loop))
    return faces
