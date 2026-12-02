Import Rhinoceros 3D files in Blender
=====================================

This add-on uses the `rhino3dm.py` module
(https://github.com/mcneel/rhino3dm) to read in 3dm files.

NURBS tessellation (this fork)
==============================

B-Rep and extrusion faces saved without a render mesh (e.g. Rhino's
"Save Small", or files written by other tools) are tessellated from their
NURBS data, including trimmed faces with holes, similar to Rhino's `_Mesh`:

* Watertight: each Brep edge is sampled once and shared by both faces, so the
  result is one connected mesh per Brep (no cracks or T-junctions).
* Brep edges are marked sharp; faces get exact surface normals and UVs.

Import options (lengths in file units, 0 = off), mirroring Rhino's detailed
mesh options: *Tessellate NURBS* (When No Render Mesh / Always / Never),
*Relative Tolerance*, *Max Edge to Surface Distance*, *Maximum Angle*,
*Maximum Aspect Ratio*, *Minimum/Maximum Edge Length*,
*Minimum Initial Grid Quads*, *Simple Planes*.

rhino3dm's Python API does not expose trim loops, so `converters/brep_trims.py`
reads them from the Brep's openNURBS binary archive; `converters/tessellate.py`
triangulates each face in UV space with Blender's constrained Delaunay.

Requirements
============

This add-on works with Blender 4.2 and later.

Installation
============

On Windows and MacOS you need to download the correct ZIP archive from https://github.com/jesterKing/import_3dm/releases/latest .

1. Download ZIP archive
1. Open Blender preferences
1. Open Add-ons section
1. Click Install... button
1. Select the downloaded ZIP archive
1. Click Install
1. Enable the add-on
