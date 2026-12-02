Import Rhinoceros 3D files in Blender
=====================================

This add-on uses the `rhino3dm.py` module
(https://github.com/mcneel/rhino3dm) to read in 3dm files.

NURBS tessellation (this fork)
==============================

B-Rep and extrusion faces saved without a render mesh (e.g. Rhino's
"Save Small", or files written by other tools) are tessellated from their
NURBS data, including trimmed faces with holes. Import options:

* **Tessellate NURBS**: *When No Render Mesh* (default), *Always*, or *Never*.
* **Tessellation Tolerance**: max chord deviation as a fraction of the object's
  bounding-box diagonal (default 0.001).

rhino3dm's Python API does not expose trim loops, so `converters/brep_trims.py`
reads them from the Brep's openNURBS binary archive; `converters/tessellate.py`
triangulates each face in UV space with Blender's constrained Delaunay.
Adjacent faces are sampled independently, so tiny gaps can appear along
shared edges; enable *Merge Vertices By Distance* to weld coincident ones.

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
