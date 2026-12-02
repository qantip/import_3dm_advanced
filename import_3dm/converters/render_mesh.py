# MIT License

# Copyright (c) 2018-2024 Nathan Letwory, Joel Putnam, Tom Svilans, Lukas Fertig

# Permission is hereby granted, free of charge, to any person obtaining a copy
# of this software and associated documentation files (the "Software"), to deal
# in the Software without restriction, including without limitation the rights
# to use, copy, modify, merge, publish, distribute, sublicense, and/or sell
# copies of the Software, and to permit persons to whom the Software is
# furnished to do so, subject to the following conditions:

# The above copyright notice and this permission notice shall be included in all
# copies or substantial portions of the Software.

# THE SOFTWARE IS PROVIDED "AS IS", WITHOUT WARRANTY OF ANY KIND, EXPRESS OR
# IMPLIED, INCLUDING BUT NOT LIMITED TO THE WARRANTIES OF MERCHANTABILITY,
# FITNESS FOR A PARTICULAR PURPOSE AND NONINFRINGEMENT. IN NO EVENT SHALL THE
# AUTHORS OR COPYRIGHT HOLDERS BE LIABLE FOR ANY CLAIM, DAMAGES OR OTHER
# LIABILITY, WHETHER IN AN ACTION OF CONTRACT, TORT OR OTHERWISE, ARISING FROM,
# OUT OF OR IN CONNECTION WITH THE SOFTWARE OR THE USE OR OTHER DEALINGS IN THE
# SOFTWARE.

import bpy
import rhino3dm as r3d
from . import utils
from . import tessellate
import bpy
import bmesh
import bpy.app

import traceback


def mesh_params(options):
    return tessellate.MeshParams(
        rel_tol=options.get("tessellate_tolerance", 0.001),
        max_distance=options.get("mesh_max_distance", 0.0),
        max_angle=options.get("mesh_max_angle", 0.0),
        max_aspect=options.get("mesh_max_aspect", 0.0),
        min_edge=options.get("mesh_min_edge", 0.0001),
        max_edge=options.get("mesh_max_edge", 0.0),
        min_grid_quads=options.get("mesh_min_grid_quads", 0),
        simple_planes=options.get("mesh_simple_planes", False),
    )


def import_render_mesh(context, ob, name, scale, options):
    # concatenate all meshes from all (brep) faces,
    # adjust vertex indices for faces accordingly
    # first get all render meshes
    og = ob.Geometry
    oa = ob.Attributes

    needs_welding = options.get("merge_by_distance", False)

    msh_tex = list()
    if og.ObjectType == r3d.ObjectType.Extrusion:
        msh = [og.GetMesh(r3d.MeshType.Any)]
    elif og.ObjectType == r3d.ObjectType.Mesh:
        msh = [og]
    elif og.ObjectType == r3d.ObjectType.SubD:
        msh = [r3d.Mesh.CreateFromSubDControlNet(og, False)]
        msh_tex = [r3d.Mesh.CreateFromSubDControlNet(og, True)]
    elif og.ObjectType == r3d.ObjectType.Brep:
        msh = [og.Faces[f].GetMesh(r3d.MeshType.Any) for f in range(len(og.Faces)) if type(og.Faces[f])!=list]

    # build polygons from the NURBS data where the file has no render mesh
    tess = None
    mode = options.get("tessellate_breps", "MISSING")
    if mode != "NEVER" and og.ObjectType in (r3d.ObjectType.Brep, r3d.ObjectType.Extrusion):
        brep = og if og.ObjectType == r3d.ObjectType.Brep else og.ToBrep(True)
        if brep:
            if mode == "ALWAYS" or og.ObjectType == r3d.ObjectType.Extrusion:
                todo = None if mode == "ALWAYS" or not msh[0] else []
            else:
                todo = [i for i, m in enumerate(msh) if not m]
            if todo is None or todo:
                try:
                    tess = tessellate.tessellate_brep(brep, mesh_params(options), todo)
                except Exception:
                    print("tessellation failed for", name)
                    print(traceback.format_exc())
            if tess and todo is None:
                msh = []

    fidx = 0
    faces = []
    vertices = []
    coords = []
    vcls = []

    # now add all faces and vertices to the main lists
    for m in msh:
        if not m:
            continue
        faces.extend([list(map(lambda x: x + fidx, m.Faces[f])) for f in range(len(m.Faces))])

        # Rhino always uses 4 values to describe faces, which can lead to
        # invalid faces in Blender. Tris will have a duplicate index for the 4th
        # value.
        for f in faces:
            if f[-1] == f[-2]:
                del f[-1]

        fidx = fidx + len(m.Vertices)
        vertices.extend([(m.Vertices[v].X * scale, m.Vertices[v].Y * scale, m.Vertices[v].Z * scale) for v in range(len(m.Vertices))])
        coords.extend([(m.TextureCoordinates[v].X, m.TextureCoordinates[v].Y) for v in range(len(m.TextureCoordinates))])
        vcls.extend((m.VertexColors[v][0], m.VertexColors[v][1], m.VertexColors[v][2], m.VertexColors[v][3]) for v in range(len(m.VertexColors)))

    corner_uvs = corner_nrm = None
    sharp = set()
    if tess:
        # tessellated part has per-corner UVs/normals; give render-mesh corners theirs too
        if len(coords) == len(vertices):
            corner_uvs = [coords[i] for f in faces for i in f]
        else:
            corner_uvs = [(0.0, 0.0)] * sum(len(f) for f in faces)
        corner_nrm = [(0.0, 0.0, 0.0)] * len(corner_uvs)  # zero = keep Blender's normal
        corner_uvs += tess["corner_uv"]
        corner_nrm += tess["corner_nrm"]
        faces.extend([[i + fidx for i in t] for t in tess["tris"]])
        sharp = {(i + fidx, j + fidx) for i, j in tess["sharp"]}
        fidx = fidx + len(tess["verts"])
        vertices.extend((x * scale, y * scale, z * scale) for x, y, z in tess["verts"])

    tags = utils.create_tag_dict(oa.Id, oa.Name)
    mesh = utils.get_or_create_iddata(context.blend_data.meshes, tags, None)
    mesh.clear_geometry()
    mesh.from_pydata(vertices, [], faces, shade_flat=False)

    if corner_nrm and len(mesh.loops) == len(corner_nrm):
        # Brep edges are creases; inside a face use the exact surface normals
        for e in mesh.edges:
            a, b = e.vertices
            if (min(a, b), max(a, b)) in sharp:
                e.use_edge_sharp = True
        mesh.normals_split_custom_set(corner_nrm)

    coords_tex = list()
    for mt in msh_tex:
        if not mt:
            continue
        coords_tex.extend([(mt.TextureCoordinates[v].X, mt.TextureCoordinates[v].Y) for v in range(len(mt.TextureCoordinates))])
    if corner_uvs:
        coords_tex = corner_uvs

    if mesh.loops:  # and len(coords) == len(vertices):
        # todo:
        # * check for multiple mappings and handle them
        # * get mapping name (missing from rhino3dm)
        # * rhino assigns a default mapping to unmapped objects, so if nothing is specified, this will be imported

        #create a new uv_layer and copy texcoords from input mesh
        mesh.uv_layers.new(name="RhinoUVMap")

        if sum(len(x) for x in faces) == len(mesh.uv_layers["RhinoUVMap"].data):
            uvl = mesh.uv_layers["RhinoUVMap"].data[:]

            for loop in mesh.loops:
                try:
                    if coords_tex:
                        uvl[loop.index].uv = coords_tex[loop.index]
                    elif coords:
                        # print(loop.index, loop.vertex_index, len(uvl), len(coords))
                        uvl[loop.index].uv = coords[loop.vertex_index]
                    else:
                        print("no tex coords")
                except IndexError:
                    print(name)
                    print(traceback.format_exc())

            mesh.validate()
            mesh.update()

        else:
            #in case there was a data mismatch, cleanup the created layer
            mesh.uv_layers.remove(mesh.uv_layers["RhinoUVMap"])

    if len(vcls) == len(vertices):
        mesh.attributes.new("RhinoColor", "FLOAT_COLOR", "POINT")
        rcl = mesh.attributes["RhinoColor"]
        for i in range(len(vcls)):
            vcl = vcls[i]
            rcl.data[i].color =  (vcl[0] / 255.0, vcl[1] / 255.0, vcl[2] / 255.0, vcl[3] / 255.0)

        mesh.validate()
        mesh.update()

    if needs_welding:
        bm = bmesh.new()
        bm.from_mesh(mesh)
        merge_distance = options.get("merge_distance", 0.0001)
        bmesh.ops.remove_doubles(bm, verts=bm.verts, dist=merge_distance)
        bm.to_mesh(mesh)
        bm.free()
        if bpy.app.version >= (4, 1):
            mesh.set_sharp_from_angle(angle=0.523599) # 30deg
        else:
            mesh.use_auto_smooth = True

    # done, now add object to blender
    return mesh
