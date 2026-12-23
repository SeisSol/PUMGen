# SPDX-FileCopyrightText: 2026 SeisSol Group
#
# SPDX-License-Identifier: BSD-3-Clause

"""Generate the mesh fixtures and the reference PUML files for the regression tests.

Run from this directory: python3 generate.py
Requires the gmsh Python API, numpy, h5py and netCDF4. The reference files are computed
from the gmsh model directly, i.e. independently of PUMGen.
"""

import itertools
import os
import struct

import gmsh
import h5py
import netCDF4
import numpy as np

# local face numbering of a tetrahedron as used by SeisSol
FACE_NODES = [(1, 0, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3)]

WIDTH, DEPTH, LAYER = 2.0, 1.0, 0.25
# OpenCASCADE enlarges bounding boxes slightly, so classify with a generous tolerance
TOL = 1e-3
FREE_SURFACE, INTERFACE, ABSORBING, PERIODIC = 101, 103, 105, 106


def boundary_offset(tag):
    return tag - 100 if tag >= 100 else tag


def build_model(size_top, size_bottom):
    gmsh.model.add("layered")
    top = gmsh.model.occ.addBox(0, 0, -LAYER, WIDTH, WIDTH, LAYER)
    bottom = gmsh.model.occ.addBox(0, 0, -DEPTH, WIDTH, WIDTH, DEPTH - LAYER)
    gmsh.model.occ.fragment([(3, top)], [(3, bottom)])
    gmsh.model.occ.synchronize()

    for dim, tag in gmsh.model.getEntities(3):
        zmin = gmsh.model.getBoundingBox(dim, tag)[2]
        gmsh.model.addPhysicalGroup(3, [tag], 1 if zmin > -LAYER - TOL else 2)

    groups = {FREE_SURFACE: [], INTERFACE: [], ABSORBING: []}
    for dim, tag in gmsh.model.getEntities(2):
        _, _, zmin, _, _, zmax = gmsh.model.getBoundingBox(dim, tag)
        if zmin > -TOL:
            groups[FREE_SURFACE].append(tag)
        elif abs(zmin + LAYER) < TOL and abs(zmax + LAYER) < TOL:
            groups[INTERFACE].append(tag)
        else:
            groups[ABSORBING].append(tag)
    for physical, tags in groups.items():
        gmsh.model.addPhysicalGroup(2, tags, physical)

    for dim, tag in gmsh.model.getEntities(0):
        z = gmsh.model.getValue(dim, tag, [])[2]
        gmsh.model.mesh.setSize([(dim, tag)], size_bottom if z < -LAYER - TOL else size_top)

    gmsh.model.mesh.generate(3)


def physical_of(dim, tag):
    physicals = gmsh.model.getPhysicalGroupsForEntity(dim, tag)
    return int(physicals[0]) if len(physicals) > 0 else 0


def reference_data():
    """Mesh data in the layout PUMGen writes: vertices by node tag, cells in file order."""
    node_tags, coords, _ = gmsh.model.mesh.getNodes()
    order = np.argsort(node_tags)
    node_tags = node_tags[order]
    assert np.array_equal(node_tags, np.arange(1, len(node_tags) + 1)), "expected dense node tags"
    vertices = coords.reshape(-1, 3)[order]

    face_bc = {}
    for dim, tag in gmsh.model.getEntities(2):
        physical = physical_of(dim, tag)
        if physical == 0:
            continue
        types, _, nodes = gmsh.model.mesh.getElements(dim, tag)
        for element_type, element_nodes in zip(types, nodes):
            _, _, _, num_nodes, _, _ = gmsh.model.mesh.getElementProperties(element_type)
            for tri in np.asarray(element_nodes).reshape(-1, num_nodes):
                face_bc[frozenset(int(v) for v in tri[:3])] = boundary_offset(physical)

    cells, groups, boundary = [], [], []
    for dim, tag in gmsh.model.getEntities(3):
        physical = physical_of(dim, tag)
        types, _, nodes = gmsh.model.mesh.getElements(dim, tag)
        for element_type, element_nodes in zip(types, nodes):
            _, _, _, num_nodes, _, _ = gmsh.model.mesh.getElementProperties(element_type)
            for tet in np.asarray(element_nodes).reshape(-1, num_nodes):
                code = 0
                for face, local in enumerate(FACE_NODES):
                    bc = face_bc.get(frozenset(int(tet[i]) for i in local), 0)
                    code |= bc << (8 * face)
                cells.append(tet - 1)
                groups.append(physical)
                boundary.append(code)
    return vertices, np.asarray(cells), np.asarray(groups), np.asarray(boundary)


def periodic_identification(num_vertices):
    """Each vertex is identified with the smallest vertex index of its periodic class."""
    parent = list(range(num_vertices))

    def find(v):
        while parent[v] != v:
            parent[v] = parent[parent[v]]
            v = parent[v]
        return v

    for dim in range(3):
        for _, tag in gmsh.model.getEntities(dim):
            master, nodes, master_nodes, _ = gmsh.model.mesh.getPeriodicNodes(dim, tag)
            if master == tag:
                continue
            for node, master_node in zip(nodes, master_nodes):
                a, b = find(int(node) - 1), find(int(master_node) - 1)
                parent[max(a, b)] = min(a, b)
    return np.array([find(v) for v in range(num_vertices)])


def write_reference(path, mesh_file, periodic=False):
    """Reference PUML data from a written mesh file, so coordinates match their text form."""
    gmsh.clear()
    gmsh.open(mesh_file)
    vertices, cells, groups, boundary = reference_data()
    with h5py.File(path, "w") as out:
        out.create_dataset("connect", data=cells.astype("<u8"))
        out.create_dataset("geometry", data=vertices.astype("<f8"))
        out.create_dataset("group", data=groups.astype("<i4"))
        out.create_dataset("boundary", data=boundary.astype("<i4"))
        if periodic:
            out.create_dataset("identify", data=periodic_identification(len(vertices)).astype("<u8"))


def read_msh41_ascii(path):
    """The nodes by tag and the node tags of the three-dimensional elements in the order of the
    file, read from an ASCII MSH 4.1 file without gmsh."""
    lines = open(path).read().split("\n")
    nodes = {}
    cells = []
    i = 0
    while i < len(lines):
        if lines[i] == "$Nodes":
            blocks = int(lines[i + 1].split()[0])
            i += 2
            for _ in range(blocks):
                count = int(lines[i].split()[3])
                tags = [int(lines[i + 1 + k]) for k in range(count)]
                for k in range(count):
                    nodes[tags[k]] = [float(x) for x in lines[i + 1 + count + k].split()[:3]]
                i += 1 + 2 * count
        elif lines[i] == "$Elements":
            blocks = int(lines[i + 1].split()[0])
            i += 2
            for _ in range(blocks):
                dim, _, _, count = (int(x) for x in lines[i].split())
                if dim == 3:
                    cells.extend([int(x) for x in lines[i + 1 + k].split()[1:]] for k in range(count))
                i += 1 + count
        else:
            i += 1
    return nodes, cells


def order_of_vertices(points):
    """The order of the vertices where PUMGen joins those of several parts of a mesh: sorted by their
    coordinates without the last four bits."""
    rounded = (np.asarray(points, dtype="f8").view("u8") & np.uint64(0xFFFFFFFFFFFFFFF0)).view("f8")
    return np.lexsort(rounded.T[::-1])


def write_high_order_reference(path, mesh_file, linear_reference):
    """Reference of a mesh of order 2 whose vertices are the ones of the linear reference: the
    other nodes of every cell, in the order of gmsh, with their offsets and the orders."""
    nodes, cells = read_msh41_ascii(mesh_file)
    with h5py.File(linear_reference, "r") as linear:
        connect = linear["connect"][...]
        datasets = {name: linear[name][...] for name in ("connect", "geometry", "group", "boundary")}
    # the vertices are the nodes which are vertices of a cell, numbered in the order of their tags;
    # they have to give the linear reference
    vertex = {tag: i for i, tag in enumerate(sorted({tag for cell in cells for tag in cell[:4]}))}
    assert all([vertex[tag] for tag in cell[:4]] == list(connect[c]) for c, cell in enumerate(cells))
    geometry = [x for cell in cells for tag in cell[4:] for x in nodes[tag]]
    offsets = np.cumsum([0] + [3 * (len(cell) - 4) for cell in cells])
    with h5py.File(path, "w") as out:
        for name, data in datasets.items():
            out.create_dataset(name, data=data)
        out.create_dataset("geometry_ho", data=np.array(geometry, dtype="<f8"))
        out["geometry_ho"].attrs.create("node-ordering", "gmsh", dtype=h5py.string_dtype("ascii"))
        out.create_dataset("geometry_ho_offsets", data=offsets.astype("<u8"))
        out.create_dataset("order", data=np.full(len(cells), 2, dtype="u1"))


def write_mesh(path, version, binary=False):
    gmsh.option.setNumber("Mesh.MshFileVersion", version)
    gmsh.option.setNumber("Mesh.Binary", 1 if binary else 0)
    gmsh.write(path)
    gmsh.option.setNumber("Mesh.Binary", 0)


# nodes per element type, for the element types in the fixtures
ELEMENT_NODES = {15: 1, 1: 2, 2: 3, 4: 4, 8: 3, 9: 6, 11: 10}


def convert_binary(source, target, byte_order, size_bytes):
    """Rewrites a binary MSH 4.1 file (as written by gmsh: little endian, 8-byte sizes) with
    another byte order ("<" or ">") and size of size_t (4 or 8)."""
    with open(source, "rb") as f:
        data = f.read()
    pos = 0
    out = bytearray()
    size_format = "Q" if size_bytes == 8 else "I"

    def line():
        nonlocal pos
        end = data.index(b"\n", pos)
        text = data[pos:end]
        pos = end + 1
        return text

    def get(fmt, count=1):
        nonlocal pos
        fmt = f"<{count}{fmt}"
        values = struct.unpack_from(fmt, data, pos)
        pos += struct.calcsize(fmt)
        out.extend(struct.pack(byte_order + fmt[1:].replace("Q", size_format), *values))
        return values

    def sizes(count=1):
        return get("Q", count)

    assert line() == b"$MeshFormat" and line() == b"4.1 1 8"
    out.extend(f"$MeshFormat\n4.1 1 {size_bytes}\n".encode())
    assert get("i")[0] == 1
    assert line() == b""
    out.extend(b"\n")
    while pos < len(data):
        text = line()
        out.extend(text + b"\n")
        if text == b"$MeshFormat":
            continue
        if text == b"$Entities":
            counts = sizes(4)
            for kind, count in enumerate(counts):
                for _ in range(count):
                    get("i")
                    get("d", 3 if kind == 0 else 6)
                    get("i", sizes()[0])
                    if kind > 0:
                        get("i", sizes()[0])
        elif text == b"$Nodes":
            num_blocks = sizes(4)[0]
            for _ in range(num_blocks):
                dim, _, parametric = get("i", 3)
                count = sizes()[0]
                sizes(count)
                get("d", count * (3 + (dim if parametric else 0)))
        elif text == b"$Elements":
            num_blocks = sizes(4)[0]
            for _ in range(num_blocks):
                _, _, element_type = get("i", 3)
                count = sizes()[0]
                sizes(count * (1 + ELEMENT_NODES[element_type]))
        elif text == b"$Periodic":
            for _ in range(sizes()[0]):
                get("i", 3)
                get("d", sizes()[0])
                sizes(2 * sizes()[0])
        elif text.startswith(b"$End"):
            continue
        else:
            raise ValueError(f"unexpected section {text}")
        assert line() == b""
        end = line()
        assert end == b"$End" + text[1:]
        out.extend(b"\n" + end + b"\n")
    with open(target, "wb") as f:
        f.write(out)


def counts_exercise_chunking(count):
    # the element/vertex counts are chosen such that the default chunk distribution differs
    # from a ceil-based one for 3 and for 4 ranks
    return count % 3 == 1 and count % 4 in (1, 2)


def generate_layered():
    for size_top in itertools.count(0.2, 0.0025):
        gmsh.clear()
        build_model(size_top, 2.0 * size_top)
        vertices, cells, _, _ = reference_data()
        if counts_exercise_chunking(len(cells)) and counts_exercise_chunking(len(vertices)):
            break
    print(f"layered: {len(cells)} cells, {len(vertices)} vertices, size {size_top:.4f}")

    write_mesh("layered-v41.msh", 4.1)
    write_mesh("layered-binary-v41.msh", 4.1, binary=True)
    write_mesh("layered-v22.msh", 2.2)
    gmsh.write("layered.neu")
    write_reference("layered.puml.h5", "layered-v41.msh")


def generate_coarse():
    gmsh.clear()
    build_model(0.5, 1.0)
    vertices, cells, _, _ = reference_data()
    print(f"coarse: {len(cells)} cells, {len(vertices)} vertices")

    write_mesh("coarse-v41.msh", 4.1)
    write_mesh("coarse-binary-v41.msh", 4.1, binary=True)

    # dense node tags that do not start at 1
    node_tags, _, _ = gmsh.model.mesh.getNodes()
    gmsh.model.mesh.renumberNodes(node_tags, node_tags + 1000)
    write_mesh("coarse-offset-v41.msh", 4.1)
    gmsh.model.mesh.renumberNodes(node_tags + 1000, node_tags)

    gmsh.model.mesh.setOrder(2)
    write_mesh("coarse-o2-v41.msh", 4.1)
    write_mesh("coarse-o2-binary-v41.msh", 4.1, binary=True)
    write_mesh("coarse-o2-v22.msh", 2.2)
    gmsh.model.mesh.setOrder(1)

    gmsh.model.mesh.partition(2)
    write_mesh("coarse-partitioned-v41.msh", 4.1)

    # the converter reproduces gmsh's layout exactly before it is used for other layouts
    convert_binary("coarse-binary-v41.msh", "coarse-binary-copy.msh", "<", 8)
    with open("coarse-binary-v41.msh", "rb") as a, open("coarse-binary-copy.msh", "rb") as b:
        assert a.read() == b.read()
    os.remove("coarse-binary-copy.msh")
    convert_binary("coarse-binary-v41.msh", "coarse-binary-bigendian-v41.msh", ">", 8)
    convert_binary("coarse-binary-v41.msh", "coarse-binary-size4-v41.msh", "<", 4)
    with open("coarse-binary-v41.msh", "rb") as f:
        data = f.read()
    with open("coarse-binary-truncated-v41.msh", "wb") as f:
        f.write(data[: data.index(b"$Elements") + 400])

    write_reference("coarse.puml.h5", "coarse-v41.msh")
    write_high_order_reference("coarse-o2.puml.h5", "coarse-o2-v41.msh", "coarse.puml.h5")


def generate_periodic():
    gmsh.clear()
    gmsh.model.add("periodic")
    gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
    gmsh.model.occ.synchronize()
    translation = [1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    left = [tag for _, tag in gmsh.model.getEntitiesInBoundingBox(-TOL, -TOL, -TOL, TOL, 1 + TOL, 1 + TOL, 2)]
    right = [tag for _, tag in gmsh.model.getEntitiesInBoundingBox(1 - TOL, -TOL, -TOL, 1 + TOL, 1 + TOL, 1 + TOL, 2)]
    gmsh.model.mesh.setPeriodic(2, right, left, translation)
    gmsh.model.addPhysicalGroup(3, [1], 1)
    others = [tag for _, tag in gmsh.model.getEntities(2) if tag not in left + right]
    gmsh.model.addPhysicalGroup(2, others, FREE_SURFACE)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.4)
    gmsh.model.mesh.generate(3)
    write_mesh("periodic-v41.msh", 4.1)
    write_mesh("periodic-binary-v41.msh", 4.1, binary=True)
    gmsh.option.setNumber("Mesh.SaveParametric", 1)
    write_mesh("periodic-parametric-v41.msh", 4.1)
    gmsh.option.setNumber("Mesh.SaveParametric", 0)
    write_reference("periodic.puml.h5", "periodic-v41.msh", periodic=True)


def generate_periodic_tiny():
    """A periodic cube of as few vertices as gmsh makes, to be converted on more ranks than it has
    vertices."""
    gmsh.clear()
    gmsh.model.add("periodic-tiny")
    gmsh.model.occ.addBox(0, 0, 0, 1, 1, 1)
    gmsh.model.occ.synchronize()
    translation = [1, 0, 0, 1, 0, 1, 0, 0, 0, 0, 1, 0, 0, 0, 0, 1]
    left = [tag for _, tag in gmsh.model.getEntitiesInBoundingBox(-TOL, -TOL, -TOL, TOL, 1 + TOL, 1 + TOL, 2)]
    right = [tag for _, tag in gmsh.model.getEntitiesInBoundingBox(1 - TOL, -TOL, -TOL, 1 + TOL, 1 + TOL, 1 + TOL, 2)]
    gmsh.model.mesh.setPeriodic(2, right, left, translation)
    gmsh.model.addPhysicalGroup(3, [1], 1)
    others = [tag for _, tag in gmsh.model.getEntities(2) if tag not in left + right]
    gmsh.model.addPhysicalGroup(2, others, FREE_SURFACE)
    # the eight corners only
    for _, curve in gmsh.model.getEntities(1):
        gmsh.model.mesh.setTransfiniteCurve(curve, 2)
    for _, surface in gmsh.model.getEntities(2):
        gmsh.model.mesh.setTransfiniteSurface(surface)
    gmsh.model.mesh.setTransfiniteVolume(1)
    gmsh.model.mesh.generate(3)
    write_mesh("periodic-tiny-v41.msh", 4.1)
    write_mesh("periodic-tiny-binary-v41.msh", 4.1, binary=True)
    write_reference("periodic-tiny.puml.h5", "periodic-tiny-v41.msh", periodic=True)


def generate_periodic_blocks():
    """A flat box of two by two blocks which is periodic in x and y. The parts of its sides take turns
    in being the copy, such that two of its four edges along z are linked to two others each, and
    the others to none."""
    gmsh.clear()
    gmsh.model.add("periodic-blocks")
    width, height = 0.5, 0.25
    blocks = [(3, gmsh.model.occ.addBox(x, y, 0, width, width, height)) for x in (0, width) for y in (0, width)]
    gmsh.model.occ.fragment(blocks[:1], blocks[1:])
    gmsh.model.occ.synchronize()

    def side(lower, upper):
        ((_, tag),) = gmsh.model.getEntitiesInBoundingBox(*(x - TOL for x in lower), *(x + TOL for x in upper), 2)
        return tag

    def make_periodic(copy, original, x, y):
        gmsh.model.mesh.setPeriodic(2, [copy], [original], [1, 0, 0, x, 0, 1, 0, y, 0, 0, 1, 0, 0, 0, 0, 1])

    left = [side((0, y, 0), (0, y + width, height)) for y in (0, width)]
    right = [side((1, y, 0), (1, y + width, height)) for y in (0, width)]
    front = [side((x, 0, 0), (x + width, 0, height)) for x in (0, width)]
    back = [side((x, 1, 0), (x + width, 1, height)) for x in (0, width)]
    make_periodic(right[0], left[0], 1, 0)
    make_periodic(left[1], right[1], -1, 0)
    make_periodic(back[0], front[0], 0, 1)
    make_periodic(front[1], back[1], 0, -1)
    gmsh.model.addPhysicalGroup(3, [tag for _, tag in gmsh.model.getEntities(3)], 1)
    gmsh.model.addPhysicalGroup(2, left + right + front + back, PERIODIC)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.3)
    gmsh.model.mesh.generate(3)
    write_mesh("periodic-blocks-v41.msh", 4.1)
    write_reference("periodic-blocks.puml.h5", "periodic-blocks-v41.msh", periodic=True)


TINY_V41 = """$MeshFormat
4.1 0 8
$EndMeshFormat
$Entities
0 0 0 1
1 0 0 0 1 1 1 1 7 0
$EndEntities
$Nodes
1 4 1 4
3 1 0 4
1
2
3
4
0 0 0
1 0 0
0 1 0
0 0 1
$EndNodes
$Elements
1 1 1 1
3 1 4 1
1 1 2 3 4
$EndElements
"""

# the tetrahedron with a fault, which has one of its faces, and a second one without any cell
TINY_FAULT_V41 = """$MeshFormat
4.1 0 8
$EndMeshFormat
$Entities
0 0 1 1
1 0 0 0 1 1 1 1 165 0
1 0 0 0 1 1 1 1 7 0
$EndEntities
$Nodes
1 5 1 5
3 1 0 5
1
2
3
4
5
0 0 0
1 0 0
0 1 0
0 0 1
1 1 1
$EndNodes
$Elements
2 3 1 3
2 1 2 2
1 1 3 2
2 2 3 5
3 1 4 1
3 1 2 3 4
$EndElements
"""

TINY_V22 = """$MeshFormat
2.2 0 8
$EndMeshFormat
$Nodes
4
1 0 0 0
2 1 0 0
3 0 1 0
4 0 0 1
$EndNodes
$Elements
1
1 4 2 7 1 1 2 3 4
$EndElements
"""


def tiny_binary(node_tags, element_nodes, node_header=(1, 4, 1, 4)):
    """The single tetrahedron of TINY_V41 as binary MSH 4.1 file."""
    data = b"$MeshFormat\n4.1 1 8\n" + struct.pack("<i", 1) + b"\n$EndMeshFormat\n"
    data += b"$Entities\n" + struct.pack("<4Q", 0, 0, 0, 1)
    data += struct.pack("<i6dQiQ", 1, 0, 0, 0, 1, 1, 1, 1, 7, 0) + b"\n$EndEntities\n"
    data += b"$Nodes\n" + struct.pack("<4Q", *node_header) + struct.pack("<3iQ", 3, 1, 0, 4)
    data += struct.pack("<4Q", *node_tags)
    data += struct.pack("<12d", 0, 0, 0, 1, 0, 0, 0, 1, 0, 0, 0, 1) + b"\n$EndNodes\n"
    data += b"$Elements\n" + struct.pack("<4Q", 1, 1, 1, 1) + struct.pack("<3iQ", 3, 1, 4, 1)
    data += struct.pack("<5Q", 1, *element_nodes) + b"\n$EndElements\n"
    return data


def generate_tiny():
    variants = {
        "tiny-v41.msh": TINY_V41,
        "tiny-nophysical-v41.msh": TINY_V41.replace("1 0 0 0 1 1 1 1 7 0", "1 0 0 0 1 1 1 0 0"),
        "tiny-v40.msh": TINY_V41.replace("4.1 0 8", "4 0 8"),
        "tiny-truncated-v41.msh": TINY_V41.split("$Elements")[0] + "$Elements\n1 1 1 1\n3 1 4 1\n1 1 2\n",
        "tiny-badnumber-v41.msh": TINY_V41.replace("1 0 0\n0 1 0", "1 abc 0\n0 1 0"),
        "tiny-unknowntype-v41.msh": TINY_V41.replace("3 1 4 1\n", "3 1 999 1\n"),
        "tiny-sparse-v41.msh": TINY_V41.replace("1 4 1 4\n", "1 4 1 5\n")
        .replace("3\n4\n0 0 0", "3\n5\n0 0 0")
        .replace("1 1 2 3 4\n", "1 1 2 3 5\n"),
        "tiny-duplicate-v41.msh": TINY_V41.replace("1\n2\n3\n4\n", "1\n2\n2\n4\n"),
        "tiny-badnode-v41.msh": TINY_V41.replace("1 1 2 3 4\n", "1 1 2 3 9\n"),
        "tiny-fault-v41.msh": TINY_FAULT_V41,
        "tiny-v22.msh": TINY_V22,
        "tiny-duplicate-v22.msh": TINY_V22.replace("3 0 1 0", "2 0 1 0"),
        "tiny-badnode-v22.msh": TINY_V22.replace("1 2 3 4\n$EndElements", "1 2 3 9\n$EndElements"),
        "tiny-duplicateface-v22.msh": TINY_V22.replace(
            "1\n1 4 2 7 1 1 2 3 4\n", "3\n1 4 2 7 1 1 2 3 4\n2 2 2 101 1 1 3 2\n3 2 2 105 1 2 1 3\n"
        ),
    }
    for name, content in variants.items():
        with open(name, "w") as out:
            out.write(content)
    binary_variants = {
        "tiny-binary-v41.msh": tiny_binary((1, 2, 3, 4), (1, 2, 3, 4)),
        "tiny-binary-duplicate-v41.msh": tiny_binary((1, 2, 2, 4), (1, 2, 3, 4)),
        "tiny-binary-badnode-v41.msh": tiny_binary((1, 2, 3, 4), (1, 2, 3, 9)),
        "tiny-binary-sparse-v41.msh": tiny_binary((1, 2, 3, 5), (1, 2, 3, 5), (1, 4, 1, 5)),
    }
    for name, content in binary_variants.items():
        with open(name, "wb") as out:
            out.write(content)
    write_reference("tiny.puml.h5", "tiny-v41.msh")
    gmsh.clear()
    gmsh.open("tiny-fault-v41.msh")
    write_mesh("tiny-fault-binary-v41.msh", 4.1, binary=True)


# the faces of the cells in the numbering of PUML, as the specification of the file format has them
FACES = {
    "tet": [(1, 0, 2), (0, 1, 3), (1, 2, 3), (2, 0, 3)],
    "hex": [(0, 4, 7, 3), (1, 2, 6, 5), (0, 1, 5, 4), (3, 7, 6, 2), (0, 3, 2, 1), (4, 5, 6, 7)],
    "wedge": [(0, 2, 1), (3, 4, 5), (0, 1, 4, 3), (1, 2, 5, 4), (2, 0, 3, 5)],
    "pyramid": [(0, 3, 2, 1), (0, 1, 4), (1, 2, 4), (2, 3, 4), (3, 0, 4)],
}
MSH_TYPES = {"tet": 4, "hex": 5, "wedge": 6, "pyramid": 7}
FACE_TYPES = {3: 2, 4: 3}
VTK_TYPES = {"tet": 10, "hex": 12, "wedge": 13, "pyramid": 14}
VOLUME_NAMES = {1: "hexahedron", 2: "pyramids", 3: "wedges", 4: "tetrahedra"}
SURFACE_NAMES = {1: "free surface", 3: "front", 5: "absorbing"}


def mixed_cells():
    """A conforming mesh of all four kinds of cells, cube by cube along x: a hexahedron, six
    pyramids around the centre of the next cube, two wedges in the third, and six tetrahedra in a
    cube next to the triangles of the wedges. Returns the coordinates of the nodes and the cells as
    (kind, nodes, group), with the nodes in the order of gmsh and positively oriented."""
    points = []
    index = {}

    def node(x, y, z):
        if (x, y, z) not in index:
            index[(x, y, z)] = len(points)
            points.append((x, y, z))
        return index[(x, y, z)]

    def cube(x, y, z):
        return [node(x + dx, y + dy, z + dz) for dz in (0, 1) for (dx, dy) in ((0, 0), (1, 0), (1, 1), (0, 1))]

    cells = [("hex", cube(0, 0, 0), 1)]
    corners = cube(1, 0, 0)
    apex = node(1.5, 0.5, 0.5)
    for face in FACES["hex"]:
        # the base of a pyramid turns towards its apex, the hexahedral faces point outwards
        cells.append(("pyramid", [corners[v] for v in reversed(face)] + [apex], 2))
    cells.append(("wedge", [node(2, 0, 0), node(2, 0, 1), node(3, 0, 0), node(2, 1, 0), node(2, 1, 1), node(3, 1, 0)], 3))
    cells.append(("wedge", [node(3, 0, 0), node(2, 0, 1), node(3, 0, 1), node(3, 1, 0), node(2, 1, 1), node(3, 1, 1)], 3))
    # Kuhn's six tetrahedra around the diagonal from (3, 1, 0), which splits the face y = 1 as the
    # triangles of the wedges do
    steps = {"u": (-1, 0, 0), "v": (0, 1, 0), "w": (0, 0, 1)}
    for order in itertools.permutations("uvw"):
        position = [3, 1, 0]
        tet = [node(*position)]
        for axis in order:
            position = [a + b for a, b in zip(position, steps[axis])]
            tet.append(node(*position))
        cells.append(("tet", tet, 4))

    for kind, nodes, _ in cells:
        if kind == "tet":
            a, b, c, d = (np.array(points[n]) for n in nodes)
            if np.dot(np.cross(b - a, c - a), d - a) < 0:
                nodes[2], nodes[3] = nodes[3], nodes[2]
    return points, cells


def boundary_faces(cells):
    """The faces of the cells found once, with their boundary condition: 1 on top (z = 1), 3 at
    y = 0, and 5 elsewhere."""
    count = {}
    for kind, nodes, _ in cells:
        for face in FACES[kind]:
            key = tuple(sorted(nodes[v] for v in face))
            count[key] = count.get(key, 0) + 1
    return {key for key, n in count.items() if n == 1}


def bc_of(face, points):
    if all(points[v][2] == 1 for v in face):
        return 1
    if all(points[v][1] == 0 for v in face):
        return 3
    return 5


def build_mixed_model(points, cells, boundary, name):
    """The gmsh model of the cells: one volume per group, one surface per boundary condition."""
    gmsh.clear()
    gmsh.model.add(name)
    for group in (1, 2, 3, 4):
        gmsh.model.addDiscreteEntity(3, group)
        gmsh.model.addPhysicalGroup(3, [group], group, name=VOLUME_NAMES[group])
    for bc in (1, 3, 5):
        gmsh.model.addDiscreteEntity(2, bc)
        gmsh.model.addPhysicalGroup(2, [bc], 100 + bc, name=SURFACE_NAMES[bc])
    gmsh.model.mesh.addNodes(3, 1, list(range(1, len(points) + 1)), [x for p in points for x in p])
    tag = 1
    for kind, nodes, group in cells:
        gmsh.model.mesh.addElementsByType(group, MSH_TYPES[kind], [tag], [n + 1 for n in nodes])
        tag += 1
    add_boundary_faces(points, cells, boundary, tag)


def add_boundary_faces(points, cells, boundary, tag, tag_of=None):
    for face in sorted(boundary):
        # the vertices of a face in the cyclic order of the cell that has it
        cyclic = next([nodes[v] for v in f] for kind, nodes, _ in cells for f in FACES[kind]
                      if tuple(sorted(nodes[v] for v in f)) == face)
        node_tags = [tag_of[n] if tag_of else n + 1 for n in cyclic]
        gmsh.model.mesh.addElementsByType(bc_of(face, points), FACE_TYPES[len(face)], [tag], node_tags)
        tag += 1


def generate_mixed():
    points, cells = mixed_cells()
    boundary = boundary_faces(cells)
    build_mixed_model(points, cells, boundary, "mixed")
    write_mesh("mixed-v41.msh", 4.1)
    write_mesh("mixed-binary-v41.msh", 4.1, binary=True)
    write_mesh("mixed-v22.msh", 2.2)

    # the references, with the cells in the order of the files: gmsh writes the MSH 2.2 file by
    # element type
    _, order = read_msh41_ascii("mixed-v41.msh")
    write_mixed_reference("mixed.puml.h5", points, cells, boundary, order, read_physical_names("mixed-v41.msh"))
    write_mixed_reference(
        "mixed-v22.puml.h5", points, cells, boundary, read_msh22_cells("mixed-v22.msh"), read_physical_names("mixed-v22.msh")
    )


def read_physical_names(path):
    """The names of the physical groups of an ASCII MSH file, in its order, as (dimension, tag, name)."""
    lines = open(path).read().split("\n")
    first = lines.index("$PhysicalNames") + 2
    names = []
    for line in lines[first : first + int(lines[first - 1])]:
        dimension, tag, name = line.split(" ", 2)
        names.append((int(dimension), int(tag), name.strip().strip('"')))
    return names


def add_names(dataset, names, dimension, boundary):
    """The attributes naming the values of a dataset: ids, as the dataset holds them, and names."""
    chosen = [(tag, name) for dim, tag, name in names if dim == dimension]
    if chosen:
        ids = [tag - 100 if boundary and tag >= 100 else tag for tag, _ in chosen]
        dataset.attrs.create("ids", np.array(ids, dtype="<i4"))
        dataset.attrs.create("names", [name for _, name in chosen], dtype=h5py.string_dtype("utf-8"))


def read_msh22_cells(path):
    """The node tags of the three-dimensional elements of an ASCII MSH 2.2 file, in its order."""
    lines = open(path).read().split("\n")
    first = lines.index("$Elements") + 2
    cells = []
    for line in lines[first : first + int(lines[first - 1])]:
        values = [int(x) for x in line.split()]
        if values[1] in MSH_TYPES.values():
            cells.append(values[3 + values[2] :])
    return cells


def write_mixed_reference(path, points, cells, boundary, order, names):
    by_nodes = {tuple(n + 1 for n in nodes): (kind, nodes, group) for kind, nodes, group in cells}
    ordered = [by_nodes[tuple(tags)] for tags in order]
    faces = np.zeros((len(ordered), 6), dtype="<i4")
    for c, (kind, nodes, _) in enumerate(ordered):
        for f, face in enumerate(FACES[kind]):
            key = tuple(sorted(nodes[v] for v in face))
            if key in boundary:
                faces[c, f] = bc_of(key, points)
    with h5py.File(path, "w") as out:
        out.create_dataset("connect", data=np.array([n for _, nodes, _ in ordered for n in nodes], dtype="<u8"))
        out.create_dataset("connect_offsets", data=np.cumsum([0] + [len(nodes) for _, nodes, _ in ordered]).astype("<u8"))
        out.create_dataset("cell_type", data=np.array([VTK_TYPES[kind] for kind, _, _ in ordered], dtype="u1"))
        out.create_dataset("geometry", data=np.array(points, dtype="<f8"))
        out.create_dataset("group", data=np.array([group for _, _, group in ordered], dtype="<i4"))
        out.create_dataset("boundary", data=faces)
        add_names(out["group"], names, 3, False)
        add_names(out["boundary"], names, 2, True)


QUADRATIC_TYPES = {"tet": 11, "hex": 12, "wedge": 13, "pyramid": 14}
KINDS_OF_TYPES = {4: ("tet", 1), 11: ("tet", 2), 5: ("hex", 1), 12: ("hex", 2), 6: ("wedge", 1),
                  13: ("wedge", 2), 7: ("pyramid", 1), 14: ("pyramid", 2)}
VERTEX_COUNTS = {"tet": 4, "hex": 8, "wedge": 6, "pyramid": 5}


def read_msh41_cells(path):
    """The nodes by tag and the three-dimensional elements of an ASCII MSH 4.1 file in its order,
    as (element type, entity, node tags), read without gmsh."""
    lines = open(path).read().split("\n")
    nodes, _ = read_msh41_ascii(path)
    cells = []
    i = lines.index("$Elements") + 1
    blocks = int(lines[i].split()[0])
    i += 1
    for _ in range(blocks):
        dim, entity, element_type, count = (int(x) for x in lines[i].split())
        if dim == 3:
            cells.extend((element_type, entity, [int(x) for x in lines[i + 1 + k].split()[1:]]) for k in range(count))
        i += 1 + count
    return nodes, cells


def generate_mixed_high_order():
    """The mesh of all kinds of cells, with the hexahedron and the wedges of order 2 and the pyramids
    and tetrahedra linear: cells of several kinds and orders. gmsh places the nodes of order 2."""
    points, cells = mixed_cells()
    boundary = boundary_faces(cells)
    build_mixed_model(points, cells, boundary, "mixed-high-order")
    gmsh.model.mesh.setOrder(2)
    # gmsh numbers the nodes and elements anew; the vertices are found by their coordinates
    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    tag_at = {tuple(np.round(coordinates[3 * i : 3 * i + 3], 12)): int(tags[i]) for i in range(len(tags))}
    tag_of = [tag_at[tuple(np.round(p, 12))] for p in points]
    index_of = {tag: i for i, tag in enumerate(tag_of)}
    vertex_counts = {10: 4, 27: 8, 18: 6, 14: 5}
    quadratic = {}
    for _, entity in gmsh.model.getEntities(3):
        _, elements, nodes = gmsh.model.mesh.getElements(3, entity)
        count = len(nodes[0]) // len(elements[0])
        for k in range(len(elements[0])):
            element = [int(n) for n in nodes[0][k * count : (k + 1) * count]]
            quadratic[tuple(sorted(element[: vertex_counts[count]]))] = element

    gmsh.clear()
    gmsh.model.add("mixed-high-order")
    for group in (1, 2, 3, 4):
        gmsh.model.addDiscreteEntity(3, group)
        gmsh.model.addPhysicalGroup(3, [group], group, name=VOLUME_NAMES[group])
    for bc in (1, 3, 5):
        gmsh.model.addDiscreteEntity(2, bc)
        gmsh.model.addPhysicalGroup(2, [bc], 100 + bc, name=SURFACE_NAMES[bc])
    gmsh.model.mesh.addNodes(3, 1, list(tags), list(coordinates))
    for tag, (kind, nodes, group) in enumerate(cells, start=1):
        element = quadratic[tuple(sorted(tag_of[n] for n in nodes))]
        # the vertices keep their order
        assert element[: len(nodes)] == [tag_of[n] for n in nodes]
        if group in (1, 3):
            gmsh.model.mesh.addElementsByType(group, QUADRATIC_TYPES[kind], [tag], element)
        else:
            gmsh.model.mesh.addElementsByType(group, MSH_TYPES[kind], [tag], element[: len(nodes)])
    add_boundary_faces(points, cells, boundary, len(cells) + 1, tag_of)
    write_mesh("mixed-ho-v41.msh", 4.1)
    write_mesh("mixed-ho-binary-v41.msh", 4.1, binary=True)

    # the reference from the file: the vertices are the nodes which are a vertex of a cell, in the
    # order of their tags; the other nodes of a cell of order 2 are its geometry of higher order
    nodes, elements = read_msh41_cells("mixed-ho-v41.msh")
    kinds = [KINDS_OF_TYPES[element_type] for element_type, _, _ in elements]
    corners = [element[2][: VERTEX_COUNTS[kind]] for element, (kind, _) in zip(elements, kinds)]
    vertex = {tag: i for i, tag in enumerate(sorted({tag for tags in corners for tag in tags}))}
    faces = np.zeros((len(elements), 6), dtype="<i4")
    for c, ((kind, _), tags) in enumerate(zip(kinds, corners)):
        for f, face in enumerate(FACES[kind]):
            key = tuple(sorted(index_of[tags[v]] for v in face))
            if key in boundary:
                faces[c, f] = bc_of(key, points)
    high_order = [[x for tag in element[2][VERTEX_COUNTS[kind] :] for x in nodes[tag]] for element, (kind, _) in zip(elements, kinds)]
    with h5py.File("mixed-ho.puml.h5", "w") as out:
        out.create_dataset("connect", data=np.array([vertex[tag] for tags in corners for tag in tags], dtype="<u8"))
        out.create_dataset("connect_offsets", data=np.cumsum([0] + [len(tags) for tags in corners]).astype("<u8"))
        out.create_dataset("cell_type", data=np.array([VTK_TYPES[kind] for kind, _ in kinds], dtype="u1"))
        out.create_dataset("geometry", data=np.array([nodes[tag] for tag in sorted(vertex)], dtype="<f8"))
        out.create_dataset("group", data=np.array([entity for _, entity, _ in elements], dtype="<i4"))
        out.create_dataset("boundary", data=faces)
        names = read_physical_names("mixed-ho-v41.msh")
        add_names(out["group"], names, 3, False)
        add_names(out["boundary"], names, 2, True)
        out.create_dataset("geometry_ho", data=np.array([x for values in high_order for x in values], dtype="<f8"))
        out["geometry_ho"].attrs.create("node-ordering", "gmsh", dtype=h5py.string_dtype("ascii"))
        out.create_dataset("geometry_ho_offsets", data=np.cumsum([0] + [len(values) for values in high_order]).astype("<u8"))
        out.create_dataset("order", data=np.array([order for _, order in kinds], dtype="u1"))


SERENDIPITY_TYPES = {"tet": 11, "hex": 17, "wedge": 18, "pyramid": 19}


def local_nodes(element_type):
    _, _, _, _, coordinates, _ = gmsh.model.mesh.getElementProperties(element_type)
    return np.array(coordinates).reshape(-1, 3)


def cell_edges(kind):
    """The vertices of the edges of a cell of one kind, in the order gmsh gives their nodes."""
    nodes = local_nodes(SERENDIPITY_TYPES[kind])
    count = VERTEX_COUNTS[kind]
    pairs = list(itertools.combinations(range(count), 2))
    return [next(p for p in pairs if np.allclose(nodes[list(p)].mean(axis=0), node)) for node in nodes[count:]]


def complete_nodes(kind, nodes):
    """The nodes of a complete cell of order 2 but its vertices, which has the geometry of the cell
    with the given nodes: its vertices, and one node on every edge."""
    local = local_nodes(QUADRATIC_TYPES[kind])
    _, functions, _ = gmsh.model.mesh.getBasisFunctions(SERENDIPITY_TYPES[kind], local.reshape(-1), "Lagrange")
    values = np.array(functions).reshape(len(local), len(nodes))
    return (values @ np.array(nodes))[VERTEX_COUNTS[kind] :]


class StandInModel:
    """A model for the stand-in of SimModSuite (tests/simmodsuite), which holds its mesh already.

    points: the coordinates of the vertices
    middles: the nodes in the middle of the edges which are not straight, by their sorted vertices
    cells: as (kind, vertices, region), in the order of gmsh
    facets: the triangles and quadrilaterals on the faces of the model, as (face, vertices)
    regions: the boxes around the regions, by their tags in the order of the model
    conditions: the name and the number of the boundary condition of every face, or None
    corners, edges: how many vertices and edges the model has, whose tags count from 1
    """

    def __init__(self, points, middles, cells, facets, regions, conditions, corners=0, edges=0):
        # short numbers, which the file holds exactly
        self.points = np.round(points, 9) + 0.0
        self.middles = {edge: np.round(node, 9) + 0.0 for edge, node in middles.items()}
        self.cells = cells
        self.facets = facets
        self.regions = regions
        self.conditions = conditions
        self.corners = corners
        self.edges = edges

    def write(self, path, meshing):
        """meshing: the order of the elements in every case for the mesh, and the regions which get it"""

        def join(*values):
            return " ".join(repr(float(v)) if isinstance(v, float) else str(v) for v in values)

        with open(path, "w") as out:
            out.write("SimModSuite stand-in model\n")
            for corner in range(1, self.corners + 1):
                out.write(join("vertex", corner) + "\n")
            for edge in range(1, self.edges + 1):
                out.write(join("edge", edge) + "\n")
            for face in self.conditions:
                out.write(join("face", face) + "\n")
            for tag, (lower, upper) in self.regions.items():
                out.write(join("region", tag, *lower, *upper) + "\n")
            for name, (order, regions) in meshing.items():
                out.write(join("meshing", name, order, *regions) + "\n")
            out.write("analysis analysis\n")
            for face, condition in self.conditions.items():
                if condition:
                    out.write(join("boundary", condition[0], face) + "\n")
            for point in self.points:
                out.write(join("node", *point) + "\n")
            for edge, node in self.middles.items():
                out.write(join("curve", *edge, *node) + "\n")
            for _, vertices, region in self.cells:
                out.write(join("cell", region, *vertices) + "\n")
            for face, vertices in self.facets:
                out.write(join("facet", face, *vertices) + "\n")

    def write_reference(self, path, order_regions):
        """The mesh whose elements are of order 2 in the given regions."""
        order = order_of_vertices(self.points)
        number = np.argsort(order)
        condition_of = {frozenset(v): self.conditions[face][1] for face, v in self.facets if self.conditions[face]}
        group_of = {tag: i for i, tag in enumerate(self.regions)}
        mixed = len({kind for kind, _, _ in self.cells}) > 1

        # a cell is of order 2 if one of its edges is, e.g. next to a region of order 2
        edges = {kind: cell_edges(kind) for kind in VERTEX_COUNTS}
        quadratic = {
            frozenset((vertices[a], vertices[b]))
            for kind, vertices, region in self.cells
            if region in order_regions
            for a, b in edges[kind]
        }
        high_order = []
        for kind, vertices, _ in self.cells:
            nodes = [self.points[v] for v in vertices]
            pairs = [(vertices[a], vertices[b]) for a, b in edges[kind]]
            for pair in pairs:
                straight = (self.points[pair[0]] + self.points[pair[1]]) / 2
                is_quadratic = frozenset(pair) in quadratic
                nodes.append(self.middles.get(tuple(sorted(pair)), straight) if is_quadratic else straight)
            is_quadratic = any(frozenset(pair) in quadratic for pair in pairs)
            high_order.append(complete_nodes(kind, nodes).reshape(-1) if is_quadratic else np.empty(0))

        faces = np.zeros((len(self.cells), 6), dtype="<i4")
        for c, (kind, vertices, _) in enumerate(self.cells):
            for f, face in enumerate(FACES[kind]):
                faces[c, f] = condition_of.get(frozenset(vertices[v] for v in face), 0)
        connect = [number[v] for _, vertices, _ in self.cells for v in vertices]
        with h5py.File(path, "w") as out:
            if mixed:
                out.create_dataset("connect", data=np.array(connect, dtype="<u8"))
                offsets = np.cumsum([0] + [len(vertices) for _, vertices, _ in self.cells])
                out.create_dataset("connect_offsets", data=offsets.astype("<u8"))
                types = [VTK_TYPES[kind] for kind, _, _ in self.cells]
                out.create_dataset("cell_type", data=np.array(types, dtype="u1"))
                out.create_dataset("boundary", data=faces)
            else:
                out.create_dataset("connect", data=np.array(connect, dtype="<u8").reshape(-1, 4))
                packed = sum(faces[:, f].astype("i4") << (8 * f) for f in range(4))
                out.create_dataset("boundary", data=packed.astype("<i4"))
            out.create_dataset("geometry", data=self.points[order].astype("<f8"))
            out.create_dataset("group", data=np.array([group_of[region] for _, _, region in self.cells], dtype="<i4"))
            out.create_dataset("geometry_ho", data=np.concatenate(high_order).astype("<f8"))
            out["geometry_ho"].attrs.create("node-ordering", "gmsh", dtype=h5py.string_dtype("ascii"))
            offsets = np.cumsum([0] + [len(nodes) for nodes in high_order])
            out.create_dataset("geometry_ho_offsets", data=offsets.astype("<u8"))
            out.create_dataset("order", data=np.array([2 if len(nodes) else 1 for nodes in high_order], dtype="u1"))


def generate_tetrahedron():
    """A single cell with one curved edge."""
    model = StandInModel(
        np.array([[0, 0, 0], [1, 0, 0], [0, 1, 0], [0, 0, 1]], dtype=float),
        {(1, 2): np.array([0.6, 0.6, 0])},
        [("tet", [0, 1, 2, 3], 1)],
        [(1, (0, 1, 2)), (2, (0, 1, 3)), (3, (0, 2, 3)), (4, (1, 2, 3))],
        {1: ((0, 0, 0), (1, 1, 1))},
        {1: ("absorbing", 5), 2: None, 3: None, 4: ("freeSurface", 1)},
        corners=4,
        edges=6,
    )
    model.write("tetrahedron.smd", {"mesh": (1, []), "quadratic": (2, [])})
    model.write_reference("tetrahedron.puml.h5", [1])


def generate_ball():
    """A ball with a fault at z = 0: tetrahedra whose edges follow the sphere."""
    gmsh.clear()
    gmsh.model.add("ball")
    ball = gmsh.model.occ.addSphere(0, 0, 0, 1)
    disk = gmsh.model.occ.addDisk(0, 0, 0, 1, 1)
    gmsh.model.occ.fragment([(3, ball)], [(2, disk)])
    gmsh.model.occ.synchronize()
    gmsh.option.setNumber("Mesh.MeshSizeMin", 0.7)
    gmsh.option.setNumber("Mesh.MeshSizeMax", 0.7)
    gmsh.model.mesh.generate(3)
    gmsh.model.mesh.setOrder(2)

    def is_upper(dim, tag):
        return gmsh.model.occ.getCenterOfMass(dim, tag)[2] > 0

    def elements_of(dim, element_type):
        for _, tag in gmsh.model.getEntities(dim):
            _, nodes = gmsh.model.mesh.getElementsByType(element_type, tag)
            for element in nodes.reshape(-1, {9: 6, 11: 10}[element_type]):
                yield tag, [int(n) for n in element]

    cells = [("tet", nodes, 1 if is_upper(3, tag) else 2) for tag, nodes in elements_of(3, 11)]
    facets = []
    for tag, nodes in elements_of(2, 9):
        height = gmsh.model.occ.getCenterOfMass(2, tag)[2]
        facets.append((3 if abs(height) < TOL else 1 if height > 0 else 2, nodes[:3]))

    tags, coordinates, _ = gmsh.model.mesh.getNodes()
    position = dict(zip((int(t) for t in tags), coordinates.reshape(-1, 3)))
    vertices = sorted({n for _, nodes, _ in cells for n in nodes[:4]})
    index = {tag: i for i, tag in enumerate(vertices)}
    middles = {}
    for kind, nodes, _ in cells:
        for (a, b), node in zip(cell_edges(kind), nodes[4:]):
            straight = (position[nodes[a]] + position[nodes[b]]) / 2
            if not np.allclose(position[node], straight, atol=1e-9):
                middles[tuple(sorted((index[nodes[a]], index[nodes[b]])))] = position[node]
    model = StandInModel(
        np.array([position[tag] for tag in vertices]),
        dict(sorted(middles.items())),
        [(kind, [index[n] for n in nodes[:4]], region) for kind, nodes, region in cells],
        [(face, [index[n] for n in nodes]) for face, nodes in facets],
        {1: ((-1, -1, 0), (1, 1, 1)), 2: ((-1, -1, -1), (1, 1, 0))},
        {1: ("freeSurface", 1), 2: ("absorbing", 5), 3: ("dynamicRupture", 3)},
    )
    model.write("ball.smd", {"mesh": (1, []), "quadratic": (2, [])})
    model.write_reference("ball.puml.h5", [1, 2])


def generate_arc():
    """The mesh of all four kinds of cells, bent such that its edges are curved."""

    def bend(point):
        x, y, z = point
        radius = 2 + z + 0.2 * y * (1 - y)
        return [radius * np.sin(x / 2), y + 0.2 * z * (1 - z), radius * np.cos(x / 2)]

    points, cells = mixed_cells()
    middles = {}
    for kind, nodes, _ in cells:
        for a, b in cell_edges(kind):
            a, b = sorted((nodes[a], nodes[b]))
            middles[(a, b)] = bend((np.array(points[a]) + np.array(points[b])) / 2)

    # tags with gaps, as those of a model which has been edited
    regions = {1: 2, 2: 5, 3: 6, 4: 8}
    faces = {1: 4, 3: 7, 5: 9}
    conditions = {4: ("freeSurface", 1), 7: ("BC000000065", 65), 9: ("absorbing", 5), 10: None}
    boundary = boundary_faces(cells)
    facets = [(faces[bc_of(face, points)], face) for face in sorted(boundary)]
    # the face between the hexahedron and the pyramids has no boundary condition
    hexahedron = {tuple(sorted(cells[0][1][v] for v in face)) for face in FACES["hex"]}
    facets.extend((10, face) for face in sorted(hexahedron - boundary))
    # the stand-in needs the boxes for velocity-aware meshing only
    box = ((-4, -4, -4), (4, 4, 4))
    model = StandInModel(
        np.array([bend(point) for point in points]),
        dict(sorted(middles.items())),
        [(kind, nodes, regions[group]) for kind, nodes, group in cells],
        facets,
        {tag: box for tag in regions.values()},
        conditions,
    )
    model.write("arc.smd", {"mesh": (1, []), "quadratic": (2, []), "partly": (2, [2])})
    model.write_reference("arc.puml.h5", [2, 5, 6, 8])
    model.write_reference("arc-partly.puml.h5", [2])


def cubes(shape):
    """A box of the given number of cubes with edges of length 1 in every direction, each of them
    divided into six tetrahedra around its diagonal, such that opposite sides of the box fit to each
    other. Returns the points, where the first direction runs fastest, and the cells."""
    counts = [n + 1 for n in shape]
    points = [(x, y, z) for z in range(counts[2]) for y in range(counts[1]) for x in range(counts[0])]
    cells = []
    for z, y, x in itertools.product(*(range(n) for n in reversed(shape))):
        for order in itertools.permutations(range(3)):
            corner = [x, y, z]
            cell = [points.index(tuple(corner))]
            for axis in order:
                corner[axis] += 1
                cell.append(points.index(tuple(corner)))
            # an odd permutation turns the cell inside out
            if np.linalg.det(np.eye(3)[list(order)]) < 0:
                cell[2], cell[3] = cell[3], cell[2]
            cells.append(cell)
    return np.array(points), np.array(cells)


def conditions_of(points, cells, condition):
    """The boundary conditions of the faces of the cells, by a function of the three points of a face."""
    return np.array([[condition(points[cell[list(face)]]) for face in FACE_NODES] for cell in cells])


# the vertices of the sides of a tetrahedron in the netCDF format, in the order in which the
# orientations of the sides count them, and which face of PUML every side is
NETCDF_SIDES = [(0, 2, 1), (0, 1, 3), (0, 3, 2), (1, 2, 3)]
NETCDF_FACES = [0, 1, 3, 2]


class NetCdfMesh:
    """A mesh of tetrahedra in the format of older versions of SeisSol, which is divided into
    partitions. What it says about the neighbours of the cells has been compared with the files of
    cube_c, the generator which came with SeisSol.

    conditions: the boundary conditions of every cell in the order of the faces of PUML
    parts: the partition of every cell
    identified: for every point, one which stands for all it is the same as in a periodic mesh
    """

    def __init__(self, points, cells, groups, conditions, parts, identified=None):
        self.points = np.asarray(points, dtype="f8")
        self.identified = np.arange(len(self.points)) if identified is None else np.asarray(identified)
        self.cells = np.asarray(cells)
        self.groups = np.asarray(groups)
        self.conditions = np.asarray(conditions)
        self.parts = np.asarray(parts)
        self.members = [np.flatnonzero(self.parts == p) for p in range(self.parts.max() + 1)]

    def sides(self):
        """The cells, with their sides, at every side; one or two. The periodic sides come last."""
        inner, periodic = {}, {}
        for c, cell in enumerate(self.cells):
            for s, side in enumerate(NETCDF_SIDES):
                vertices = cell[list(side)]
                if self.conditions[c, NETCDF_FACES[s]] == 6:
                    periodic.setdefault(frozenset(self.identified[vertices]), []).append((c, s))
                else:
                    inner.setdefault(frozenset(vertices), []).append((c, s))
        assert all(len(cells) <= 2 for cells in inner.values())
        assert all(len(cells) == 2 for cells in periodic.values())
        return list(inner.values()), list(periodic.values())

    def write(self, path, omit=(), change=None):
        """omit: variables to leave out; change: a function which changes the values in the file"""
        parts = len(self.members)
        cells = max(len(members) for members in self.members)
        local = np.concatenate([np.arange(len(members)) for members in self.members])
        local[np.concatenate(self.members)] = local.copy()
        values = {
            name: np.zeros((parts, cells, 4), dtype="i4")
            for name in ("vertices", "neighbors", "boundaries", "neighbor_sides", "side_orientations",
                         "neighbor_ranks", "mpi_indices")
        }
        groups = np.zeros((parts, cells), dtype="i4")
        vertices = [np.unique(self.cells[members]) for members in self.members]
        coordinates = np.zeros((parts, max(len(v) for v in vertices), 3))
        for p, members in enumerate(self.members):
            values["vertices"][p, : len(members)] = np.searchsorted(vertices[p], self.cells[members])
            values["boundaries"][p, : len(members)] = self.conditions[members][:, NETCDF_FACES]
            groups[p, : len(members)] = self.groups[members]
            coordinates[p, : len(vertices[p])] = self.points[vertices[p]]

        # the sides between two partitions are numbered in both of them alike, those which are periodic
        # by themselves
        for sides in self.sides():
            exchanged = {}
            for side in sides:
                for (c, s), (d, t) in itertools.permutations(side) if len(side) == 2 else [side * 2]:
                    here, there = (self.parts[c], local[c], s), self.parts[d]
                    values["neighbor_ranks"][here] = there
                    # no neighbour in this partition: the number of its cells
                    values["neighbors"][here] = local[d] if d != c and here[0] == there else len(self.members[here[0]])
                    if d != c:
                        values["neighbor_sides"][here] = t
                        theirs = list(self.identified[self.cells[d][list(NETCDF_SIDES[t])]])
                        first = self.identified[self.cells[c][NETCDF_SIDES[s][0]]]
                        values["side_orientations"][here] = theirs.index(first)
                    if here[0] != there:
                        pair = exchanged.setdefault((min(here[0], there), max(here[0], there)), {})
                        values["mpi_indices"][here] = pair.setdefault(frozenset(side), len(pair))
        if change:
            change(values)

        with netCDF4.Dataset(path, "w", format="NETCDF4") as out:
            out.createDimension("dimension", 3)
            out.createDimension("partitions", parts)
            out.createDimension("elements", cells)
            out.createDimension("element_sides", 4)
            out.createDimension("element_vertices_dim", 4)
            out.createDimension("vertices", coordinates.shape[1])
            out.createVariable("element_size", "i4", ("partitions",))[:] = [len(m) for m in self.members]
            for name, data in values.items():
                if name not in omit:
                    last = "element_vertices_dim" if name == "vertices" else "element_sides"
                    out.createVariable(f"element_{name}", "i4", ("partitions", "elements", last))[:] = data
            out.createVariable("element_group", "i4", ("partitions", "elements"))[:] = groups
            out.createVariable("vertex_size", "i4", ("partitions",))[:] = [len(v) for v in vertices]
            out.createVariable("vertex_coordinates", "f8", ("partitions", "vertices", "dimension"))[:] = coordinates

    def write_reference(self, path):
        order = order_of_vertices(self.points)
        cells = np.concatenate(self.members)
        with h5py.File(path, "w") as out:
            out.create_dataset("connect", data=np.argsort(order)[self.cells[cells]].astype("<u8"))
            out.create_dataset("geometry", data=self.points[order].astype("<f8"))
            out.create_dataset("group", data=self.groups[cells].astype("<i4"))
            packed = (self.conditions[cells] << np.array([0, 8, 16, 24])).sum(axis=1)
            out.create_dataset("boundary", data=packed.astype("<i4"))
            if (self.conditions == 6).any():
                classes = list(self.identified[order])
                identify = np.array([classes.index(representative) for representative in classes])
                out.create_dataset("identify", data=identify.astype("<u8"))


def generate_netcdf():
    """The coarse mesh, in five partitions of different sizes."""
    gmsh.clear()
    gmsh.open("coarse-v41.msh")
    points, cells, groups, boundary = reference_data()
    conditions = (boundary[:, None] >> np.array([0, 8, 16, 24])) & 0xFF
    parts = np.digitize(points[cells][:, :, 0].mean(axis=1), [0.35, 0.95, 1.25, 1.7])
    mesh = NetCdfMesh(points, cells, groups, conditions, parts)
    print("netCDF: cells per partition:", [len(members) for members in mesh.members])
    mesh.write("coarse.nc")
    mesh.write_reference("coarse-netcdf.puml.h5")


def periodic_box(shape, directions, parts):
    """A box of cubes which is periodic in some directions, with a free surface on top and an
    absorbing boundary elsewhere.

    parts: the partition of a cell, by its centre
    """
    points, cells = cubes(shape)

    def condition(face):
        for axis in range(3):
            if (face[:, axis] == 0).all() or (face[:, axis] == shape[axis]).all():
                return 6 if axis in directions else 1 if (face[:, 2] == shape[2]).all() else 5
        return 0

    # the points at the end of a periodic direction are those at its beginning
    wrapped = points.copy()
    for axis in directions:
        wrapped[points[:, axis] == shape[axis], axis] = 0
    identified = [points.tolist().index(point) for point in wrapped.tolist()]
    centres = points[cells].mean(axis=1)
    groups = np.where(centres[:, 2] < 1, 2, 1)
    return NetCdfMesh(points, cells, groups, conditions_of(points, cells, condition), [parts(*x) for x in centres],
                      identified)


def generate_netcdf_periodic():
    """A mesh with periodic sides in the same partition, and in two others which also have a common
    inner boundary; and small ones whose periodic sides do not fit together."""
    mesh = periodic_box((3, 3, 2), (0, 1), lambda x, y, z: (0, 1 if x < 1 else 2, 3)[int(y)])
    print("netCDF, periodic: cells per partition:", [len(members) for members in mesh.members])
    mesh.write("periodic.nc")
    mesh.write_reference("periodic-netcdf.puml.h5")

    # two pairs of periodic sides, both between the two partitions
    small = periodic_box((1, 1, 1), (0,), lambda x, y, z: int(x > 0.5))

    def no_partner(values):
        values["boundaries"][tuple(np.argwhere(values["boundaries"] == 6)[0])] = 5

    def turned(values):
        orientations = values["side_orientations"]
        orientations[values["boundaries"] == 6] = (orientations[values["boundaries"] == 6] + 1) % 3

    def same_index(values):
        values["mpi_indices"][values["boundaries"] == 6] = 0

    def bad_vertex(values):
        values["vertices"][1, 0, 3] = 100

    small.write("tiny-periodic-noranks.nc", omit=("neighbor_ranks",))
    small.write("tiny-periodic-nopartner.nc", change=no_partner)
    small.write("tiny-periodic-turned.nc", change=turned)
    small.write("tiny-periodic-sameindex.nc", change=same_index)
    small.write("tiny-badvertex.nc", change=bad_vertex)


class ApfPart:
    """The entities of a part of a mesh for PUMI: vertices, edges, triangles and tetrahedra, each
    given by its vertices, which are sorted but for the tetrahedra."""

    def __init__(self, cells):
        self.members = [sorted({e for cell in cells for e in entities_of(cell, d)}) for d in range(3)] + [cells]
        self.numbers = [{e: i for i, e in enumerate(members)} for members in self.members]


def entities_of(vertices, dimension):
    """The vertices, edges or triangles of a triangle or tetrahedron, in the order of PUMI."""
    corners = {0: [(0,), (1,), (2,), (3,)], 1: [(0, 1), (1, 2), (0, 2), (0, 3), (1, 3), (2, 3)],
               2: [(0, 1, 2), (0, 1, 3), (1, 2, 3), (0, 2, 3)]}[dimension]
    return [tuple(sorted(vertices[i] for i in corner)) for corner in corners if max(corner) < len(vertices)]


def write_apf(prefix, mesh, parts):
    """Writes a periodic mesh of tetrahedra in the format of PUMI, one file per part.

    mesh: a mesh as for the netCDF format
    parts: the part of every cell
    """
    cells = [tuple(int(v) for v in cell) for cell in mesh.cells]
    pieces = [ApfPart([cell for cell, part in zip(cells, parts) if part == p]) for p in range(max(parts) + 1)]
    conditions = {face: int(condition) for cell, values in zip(cells, mesh.conditions)
                  for face, condition in zip(entities_of(cell, 2), values) if condition}
    # the entities on the boundary, and those of them which are the same ones in the periodic mesh
    boundary = {e for face in conditions for d in range(3) for e in entities_of(face, d)}
    copies = [{} for _ in range(3)]
    for e in sorted(boundary):
        copies[len(e) - 1].setdefault(frozenset(int(mesh.identified[v]) for v in e), []).append(e)

    def links(d, p, pairs):
        """What a part has in common with the others: a list of the peers, the numbers of their common
        entities, and these, in the same order for both. Two entities of the same part are in the
        lists of the part itself and of a peer behind the last part."""
        lists = {}
        here = pieces[p].numbers[d]
        for q, piece in enumerate(pieces):
            there = piece.numbers[d]
            if q == p:
                local = [(here[a], here[b]) for a, b in pairs if a in here and b in here and here[a] < here[b]]
                lists[p] = [a for a, _ in local]
                lists[len(pieces)] = [b for _, b in local]
            elif p < q:
                lists[q] = [here[a] for a, b in pairs if a in here and b in there]
            else:
                lists[q] = [here[b] for a, b in pairs if a in there and b in here]
        peers = sorted(q for q in lists if lists[q])
        return [len(peers), *peers, *(len(lists[q]) for q in peers), *(e for q in peers for e in lists[q])]

    for p, piece in enumerate(pieces):
        with open(f"{prefix}{p}.smb", "wb") as out:

            def integers(values):
                out.write(np.asarray(values, dtype=">u4").tobytes())

            def reals(values):
                out.write(np.asarray(values, dtype=">f8").tobytes())

            vertices, edges, faces, own = piece.members
            # version 4 of the format, whose cells may have four other types: quadrilaterals,
            # hexahedra, wedges and pyramids, which lie between the triangles and the tetrahedra
            integers([0, 4, 3, len(pieces)])
            integers([len(vertices), len(edges), len(faces), 0, 0, 0, 0, len(own)])
            integers([piece.numbers[0][v] for e in edges for v in entities_of(e, 0)])
            integers([piece.numbers[1][e] for face in faces for e in entities_of(face, 1)])
            integers([piece.numbers[2][face] for cell in own for face in entities_of(cell, 2)])
            reals(mesh.points[[v for v, in vertices]])
            reals(np.zeros((len(vertices), 2)))
            integers(links(0, p, [(v, v) for v in sorted({v for other in pieces for v in other.members[0]})]))
            # the entity of the model everything belongs to: a number and the dimension
            integers([x for members in piece.members for e in members for x in (0, 2 if e in boundary else 3)])

            # two tags of an integer each: of the cells and of the faces with a boundary condition
            integers([2])
            for name in (b"group", b"boundary condition"):
                integers([0, 1])
                out.write(name + b"\0")
            tagged = [face for face in faces if face in conditions]
            integers([0, 0, 0, 0, 0, len(tagged)])
            integers([piece.numbers[2][face] for face in tagged] + [conditions[face] for face in tagged])
            integers([0, 0] * 4 + [len(own), 0])
            integers([*range(len(own)), *mesh.groups[np.equal(parts, p)]])

            for d in range(3):
                integers(links(d, p, [pair for same in copies[d].values() for pair in itertools.permutations(same, 2)]))
            integers([0] * 5)


def generate_apf():
    """A periodic mesh in the format of PUMI, in one part and in two."""
    box = periodic_box((3, 3, 1), (0, 1), lambda x, y, z: int(x > 1))
    # PUMGen writes the cells of one part after the other, and in the same way the vertices, where
    # one which several parts have belongs to the part with the fewest cells, here the first one
    cells = np.argsort(box.parts, kind="stable")
    owner = [int(v not in box.cells[box.parts == 0]) for v in range(len(box.points))]
    vertices = np.argsort(owner, kind="stable")
    number = np.argsort(vertices)
    first = {}
    for v in vertices:
        first.setdefault(box.identified[v], number[v])
    mesh = NetCdfMesh(box.points[vertices], number[box.cells[cells]], box.groups[cells], box.conditions[cells],
                      box.parts[cells], [first[box.identified[v]] for v in vertices])
    write_apf("periodic-1part-", mesh, np.zeros(len(cells), dtype=int))
    write_apf("periodic-2parts-", mesh, mesh.parts)
    with h5py.File("periodic-apf.puml.h5", "w") as out:
        out.create_dataset("connect", data=mesh.cells.astype("<u8"))
        out.create_dataset("geometry", data=mesh.points.astype("<f8"))
        out.create_dataset("group", data=mesh.groups.astype("<i4"))
        packed = (mesh.conditions << np.array([0, 8, 16, 24])).sum(axis=1)
        out.create_dataset("boundary", data=packed.astype("<i4"))
        out.create_dataset("identify", data=mesh.identified.astype("<u8"))


def write_vtkhdf_reference(path, linear_reference):
    """Reference of the VTKHDF view of a mesh of tetrahedra: its datasets and the view's cells."""
    with h5py.File(linear_reference, "r") as linear, h5py.File(path, "w") as out:
        for name in ("connect", "geometry", "group", "boundary"):
            out.create_dataset(name, data=linear[name][...])
        connect = linear["connect"][...]
        out.create_dataset("VTKHDF/Connectivity", data=connect.reshape(-1))
        out.create_dataset("VTKHDF/Offsets", data=(np.arange(len(connect) + 1) * connect.shape[1]).astype("<u8"))
        out.create_dataset("VTKHDF/Types", data=np.full(len(connect), VTK_TYPES["tet"], dtype="u1"))


def main():
    gmsh.initialize()
    gmsh.option.setNumber("General.Terminal", 0)
    gmsh.option.setNumber("General.NumThreads", 1)
    gmsh.option.setNumber("Mesh.Algorithm3D", 1)
    generate_layered()
    generate_coarse()
    write_vtkhdf_reference("coarse-vtkhdf.puml.h5", "coarse.puml.h5")
    generate_periodic()
    generate_periodic_tiny()
    generate_periodic_blocks()
    generate_tiny()
    generate_mixed()
    generate_mixed_high_order()
    generate_tetrahedron()
    generate_ball()
    generate_arc()
    generate_netcdf()
    generate_netcdf_periodic()
    generate_apf()
    gmsh.finalize()


if __name__ == "__main__":
    main()
