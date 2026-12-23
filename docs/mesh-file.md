<!--
    SPDX-FileCopyrightText: 2026 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
-->

# The mesh file

PUMGen writes HDF5 files in the PUML format. The documentation of SeisSol
[describes it](https://seissol.readthedocs.io/en/latest/puml-mesh-format.html);
this page has what PUMGen adds to it, and the options for the file.

## What is in the file

`h5dump -A mesh.puml.h5` shows it for a file.

| Datasets                           | In which meshes                  |
| ---------------------------------- | -------------------------------- |
| `connect`, `geometry`,             | all                              |
| `group`, `boundary`                |                                  |
| `identify`                         | periodic ones                    |
| `geometry_ho`, `order`,            | those with cells of higher order |
| `geometry_ho_offsets`              |                                  |
| `connect_offsets`, `cell_type`     | those with several kinds of cells |

The attributes `boundary-format`, `topology-format`, `cell-type` and
`format-version` tell programs how to read the file. `generator`, `command`,
`source-format` and `created` tell how, from what and when it has been made.

If the physical groups of a gmsh mesh have names, `group` and `boundary` have
two attributes: `ids` lists the numbers, and `names` their names.

### Cells of higher order

`connect` only holds the vertices of the cells, so that a program which does not
know cells of higher order gets a mesh with straight edges. The coordinates of
all other nodes are in `geometry_ho`, one cell after the other, and in the order
of gmsh. `geometry_ho_offsets` tells where each cell starts, and `order` which
order it has.

### Several kinds of cells

If a mesh has, for example, tetrahedra and pyramids, `connect` is a list of the
vertices of all cells. `connect_offsets` tells where each cell starts, and
`cell_type` which kind it is: 10 is a tetrahedron, 12 a hexahedron, 13 a wedge,
and 14 a pyramid, as in VTK.

## Looking at a mesh

ParaView opens the file with the ending `.xdmf` beside the mesh. For several
kinds of cells, there is none, as the format cannot describe them. The mesh file
is a VTKHDF file instead, which ParaView recognizes by its ending:

```bash
pumgen -s msh4 model.msh mesh.vtkhdf
```

`--vtkhdf` does the same for a mesh with a single kind of cells. Programs then
need HDF5 1.10 or later to read the file.

ParaView shows `boundary` as one number per cell, which holds the boundary
conditions of all of its faces.
[This script](https://github.com/SeisSol/Meshing/blob/master/vizualizeBoundaryConditions/vizualizeBoundaryConditions.py)
extracts the faces with their boundary conditions.

## Large boundary conditions

By default, the numbers of the boundary conditions end at 255.
`--boundarytype` allows for larger ones, for example if a fault has many parts:

| Type    | Largest number | In the file                          |
| ------- | -------------- | ------------------------------------ |
| `i32`   | 255            | 32 bits per cell, 8 for every face   |
| `i64`   | 65535          | 64 bits per cell, 16 for every face  |
| `i32x4` | 2147483647     | 32 bits for every face               |

SeisSol reads the last two since version 1.1.4. If there are cells with more
than four faces, PUMGen always takes 32 bits for every face.

## Smaller files

Other programs, such as SeisSol, read a file with these options like any other,
as HDF5 converts the data. For a mesh of 750,000 tetrahedra, they give:

| Option                        | What it does                       | Size  |
| ----------------------------- | ---------------------------------- | ----- |
| none                          |                                    | 33 MB |
| `--compactify-datatypes`      | uses the smallest integers         | 19 MB |
| `--filter-enable=scaleoffset` | compresses the integers            | 12 MB |
| `--filter-enable=deflate1`    | compresses all data                | 9 MB  |

`deflate2` to `deflate9` take longer, but hardly give smaller files. For all of
them, the HDF5 library which reads the file has to be compiled with zlib, as it
usually is. The filters compress 4096 rows of a dataset together, or as many as
`--filter-chunksize` says. `--chunksize` sets how many bytes each rank writes at
once (1 GiB by default); it does not change the file.
