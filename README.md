<!--
    SPDX-FileCopyrightText: 2023 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
-->

# PUMGen

PUMGen writes meshes in the PUML format, which
[SeisSol](https://github.com/SeisSol/SeisSol) reads. It converts the meshes of
other programs, and it creates meshes from models of SimModeler.

```bash
mpiexec -n 4 pumgen -s msh4 model.msh mesh.puml.h5
```

* [Installing](#installing)
* [Usage](#usage)
* The sources: [gmsh](#gmsh), [Gambit](#gambit), [netCDF](#netcdf),
  [PUMI](#pumi), [SimModeler](#simmodeler)
* [What PUMGen checks](#what-pumgen-checks)
* [More documentation](#more-documentation)

## Installing

PUMGen needs CMake, a compiler for C++17 (GCC 11 or later), MPI, and HDF5 with
support for MPI:

```bash
git clone --recursive https://github.com/SeisSol/PUMGen.git pumgen
cmake -S pumgen -B pumgen/build
cmake --build pumgen/build -j 4
```

This gives the program `pumgen/build/pumgen`. Some of the sources need more
libraries, see [Building PUMGen](docs/building.md).

## Usage

```bash
pumgen -s <source> <input> [<output>]
```

By default, the output has the name of the input, but with the ending
`.puml.h5`. To look at the mesh, open the file with the ending `.xdmf` beside it
in ParaView. Large meshes convert faster with several ranks of MPI, and each of
them needs less memory. `pumgen --help` lists all options.

| Source        | Input                                     | Option of CMake  |
| ------------- | ----------------------------------------- | ---------------- |
| `msh4`        | gmsh, MSH 4.1                             |                  |
| `msh2`        | gmsh, MSH 2 (text)                        |                  |
| `gambit`      | Gambit neutral file (`.neu`); the default |                  |
| `netcdf`      | mesh for old versions of SeisSol (`.nc`)  | `-DNETCDF=ON`    |
| `apf`         | mesh of PUMI (`.smb`)                     | `-DSCOREC=ON`    |
| `simmodsuite` | model of SimModeler (`.smd`) to mesh      | `-DSIMMETRIX=ON` |

Besides the cells, SeisSol needs a group for every cell, by which the material
is chosen, and a boundary condition for every face. Every source has its own way
to give them; what is not given is 0.

| Source         | Group of a cell | Boundary condition of a face   | Periodic |
| -------------- | --------------- | ------------------------------ | -------- |
| `msh4`, `msh2` | physical volume | physical surface               | yes      |
| `gambit`       | element group   | name of the boundary condition | no       |
| `netcdf`       | `element_group` | `element_boundaries`           | yes      |
| `apf`          | tag `group`     | tag `boundary condition`       | yes      |
| `simmodsuite`  | region          | analysis case, or XML file     | no       |

The boundary conditions are numbers. The parameter file of SeisSol
[may change their meaning](https://seissol.readthedocs.io/en/latest/puml-mesh-format.html#boundary-conditions),
which is by default:

| Number        | Boundary condition                                           |
| ------------- | ------------------------------------------------------------ |
| 0             | none, for faces between two cells                            |
| 1             | free surface                                                 |
| 2             | free surface with gravity                                    |
| 3, 65 or more | dynamic rupture; several numbers tell parts of a fault apart |
| 4             | Dirichlet                                                    |
| 5             | absorbing                                                    |
| 6             | periodic; the same as 0 for SeisSol                          |
| 7             | analytical solution                                          |

Numbers above 255 need the option
[`--boundarytype`](docs/mesh-file.md#large-boundary-conditions). Older versions
of SeisSol counted from 100 on. Hence, PUMGen subtracts 100 from a number of 100
or more in a file of gmsh or Gambit: 101 is a free surface as well, and a fault
with the number 120 has to be 220 there.

### gmsh

The tags of the physical groups are the groups and the boundary conditions, here
for a box with a fault inside:

```c
SetFactory("OpenCASCADE");
Box(1) = {-10, -10, -10, 20, 20, 10};
Rectangle(7) = {-4, -6, 0, 8, 4};
Rotate {{1, 0, 0}, {0, 0, 0}, Pi/2} { Surface{7}; }
Surface{7} In Volume{1};

Physical Volume(1) = {1};
Physical Surface(1) = {6};             // free surface
Physical Surface(3) = {7};             // dynamic rupture
Physical Surface(5) = {1, 2, 3, 4, 5}; // absorbing
Mesh.MeshSizeMax = 1;
```

```bash
gmsh model.geo -3 -format msh4 -bin -o model.msh
mpiexec -n 4 pumgen -s msh4 model.msh mesh.puml.h5
```

All ranks read a binary MSH 4.1 file together, which is the fastest way for
large meshes. One rank reads any other file, such as an MSH 2 file (`-format
msh22`, and `-s msh2` for PUMGen).

* If a model has physical groups, gmsh only saves what belongs to one of them.
  Hence, all volumes need a physical group, too.
* A fault has to consist of faces of the cells around it. For that, embed it in
  the volume as above, or divide the volume by it (`BooleanFragments`).
  Otherwise, PUMGen warns that its boundary conditions are lost.
* `Periodic Surface {2} = {1} Translate {20, 0, 0};` makes two opposite sides
  periodic. Give them the boundary condition 6: without it, gmsh does not save
  in an MSH 2 file which vertices are the same, and with it, PUMGen tells if a
  face has no counterpart. In every periodic direction, the mesh should be at
  least three cells thick. SeisSol only supports periodic meshes in versions
  after 1.3.2.
* PUMGen also converts hexahedra, wedges and pyramids, and
  [cells of higher order](docs/mesh-file.md#cells-of-higher-order) (`-order 2`).
  As of 2026, SeisSol only computes with tetrahedra with straight edges.

### Gambit

Neutral files of Gambit hold tetrahedra. SimModeler (`File > Export Analysis`)
and gmsh (`-format neu`) write them:

```bash
pumgen model.neu mesh.puml.h5
```

* The group of a cell is the number of its `ELEMENT GROUP`.
* The boundary condition is the number at the end of the name of its `BOUNDARY
  CONDITIONS`, as in `105`, `PhysicalSurface105` or `absorbing 5`. gmsh names
  them after the physical surfaces; hence, the names of these have to end with
  the number as well. PUMGen warns if a name does not.
* The format cannot tell which vertices of a periodic mesh are the same.

### netCDF

Old versions of SeisSol read their meshes from netCDF files, which store them in
partitions:

```bash
mpiexec -n 4 pumgen -s netcdf mesh.nc mesh.puml.h5
```

* The numbers of the boundary conditions are the same as today.
* Without the variable `element_group`, all cells get the group 0.
* PUMGen translates periodic boundaries (6), for which it needs the neighbors
  the file names for every side. It stops if they are missing, or if two sides
  do not match.

### PUMI

[PUMI](https://github.com/SCOREC/core), also known as SCOREC Core or APF, stores
a mesh in one file per part. PUMGen needs as many ranks as there are parts; for
`mesh-0.smb` and `mesh-1.smb`:

```bash
mpiexec -n 2 pumgen -s apf mesh-.smb mesh.puml.h5
```

* The cells have to be tetrahedra.
* The group is in the integer tag `group` of the regions, the boundary condition
  in the integer tag `boundary condition` of the faces.
* The matches of the vertices give the periodic boundaries.

### SimModeler

PUMGen meshes models of SimModeler with SimModSuite, a commercial library by
[Simmetrix](https://www.simmetrix.com):

```bash
mpiexec -n 4 pumgen -s simmodsuite --license=simmodsuite.lic model.smd mesh.puml.h5
```

* The mesh sizes and the boundary conditions come from two cases of the model,
  or from an [XML file](XmlExample/meshAttributes.xml).
* Every region of the model is a group. They count from 0 on; PUMGen prints
  which region has which number.
* The mesh sizes may follow the wave speeds of a material model.
* Cells of order 2 may have curved edges.

See [Meshing models of SimModeler](docs/simmodeler.md) for all of this.

## What PUMGen checks

Before PUMGen writes a mesh, it looks for defects, and prints how many faces
have which boundary condition. For the box with the fault above, this is:

```text
Boundary conditions of the outer faces: 1 (942), 5 (2868)
Boundary conditions of the inner faces: 3 (84)
```

PUMGen does not write a mesh with

* no cells, or cells which have no volume, a negative one, or the same vertex
  twice,
* vertices which do not exist, or whose coordinates are not finite,
* faces with more than two cells, or with both cells on the same side,
* periodic boundaries which are not complete, or so close to each other that a
  cell reaches from one to the other.

It only warns if boundary conditions do not fit, e.g. a free surface between two
cells, or an outer face without a boundary condition. SeisSol does not accept
these either, unless its parameter file gives the numbers another meaning.

The message says where the first cells or faces with a defect are. With
`--mesh-check=warning`, PUMGen writes the mesh all the same, and with
`--mesh-check=none`, it does not look for defects. It does not check whether a
curved cell is folded.

## More documentation

* [Building PUMGen](docs/building.md): the libraries for all sources
* [Meshing models of SimModeler](docs/simmodeler.md): licenses, cases, the XML
  file, groups, curved cells
* [Velocity-aware meshing](docs/velocity-aware-meshing.md) with SimModeler and
  gmsh
* [The mesh file](docs/mesh-file.md): what is in it, and how to make it smaller
* [Developing PUMGen](docs/development.md): the structure of the code, and the
  tests
* [The PUML format](https://seissol.readthedocs.io/en/latest/puml-mesh-format.html)
  in the documentation of SeisSol
