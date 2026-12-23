<!--
    SPDX-FileCopyrightText: 2026 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
-->

# Meshing models of SimModeler

PUMGen meshes a model of SimModeler with SimModSuite, the library behind it, and
writes the mesh for SeisSol. This works with several ranks, also for meshes
which are too large for the user interface of SimModeler:

```bash
mpiexec -n 4 pumgen -s simmodsuite --license=simmodsuite.lic model.smd mesh.puml.h5
```

[Building PUMGen](building.md#simmodsuite) tells how to compile it with
SimModSuite. How to prepare a model is described in the documentation of
[SeisSol](https://seissol.readthedocs.io/en/latest/meshing-with-simmodeler.html).

The version of SimModeler must not be newer than the one of the SimModSuite
PUMGen has been compiled with. If the faces of the model intersect each other,
PUMGen prints where, and stops. It cannot make periodic meshes of a model;
[gmsh](../README.md#gmsh) can do that.

The mesh sizes and the boundary conditions are either in the model or in an XML
file.

## Cases of the model

PUMGen takes the mesh sizes from the meshing case `mesh`, and the boundary
conditions from the analysis case `analysis` of the model. Other names are given
like this:

```bash
pumgen -s simmodsuite --mesh "Mesh case 1" --analysis "Analysis case 1" model.smd
```

SimModeler offers the boundary conditions `freeSurface`, `dynamicRupture` and
`absorbing`, once it has been
[customized for SeisSol](https://github.com/SeisSol/Meshing/tree/master/SimModelerDownloadingBuilding#customizing-simmodeler-for-seissol).
Any other one needs an XML file, for example several numbers for the parts of a
fault.

The options of the surface and the volume mesher in the meshing case, such as
the smoothing, have no effect in PUMGen. They only have one in an XML file.

## XML file

With `--xml=<file>`, PUMGen uses neither of the cases. The file refers to the
vertices, edges, faces and regions of the model by the numbers SimModeler shows.
[This example](../XmlExample/meshAttributes.xml) has all elements:

| Element                               | Meaning                              |
| ------------------------------------- | ------------------------------------ |
| `freeSurface`, `dynamicRupture`,      | the faces with the boundary          |
| `absorbing`                           | conditions 1, 3 and 5                |
| `boundaryCondition`                   | the faces with the one in `tag`      |
| `globalMSize`                         | the mesh size where no other is set  |
| `vertexMSize`, `edgeMSize`,           | the mesh size at parts of the model  |
| `surfaceMSize`, `regionMSize`         |                                      |
| `MeshRefinementZoneCube`              | the mesh size in a cuboid            |
| `MeshSizePropagation`                 | the mesh size close to some faces    |
| `VelocityAwareMeshing`                | mesh sizes from a [material model]   |
| `gradation`                           | how fast the mesh size may change    |
| `area_AspectRatio`, `vol_AspectRatio` | which aspect ratios to aim at        |
| `SurfaceMeshing`, `VolumeMeshing`     | options of the meshers, as smoothing |
| `elementOrder`                        | the [order of the cells]             |
| `UseDiscreteMesh`                     | faces which keep the mesh they have  |
| `surfaceNoMesh`, `regionNoMesh`       | faces and regions without a mesh     |

[material model]: velocity-aware-meshing.md
[order of the cells]: #curved-cells

Every face should only have one boundary condition.

## Groups

The group of a cell tells the region of the model it lies in. The groups are not
the numbers of the regions in SimModeler, but count from 0 on, in the order in
which SimModSuite lists the regions. PUMGen prints both of them:

```text
Groups in the mesh: 0 (region 1), 1 (region 2)
```

The material model for a simulation has to use the groups in the mesh. In the
one for [velocity-aware meshing](velocity-aware-meshing.md#groups), they count
from 1 on instead.

## Curved cells

The edges of cells of order 2 follow curved faces of the model. To get such
cells, set `Element Order` to `Quadratic (Curved)` in the meshing case of
SimModeler, or add `<elementOrder value="2"/>` to the XML file. SimModSuite does
not offer higher orders.

The [mesh file](mesh-file.md#cells-of-higher-order) then holds the additional
nodes as well. SeisSol does not compute with curved cells yet (as of 2026): it
uses straight edges instead, or refuses the mesh.

## Licenses

PUMGen takes the license file given with `--license`, or the one in the
environment variable `SIM_LICENSE_FILE`.

From 2027 on, Simmetrix only issues licenses for the license manager RLM. PUMGen
only reads them if it has been
[compiled with SimLicense](building.md#the-library-for-licenses). Otherwise, it
only reads the older ones.

For licenses for RLM:

* If there is a license server, the license file consists of two lines:

  ```text
  HOST <host> ANY <port>
  ISV simmetrix
  ```

* PUMGen checks out all features it needs, and prints their names. If your
  license has others, name the ones to use with `--license-features`, separated
  by commas.

## More options

* `--analyseAR` prints how many cells have which aspect ratio, which should be
  below about 10.
* `--enforce-size` tells the volume mesher how strictly to keep to the mesh
  sizes, from 0 (the default) to 2.
* `--sim_log=<file>` writes the log of SimModSuite to a file.
* `--cad=<file>` names the Parasolid part of the model, if PUMGen has been
  compiled with `-DPARASOLID=ON`. By default, it is the file `<model>_nat.x_t`
  beside the model.
