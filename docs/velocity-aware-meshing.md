<!--
    SPDX-FileCopyrightText: 2026 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
-->

# Velocity-aware meshing

The slower a wave is, the shorter it is at the same frequency, and the smaller
the cells have to be which resolve it. PUMGen takes the mesh size from the wave
speeds of a material model:

```text
mesh size = wave speed / (frequency * elements per wavelength)
```

The wave speed is the one of the shear waves, or of the pressure waves if there
are no shear waves, as in water. With two elements per wavelength, SeisSol
resolves the frequency if it has been compiled with `-DORDER=6` (see
[Käser et al., 2008](https://doi.org/10.1111/j.1365-246X.2008.03781.x)).

For this, PUMGen has to be [compiled with easi](building.md#easi).

## Settings

An XML file tells where the mesh has to resolve which frequency:

```xml
<VelocityAwareMeshing easiFile="material.yaml" elementsPerWaveLength="2">
    <VelocityRefinementCuboid frequency="0.5"
                              centerX="0" centerY="0" centerZ="-500"
                              halfSizeX="4000" halfSizeY="4000" halfSizeZ="500"
                              bypassFindRegionAndUseGroup="1"/>
    <VelocityRefinementCuboid frequency="0.5"
                              centerX="0" centerY="0" centerZ="-3000"
                              halfSizeX="4000" halfSizeY="4000" halfSizeZ="2000"
                              bypassFindRegionAndUseGroup="2"/>
</VelocityAwareMeshing>
```

* `easiFile` is the material model with `rho`, `mu` and `lambda`, as SeisSol
  uses it.
* `bypassFindRegionAndUseGroup` is the group whose material PUMGen uses in the
  whole cuboid.
* `rotationZAnticlockwiseFromX`, if given, turns the cuboid by this angle in
  degrees around the z axis.

Where cuboids overlap, the highest frequency counts. Outside of them, the other
mesh sizes of the model apply.

## With SimModeler

Add the element to the [XML file](simmodeler.md#xml-file) with the other
settings:

```bash
pumgen -s simmodsuite --xml=meshAttributes.xml model.smd mesh.puml.h5
```

Without `bypassFindRegionAndUseGroup`, PUMGen looks up the region every point
lies in. This may take long for a complex model, and does not work for the
regions of a discrete one.

### Groups

While PUMGen meshes a model, its regions count from 1 on in the material model.
In the mesh, they count from 0 on. PUMGen prints both:

```text
Groups in the easi file: 1 (region 1), 2 (region 2)
Groups in the mesh: 0 (region 1), 1 (region 2)
```

Hence, the simulation needs other groups in the material model than the meshing,
and so does `--velocity-check`.

## With gmsh

`pumgen-sizefield` is compiled together with PUMGen. It evaluates the mesh size
on a grid for every cuboid, and writes a file for gmsh:

```bash
pumgen-sizefield --spacing 500 velocity.xml size
```

The spacing of the grid should be about the smallest mesh size. Every cuboid
needs `bypassFindRegionAndUseGroup`, which is the tag of a physical volume. The
cuboid only has an effect in this volume.

Then, include `size.geo` at the end of the model, after the physical volumes:

```c
Mesh.MeshSizeExtendFromBoundary = 0;
Mesh.MeshSizeFromPoints = 0;
Mesh.MeshSizeFromCurvature = 0;
Mesh.MeshSizeMax = 3000; // outside of the cuboids
Mesh.Algorithm = 5;      // the default one misses sizes inside of a surface
Include "size.geo";
```

`size.geo` reads the grids from the files `size-0.bin`, `size-1.bin` etc. in the
same directory.

## Checking the mesh

For a mesh from any source, `--velocity-check` compares the edges of the cells
with the mesh size:

```bash
pumgen -s msh4 --velocity-check=velocity.xml model.msh mesh.puml.h5
```

```text
Velocity check: 4321 of 6615 cells lie in refinement regions ...
Velocity check, mean edge: p50 1.12, p90 1.41, p99 1.73, max 2.18; ...
Velocity check, longest edge: p50 1.41, p90 1.79, p99 2.3, max 2.86; ...
```

In this mesh, the mean edge of half of the cells (`p50`) is at most 1.12 times
as long as the mesh size, and the one of 99 % of the cells (`p99`) at most 1.73
times. If the ratios are much larger, the mesh is coarser than it should be.
