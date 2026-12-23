<!--
    SPDX-FileCopyrightText: 2023 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
-->

# PUMGen

A mesh converter to the PUML format, as used in SeisSol.

## Installing

See our [wiki](https://github.com/SeisSol/PUMGen/wiki) for detailed install instructions.

## Models of SimModeler

PUMGen meshes models of SimModeler with SimModSuite, a commercial library by
[Simmetrix](https://www.simmetrix.com):

```bash
mpiexec -n 4 pumgen -s simmodsuite --license=simmodsuite.lic model.smd mesh.puml.h5
```

The sizes of the cells and the boundary conditions come from the cases `mesh`
and `analysis` of the model (`--mesh` and `--analysis` choose others), or from a
file as in [XmlExample](XmlExample/meshAttributes.xml), given with `--xml`.

### Building with SimModSuite

Unpack all archives of SimModSuite into the same directory, and install
[easi](https://github.com/SeisSol/easi). PUMI (SCOREC) is not needed; it only
reads meshes in the APF format (`-DSCOREC=ON`).

```bash
cmake -DSIMMETRIX=ON -DSIMMETRIX_ROOT=<directory> -DSIM_MPI=openmpi4 ..
```

* `SIMMETRIX_ROOT`: the directory with `include` and `lib` of SimModSuite.
* `SIM_MPI`: the MPI library, as in the name of one of the files
  `libSimPartitionWrapper-<name>.a`. If there is none for your MPI library,
  compile it in `code/PartitionWrapper` of SimModSuite.
* `SIM_ARCHOS`: the directory in `lib`, if there are several, for example
  `x64_rhel8_gcc83`. By default, the one for the oldest system is taken.
* `SIM_VERSION`: the version, for example `2024.0-240616`. It is only needed if
  CMake asks for it.
* `PARASOLID`: `ON` for models with a Parasolid part.

### Licenses

The license itself is only needed when PUMGen runs. Which kind of license PUMGen
can read is, however, decided when it is compiled: from 2027 on, Simmetrix only
issues licenses for the license manager RLM, and the functions which read them
are in the library SimLicense, an archive of its own (`simlicense-linux64.tgz`).
Unpack it into the directory of SimModSuite as well and configure PUMGen anew.
CMake then prints `Licenses for SimModSuite: RLM`.

* PUMGen takes the license file given with `--license`, or the one in the
  environment variable `SIM_LICENSE_FILE`.
* For a license server, the license file consists of two lines:

  ```text
  HOST <host> ANY <port>
  ISV simmetrix
  ```

* PUMGen checks out all features it needs. If your license has others, name the
  ones to use with `--license-features`, separated by commas.

Without SimLicense, or with `-DSIM_RLM=OFF`, PUMGen reads the older license files
instead.

### Curved cells

With elements of order 2, the edges of the cells follow curved faces of the
model. To get them, set `Element Order` to `Quadratic (Curved)` in the meshing
case of SimModeler, or add `<elementOrder value="2"/>` to the XML file. The mesh
file then holds the additional nodes in the dataset `geometry_ho`, in the order
of gmsh. SeisSol does not compute with curved cells yet (as of 2026).
