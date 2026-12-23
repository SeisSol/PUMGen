<!--
    SPDX-FileCopyrightText: 2026 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
-->

# Building PUMGen

| Needed                         | For                      | Option of CMake  |
| ------------------------------ | ------------------------ | ---------------- |
| CMake 3.13, MPI                | all sources              |                  |
| C++17 compiler, e.g. GCC 11    | all sources              |                  |
| HDF5 1.10 with support for MPI | all sources              |                  |
| [easi]                         | velocity-aware meshing   | `-DEASI=ON`      |
| [netCDF] with support for MPI  | the source `netcdf`      | `-DNETCDF=ON`    |
| [PUMI]                         | the source `apf`         | `-DSCOREC=ON`    |
| [SimModSuite], easi            | the source `simmodsuite` | `-DSIMMETRIX=ON` |

[easi]: #easi
[netCDF]: #netcdf
[PUMI]: #pumi
[SimModSuite]: #simmodsuite

The numbers are the oldest versions which work. On Ubuntu 24.04, these packages
are enough for the sources without libraries of their own:

```bash
sudo apt-get install git build-essential cmake openmpi-bin libopenmpi-dev \
  libhdf5-openmpi-dev hdf5-tools
```

Then, get PUMGen with its submodules, configure, compile and install it:

```bash
git clone --recursive https://github.com/SeisSol/PUMGen.git pumgen
cmake -S pumgen -B pumgen/build -DCMAKE_INSTALL_PREFIX=$HOME/pumgen
cmake --build pumgen/build -j 4 --target install
```

If a library is not in one of the directories of the system, add the one it has
been installed to: `-DCMAKE_PREFIX_PATH="/path/to/hdf5;/path/to/easi"`. All
libraries have to be compiled for the same MPI library, and those in C++ with
the same compiler.

Further options:

* `CMAKE_BUILD_TYPE`: `Release` (the default), or `Debug`, which finds errors in
  the use of the memory, but is much slower.
* `BUILD_TESTING`: `OFF` leaves out the [tests](development.md#tests).
* `LOG_LEVEL`: how much PUMGen prints: `error`, `warning`, `info` (the default)
  or `debug`.

## easi

[easi](https://github.com/SeisSol/easi) evaluates material models for
[velocity-aware meshing](velocity-aware-meshing.md). Its
[documentation](https://easyinit.readthedocs.io/en/latest/getting_started.html)
tells how to install it, and which of its options the components of a material
model need. Without any of these, only yaml-cpp has to be there
(`libyaml-cpp-dev` in Ubuntu):

```bash
git clone https://github.com/SeisSol/easi.git
cmake -S easi -B easi/build -DCMAKE_INSTALL_PREFIX=$HOME/easi \
  -DASAGI=OFF -DLUA=OFF -DIMPALAJIT=OFF
cmake --build easi/build -j 4 --target install
```

## netCDF

The package of Ubuntu is `libnetcdf-mpi-dev`. As it is beside the library
without MPI, CMake needs to know where it is:
`-DNetCDF_ROOT=/usr/lib/x86_64-linux-gnu/netcdf/mpi`.

## PUMI

PUMGen reads the meshes of [PUMI](https://github.com/SCOREC/core) with PUMI
itself; its versions 2.2.9 and 4.2.1 have been tested. PUMI does not need any of
its own options for that:

```bash
git clone --recursive https://github.com/SCOREC/core.git pumi
cmake -S pumi -B pumi/build -DCMAKE_INSTALL_PREFIX=$HOME/pumi-install \
  -DCMAKE_C_COMPILER=mpicc -DCMAKE_CXX_COMPILER=mpicxx
cmake --build pumi/build -j 4 --target install
```

PUMGen does not need PUMI for models of SimModeler anymore.

## SimModSuite

[SimModSuite](https://www.simmetrix.com) is a commercial library. Unpack all of
its archives into the same directory, also the one of the library for licenses,
`simlicense-linux64.tgz`, which is a download of its own:

```bash
cmake -S pumgen -B pumgen/build -DSIMMETRIX=ON -DSIMMETRIX_ROOT=<directory> \
  -DSIM_MPI=openmpi4 -DCMAKE_PREFIX_PATH=$HOME/easi
```

* `SIMMETRIX_ROOT`: the directory with `include` and `lib`.
* `SIM_MPI`: the MPI library, as in the name of one of the files
  `libSimPartitionWrapper-<name>.a`. If there is none for your MPI library,
  compile it in `code/PartitionWrapper` of SimModSuite.
* `SIM_ARCHOS`: the directory in `lib`, if there are several, for example
  `x64_rhel8_gcc83`. By default, the one for the oldest system is taken.
* `SIM_VERSION`: the version, for example `2024.0-240616`. It is only needed if
  CMake asks for it.
* `PARASOLID`: `ON` for models with a Parasolid part.
* `SIM_RLM`: whether PUMGen reads licenses for the license manager RLM, see
  below.

SimModSuite uses functions for remote procedure calls (`xdr_...`), which recent
versions of the C library do not have anymore. PUMGen then links them from
`libtirpc` (`libtirpc-dev` in Ubuntu). If it is not in a directory of the
system, set `TIRPC` to the path of the library.

### The library for licenses

PUMGen needs a license only when it runs, see
[Licenses](simmodeler.md#licenses). But two different sets of functions read the
two kinds of licenses, and PUMGen has to be compiled for one of them:

* Licenses for the license manager RLM are the only ones Simmetrix issues from
  2027 on. The functions for them are in the library SimLicense, which is not in
  the archives of SimModSuite. If CMake finds it, it prints `Licenses for
  SimModSuite: RLM`.
* Older licenses do not need another library. PUMGen reads them if there is no
  SimLicense, or with `-DSIM_RLM=OFF`.

If you get a license for RLM for a PUMGen which has been built without
SimLicense, unpack SimLicense into the directory of SimModSuite, and configure
and compile PUMGen again.

## Spack

[Spack](https://spack.io) has a package for PUMGen, which builds the sources
without libraries of their own, or the one for SimModeler as well:

```bash
spack install pumgen
spack install pumgen +with_simmetrix
```

Spack cannot download SimModSuite. If you have installed it, tell Spack where it
is in `~/.spack/packages.yaml`:

```yaml
packages:
  simmetrix-simmodsuite:
    buildable: false
    externals:
    - spec: simmetrix-simmodsuite@2024.0-240616
      prefix: <directory>
```
