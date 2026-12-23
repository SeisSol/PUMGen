<!--
    SPDX-FileCopyrightText: 2026 SeisSol Group

    SPDX-License-Identifier: BSD-3-Clause
-->

# Developing PUMGen

## Structure

A conversion in [pumgen.cpp](../src/pumgen.cpp) has three steps: `readMesh` gets
the mesh from its source, `checkMesh` looks for defects, and `writePumlFile`
writes the file.

| Directory        | What is in it                                             |
| ---------------- | --------------------------------------------------------- |
| `src/mesh`       | the type `Mesh`, and all that works on any mesh           |
| `src/input`      | the choice of the source, and netCDF, PUMI, SimModSuite   |
| `src/meshreader` | the files of gmsh and Gambit                              |
| `src/sizing`     | velocity-aware mesh sizes                                 |
| `src/output`     | the mesh file                                             |
| `src/helper`     | tools which know nothing of meshes                        |

`pumgen-sizefield` is in `src/sizefield.cpp`, and the options of `pumgen` in
`src/Options.cpp`.

All sources give the same type, [Mesh](../src/mesh/Mesh.h), in which every rank
holds some of the cells and some of the vertices. Everything behind the source
only knows this type. Hence, it neither depends on where a mesh comes from, nor
has to be changed for a new source.

### Adding a source

1. Write a function which returns a `Mesh`. The faces of the cells have the
   order of `CellShapes` in [CellType.h](../src/mesh/CellType.h). Two functions
   may help: `distributeMesh` spreads a mesh which rank 0 has read, and
   `filterVertices` merges vertices with the same coordinates.
2. Add the source to `MeshSource` and its name to `MeshSourceNames`, both in
   [MeshSource.h](../src/input/MeshSource.h), and call the function in
   `readMesh`.
3. If it needs a library, add an option and a definition `USE_...` to
   `CMakeLists.txt`. Only `MeshSource.cpp` asks for this definition.
4. Add tests, and the source to the [README](../README.md#usage).

## Tests

```bash
cmake -S . -B build -DMPIEXEC_PREFLAGS=--oversubscribe
cmake --build build -j 4
ctest --test-dir build --output-on-failure -j 4
```

Some tests need up to 7 ranks, which Open MPI only starts on fewer cores with
`--oversubscribe`. Without `h5diff`, the tests only check whether PUMGen
succeeds. They are:

* `pumgen.*`: PUMGen converts a mesh from `tests/fixtures`, and `h5diff`
  compares the result with a reference, or PUMGen has to print a given message.
* `unit.*`: parts of the code, with doctest, in `tests/unit`.
* `reader.*`: the parsers for gmsh with a very small buffer.
* `sizefield.*`: the grids of `pumgen-sizefield`.
* `puml.*`: PUML2, the library with which SeisSol reads a mesh, reads the files
  of PUMGen. This needs `-DPUML_DIR=<checkout of PUML2>`.

[generate.py](../tests/fixtures/generate.py) writes the meshes and the
references. It computes the references from the model in gmsh, and not with
PUMGen, so that they do not repeat its errors.

The options `-DNETCDF=ON`, `-DEASI=ON`, `-DSCOREC=ON` and `-DSIMMETRIX=ON` add
the tests which need these libraries.

To find errors in the use of the memory, configure with
`-DCMAKE_BUILD_TYPE=Debug -DSANITIZERS=address,undefined`. With Open MPI 5, such
a program may crash at once unless you set `OMPI_MCA_memory=^patcher`. If you
run it by hand, `ASAN_OPTIONS=detect_leaks=0` hides the memory leaks of the MPI
library, as the tests do.

### Without SimModSuite

SimModSuite needs a license. To compile and test the code for it without one,
there is a stand-in in `tests/simmodsuite`:

```bash
cmake -S tests/simmodsuite -B build-standin -DCMAKE_INSTALL_PREFIX=$HOME/standin
cmake --build build-standin --target install
cmake -S . -B build -DSIMMETRIX=ON -DSIM_MPI=standin \
  -DSIMMETRIX_ROOT=$HOME/standin/2026.0-000000 -DCMAKE_PREFIX_PATH=$HOME/easi
```

The stand-in declares the functions PUMGen calls, as open source codes use them,
and checks the order of the calls. It does not mesh anything: its models are
text files with a mesh inside. Hence, the tests with it cannot show whether
PUMGen works with SimModSuite. After changes in `src/input/SimModSuite.cpp` or
`src/input/simmodsuite`, mesh a model with SimModSuite as well.

With `-DSIM_VERSION=17.0-220511 -DRLM=OFF`, it stands in for an old version
without the library for licenses, some functions of which have other names.

## Before a commit

`pre-commit install` lets [pre-commit](https://pre-commit.com) check every
commit: the format of the code, the headers with the license, which every new
file needs, and the Markdown files. On GitHub, a workflow does the same, and
builds and tests PUMGen with GCC and Clang.
