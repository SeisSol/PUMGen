// SPDX-FileCopyrightText: 2025 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_HELPER_INSPHERECALCULATOR_H_
#define PUMGEN_SRC_HELPER_INSPHERECALCULATOR_H_

#include <mpi.h>

#include <vector>

#include "mesh/CellVertices.h"

/**
 * The insphere radius of each cell, as three times its volume over its surface area; for a cell
 * with a sphere touching all its faces, as a tetrahedron, that is the radius of that sphere.
 */
std::vector<double> calculateInsphere(const puml::CellVertices& cells);

/**
 * The smallest insphere radius of all cells of all ranks; infinity if there are none.
 */
double smallestInsphere(const puml::CellVertices& cells, MPI_Comm comm);

#endif // PUMGEN_SRC_HELPER_INSPHERECALCULATOR_H_
