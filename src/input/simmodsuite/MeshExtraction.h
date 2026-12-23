// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#ifndef PUMGEN_SRC_INPUT_SIMMODSUITE_MESHEXTRACTION_H_
#define PUMGEN_SRC_INPUT_SIMMODSUITE_MESHEXTRACTION_H_

#include "Api.h"
#include "input/MeshData.h"

namespace simmodsuite {

/**
 * Copies the parts of the mesh which this rank holds. The boundary conditions are those in the
 * case which is associated with the model. If edges of the mesh have a node besides their vertices,
 * the cells at these edges are of order 2.
 */
LocalMesh extractMesh(pGModel model, pParMesh mesh);

} // namespace simmodsuite

#endif // PUMGEN_SRC_INPUT_SIMMODSUITE_MESHEXTRACTION_H_
