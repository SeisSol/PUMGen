// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#ifndef PUMGEN_TESTS_SIMMODSUITE_SIMPARASOLIDKRNL_H_
#define PUMGEN_TESTS_SIMMODSUITE_SIMPARASOLIDKRNL_H_

#include "SimStandIn.h"

void SimParasolid_start(int);
void SimParasolid_stop(int);
pNativeModel ParasolidNM_createFromFile(const char* file, int);

#endif // PUMGEN_TESTS_SIMMODSUITE_SIMPARASOLIDKRNL_H_
