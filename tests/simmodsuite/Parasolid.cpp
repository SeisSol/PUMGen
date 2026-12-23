// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#include "SimParasolidKrnl.h"

#include "Support.h"

using namespace simstandin;

void SimParasolid_start(int /*unused*/) {
  trace(__func__);
  need(Part::License, __func__);
  start(Part::Parasolid);
}
void SimParasolid_stop(int /*unused*/) {
  trace(__func__);
  stop(Part::Parasolid);
}
pNativeModel ParasolidNM_createFromFile(const char* file, int /*unused*/) {
  trace(__func__, file);
  need(Part::Parasolid, __func__);
  return new NativeModel;
}
