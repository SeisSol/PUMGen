// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#include <mpi.h>

#include "Support.h"

#include <array>
#include <cstdlib>
#include <fstream>
#include <map>
#include <set>

using namespace simstandin;

namespace {
constexpr std::array<const char*, 6> PartNames{"SimModel", "SimPartitionedMesh", "the license",
                                               "MS",       "SimDiscrete",        "SimParasolid"};

std::set<Part> started;
std::map<std::string, int> undeleted;
void (*messageHandler)(int, const char*) = nullptr;
std::ofstream logFile;

const char* partName(Part part) { return PartNames[static_cast<std::size_t>(part)]; }
} // namespace

namespace simstandin {

void require(bool condition, const std::string& rule) {
  if (!condition) {
    std::cerr << "SimModSuite stand-in, rank " << PMU_rank() << ": " << rule << std::endl;
    MPI_Abort(MPI_COMM_WORLD, 1);
  }
}

void need(Part part, const char* function) {
  require(started.count(part) != 0,
          std::string(function) + " needs " + partName(part) + ", which is not started");
}

void start(Part part) {
  require(started.insert(part).second, std::string(partName(part)) + " is started twice");
}

void stop(Part part) {
  require(started.erase(part) != 0, std::string(partName(part)) + " is stopped without a start");
}

void fail(int code, const std::string& text) {
  if (messageHandler != nullptr) {
    messageHandler(Sim_WarningMsg, ("Code: " + std::to_string(code) + " String: " + text).c_str());
  }
  throw new Problem{code, text};
}

void count(const char* kind, int change) { undeleted[kind] += change; }

Handle::Handle(const char* kind) : kind(kind) { count(kind, 1); }
Handle::~Handle() { count(kind, -1); }

bool isTracing() {
  static const bool tracing = std::getenv("SIM_STANDIN_TRACE") != nullptr && PMU_rank() == 0;
  return tracing;
}

std::string nameOf(const ModelItem* item) {
  constexpr std::array<const char*, 5> Names{"vertex", "edge", "face", "region", "model"};
  require(item != nullptr, "a part of a model is needed instead of nullptr");
  const std::string name = Names[static_cast<std::size_t>(item->dimension)];
  return item->dimension < 4 ? name + " " + std::to_string(item->tag) : name;
}

} // namespace simstandin

void SimModel_start() {
  trace(__func__);
  start(Part::Models);
}
void SimModel_stop() {
  trace(__func__);
  stop(Part::Models);
  for (const auto part : started) {
    require(false, std::string(partName(part)) + " is not stopped before SimModel");
  }
  for (const auto& [kind, number] : undeleted) {
    require(number == 0, std::to_string(number) + " of the kind " + kind + " are not deleted");
  }
}
void SimPartitionedMesh_start(int* /*argc*/, char*** /*argv*/) {
  trace(__func__);
  start(Part::PartitionedMeshes);
}
void SimPartitionedMesh_stop() {
  trace(__func__);
  stop(Part::PartitionedMeshes);
}
void SimDiscrete_start(int /*unused*/) {
  trace(__func__);
  need(Part::License, __func__);
  start(Part::DiscreteModels);
}
void SimDiscrete_stop(int /*unused*/) {
  trace(__func__);
  stop(Part::DiscreteModels);
}
void MS_init() {
  trace(__func__);
  start(Part::Meshing);
}
void MS_exit() {
  trace(__func__);
  stop(Part::Meshing);
}

void Sim_logOn(const char* file) {
  trace(__func__);
  if (PMU_rank() == 0) {
    logFile.open(file);
    logFile << "The log of the SimModSuite stand-in\n";
  }
}
void Sim_logOff() {
  trace(__func__);
  logFile.close();
}
void Sim_setMessageHandler(void (*handler)(int, const char*)) { messageHandler = handler; }

void Sim_deleteString(char* text) {
  count("string", -1);
  delete[] text;
}

void Sim_readLicenseFile(const char* file) {
  trace(__func__, file == nullptr ? "(none)" : "(given)");
  // the stand-in only knows how the files for the license manager look like
  if (file != nullptr) {
    std::ifstream input(file);
    std::string line;
    while (std::getline(input, line)) {
      if (line.compare(0, 7, "LICENSE") == 0) {
        fail(200, "Invalid license file");
      }
    }
  }
  start(Part::License);
}
void Sim_unregisterAllKeys() {
  trace(__func__);
  stop(Part::License);
}

#if SIM_STANDIN_MAJOR < 18
int SimError_code(pSimError problem) { return problem->code; }
const char* SimError_toString(pSimError problem) { return problem->text.c_str(); }
#else
int SimInfo_code(pSimInfo problem) { return problem->code; }
const char* SimInfo_toString(pSimInfo problem) { return problem->text.c_str(); }
#endif

int PMU_rank() {
  int rank = 0;
  MPI_Comm_rank(MPI_COMM_WORLD, &rank);
  return rank;
}
int PMU_size() {
  int size = 1;
  MPI_Comm_size(MPI_COMM_WORLD, &size);
  return size;
}

pProgress Progress_new() { return new Progress; }
void Progress_delete(pProgress progress) { delete progress; }
void Progress_setCallback(pProgress progress,
                          void (*callback)(const char*, int, int, int, int, void*)) {
  progress->callback = callback;
}

pPList PList_new() { return new List; }
void PList_delete(pPList list) { delete list; }
void* PList_next(pPList list, void** position) {
  // the position is the number of items which have been returned
  auto& returned = reinterpret_cast<std::size_t&>(*position);
  return returned < list->items.size() ? list->items[returned++] : nullptr;
}
void* PList_item(pPList list, int i) { return list->items.at(static_cast<std::size_t>(i)); }
int PList_size(pPList list) { return static_cast<int>(list->items.size()); }
