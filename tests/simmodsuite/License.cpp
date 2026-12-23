// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

// The licenses of the license manager RLM. A license file consists of lines like
//   LICENSE simmetrix geomsim_core 2026.0 permanent uncounted
// or, for a license server, of the lines HOST and ISV; the stand-in needs the former.

#include "SimLicense.h"

#include <fstream>
#include <set>
#include <sstream>
#include <string>

#include "Support.h"

using namespace simstandin;

void SimLicense_start(const char* features, const char* file) {
  trace(__func__, features);
  if (file == nullptr) {
    fail(200, "No license file");
  }
  std::set<std::string> licensed;
  std::ifstream input(file);
  std::string line;
  while (std::getline(input, line)) {
    std::istringstream words(line);
    std::string keyword;
    std::string vendor;
    std::string feature;
    if (words >> keyword >> vendor >> feature && keyword == "LICENSE" && vendor == "simmetrix") {
      licensed.insert(feature);
    }
  }
  std::istringstream wanted(features);
  std::string feature;
  while (std::getline(wanted, feature, ',')) {
    if (licensed.count(feature) == 0) {
      fail(200, "No license for feature " + feature);
    }
  }
  start(Part::License);
}

void SimLicense_stop() {
  trace(__func__);
  stop(Part::License);
}
