// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#ifndef PUMGEN_SRC_INPUT_SIMMODSUITE_SESSION_H_
#define PUMGEN_SRC_INPUT_SIMMODSUITE_SESSION_H_

#include <string>

#include "Api.h"

namespace simmodsuite {

struct LicenseSettings {
  /** The license file; if empty, SimModSuite looks for one itself */
  std::string file;
  /**
   * The features to check out, separated by commas; if empty, those PUMGen needs. Only licenses
   * for the license manager (RLM) have features.
   */
  std::string features;
};

/**
 * SimModSuite from its start, which takes the license, to its end, which returns it. There can be
 * one at a time only.
 */
class Session {
  public:
  /**
   * Writes a log of SimModSuite if a file is given for it.
   */
  Session(const LicenseSettings& license, const std::string& logFile);
  ~Session();
  Session(const Session&) = delete;
  Session& operator=(const Session&) = delete;

  private:
  bool hasLog;
};

/**
 * Reports the progress of one or several steps to the log.
 */
class Progress {
  public:
  Progress();
  ~Progress();
  Progress(const Progress&) = delete;
  Progress& operator=(const Progress&) = delete;

  [[nodiscard]] pProgress get() const { return progress; }

  private:
  pProgress progress;
};

} // namespace simmodsuite

#endif // PUMGEN_SRC_INPUT_SIMMODSUITE_SESSION_H_
