// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#ifndef PUMGEN_SRC_OUTPUT_HDF5_H_
#define PUMGEN_SRC_OUTPUT_HDF5_H_

#include <hdf5.h>
#include <mpi.h>

#include <algorithm>
#include <cstddef>
#include <cstdint>
#include <functional>
#include <string>
#include <type_traits>
#include <vector>

#include "helper/IntegerWidth.h"
#include "utils/logger.h"

namespace puml::hdf5 {

/**
 * Stops PUMGen if a function of HDF5 has failed; otherwise, returns what the function returned.
 */
template <typename T> T check(T status, const char* file, int line) {
  if (status < 0) {
    logError() << utils::nospace << "An HDF5 error occurred (" << file << ": " << line << ")";
  }
  return status;
}

#define checkH5Err(...) puml::hdf5::check(__VA_ARGS__, __FILE__, __LINE__)

/**
 * An identifier of HDF5, which is closed at the end of its scope.
 */
class Handle {
  public:
  Handle(hid_t id, herr_t (*close)(hid_t)) : id(id), close(close) {}
  ~Handle() { checkH5Err(close(id)); }
  Handle(const Handle&) = delete;
  Handle& operator=(const Handle&) = delete;

  // NOLINTNEXTLINE(google-explicit-constructor): the functions of HDF5 take the identifier
  operator hid_t() const { return id; }

  private:
  hid_t id;
  herr_t (*close)(hid_t);
};

/** Adds an attribute with a string to a file or a dataset. */
void addAttribute(hid_t object, const std::string& name, const std::string& value);

/** The same as a string of fixed length, which is not terminated. */
void addFixedLengthAttribute(hid_t object, const std::string& name, const std::string& value);

/** Adds an attribute with a list of strings in UTF-8. */
void addAttribute(hid_t object, const std::string& name, const std::vector<std::string>& values);

void addAttribute(hid_t object, const std::string& name, const std::vector<std::int32_t>& values);

void addAttribute(hid_t object, const std::string& name, const std::vector<std::int64_t>& values);

/**
 * How the datasets are stored.
 */
struct StorageSettings {
  enum class Filter {
    None,
    /** Drops the bits of integers which are the same in a chunk; other data is not filtered */
    ScaleOffset,
    Deflate,
  };

  /** The size of the pieces in which every rank writes its data, in bytes */
  std::size_t chunkSize = std::size_t{1} << 30;
  /** Whether integers are stored in the smallest type which holds all values of a dataset */
  bool compactIntegers = false;
  Filter filter = Filter::None;
  /** From 1 to 9, for the filter Deflate */
  int deflateStrength = 1;
  /** The number of rows HDF5 filters together */
  std::size_t filterChunkSize = 4096;
};

/**
 * Writes datasets, of which every rank holds some consecutive rows: the first ones are those of
 * the rank 0. All functions are collective.
 */
class DatasetWriter {
  public:
  DatasetWriter(hid_t file, const StorageSettings& settings, MPI_Comm comm)
      : file(file), settings(settings), comm(comm) {}

  /**
   * Writes a dataset with values of the type T, or of a smaller type if integers are compacted;
   * returns their size in the file in bytes. For a dataset of two dimensions, the values come row
   * by row, and columns is their number in a row; for one of a single dimension, it is 0.
   */
  template <typename T, typename Value>
  std::size_t write(const std::string& name, const std::vector<Value>& values,
                    std::size_t columns = 0) const {
    static_assert(std::is_integral_v<T> == std::is_integral_v<Value>);
    Type type{std::is_integral_v<T>, std::is_signed_v<T>, sizeof(T)};
    if constexpr (std::is_integral_v<T>) {
      if (settings.compactIntegers) {
        type.bytes = std::min(type.bytes, requiredBytes(values, type.isSigned));
      }
    }

    const std::size_t rowSize = std::max<std::size_t>(columns, 1);
    const std::size_t rows = values.size() / rowSize;
    if (type.bytes == sizeof(Value)) {
      // whether they are signed or not, the bytes of integers are the same
      writeRows(name, type, rows, columns, [&](std::size_t first, std::size_t /*count*/) {
        return static_cast<const void*>(values.data() + first * rowSize);
      });
    } else {
      // PUMGen converts the integers, as HDF5 does not write collectively if it has to convert
      // them, but needs that for the filters
      std::vector<unsigned char> converted;
      writeRows(name, type, rows, columns, [&](std::size_t first, std::size_t count) {
        converted.resize(count * rowSize * type.bytes);
        convertIntegers(values.data() + first * rowSize, count * rowSize, type.bytes,
                        converted.data());
        return static_cast<const void*>(converted.data());
      });
    }
    return type.bytes;
  }

  private:
  /** The type of the values in the file, which is the one in the memory but for the byte order */
  struct Type {
    bool isInteger;
    bool isSigned;
    std::size_t bytes;
  };
  /** Returns the given rows (the first one and their number) of this rank */
  using Rows = std::function<const void*(std::size_t, std::size_t)>;

  void writeRows(const std::string& name, const Type& type, std::size_t rows, std::size_t columns,
                 const Rows& data) const;

  /**
   * The size of the smallest integers which hold the values of all ranks. Data with negative
   * values is not reduced.
   */
  template <typename Value>
  [[nodiscard]] std::size_t requiredBytes(const std::vector<Value>& values, bool isSigned) const {
    std::uint64_t largest = 0;
    int negative = 0;
    for (const auto value : values) {
      if (std::is_signed_v<Value> && value < 0) {
        negative = 1;
      } else {
        largest = std::max(largest, static_cast<std::uint64_t>(value));
      }
    }
    MPI_Allreduce(MPI_IN_PLACE, &largest, 1, MPI_UINT64_T, MPI_MAX, comm);
    MPI_Allreduce(MPI_IN_PLACE, &negative, 1, MPI_INT, MPI_MAX, comm);
    if (negative != 0) {
      return sizeof(Value);
    }
    std::size_t bits = isSigned ? 1 : 0;
    for (; largest > 0; largest /= 2) {
      ++bits;
    }
    return compactIntegerBytes(bits);
  }

  template <typename Value>
  static void convertIntegers(const Value* values, std::size_t count, std::size_t bytes,
                              void* converted) {
    if (bytes == sizeof(std::uint8_t)) {
      std::copy_n(values, count, static_cast<std::uint8_t*>(converted));
    } else if (bytes == sizeof(std::uint16_t)) {
      std::copy_n(values, count, static_cast<std::uint16_t*>(converted));
    } else if (bytes == sizeof(std::uint32_t)) {
      std::copy_n(values, count, static_cast<std::uint32_t*>(converted));
    } else {
      std::copy_n(values, count, static_cast<std::uint64_t*>(converted));
    }
  }

  hid_t file;
  StorageSettings settings;
  MPI_Comm comm;
};

} // namespace puml::hdf5

#endif // PUMGEN_SRC_OUTPUT_HDF5_H_
