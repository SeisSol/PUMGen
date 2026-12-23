// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "Hdf5.h"

#include <array>

namespace puml::hdf5 {

namespace {

/**
 * The types of HDF5 for a value: in the file, whose values are in little-endian order, or in the
 * memory.
 */
hid_t typeOf(bool isInteger, bool isSigned, std::size_t bytes, bool inFile) {
  if (!isInteger) {
    return inFile ? H5T_IEEE_F64LE : H5T_NATIVE_DOUBLE;
  }
  switch (bytes) {
  case sizeof(std::uint8_t):
    return inFile ? (isSigned ? H5T_STD_I8LE : H5T_STD_U8LE)
                  : (isSigned ? H5T_NATIVE_INT8 : H5T_NATIVE_UINT8);
  case sizeof(std::uint16_t):
    return inFile ? (isSigned ? H5T_STD_I16LE : H5T_STD_U16LE)
                  : (isSigned ? H5T_NATIVE_INT16 : H5T_NATIVE_UINT16);
  case sizeof(std::uint32_t):
    return inFile ? (isSigned ? H5T_STD_I32LE : H5T_STD_U32LE)
                  : (isSigned ? H5T_NATIVE_INT32 : H5T_NATIVE_UINT32);
  default:
    return inFile ? (isSigned ? H5T_STD_I64LE : H5T_STD_U64LE)
                  : (isSigned ? H5T_NATIVE_INT64 : H5T_NATIVE_UINT64);
  }
}

template <typename T>
void addList(hid_t object, const std::string& name, const std::vector<T>& values, hid_t fileType,
             hid_t memoryType) {
  const hsize_t count = values.size();
  const Handle space(checkH5Err(H5Screate_simple(1, &count, nullptr)), H5Sclose);
  const Handle attribute(
      checkH5Err(H5Acreate(object, name.c_str(), fileType, space, H5P_DEFAULT, H5P_DEFAULT)),
      H5Aclose);
  checkH5Err(H5Awrite(attribute, memoryType, values.data()));
}

} // namespace

void addAttribute(hid_t object, const std::string& name, const std::string& value) {
  const Handle space(checkH5Err(H5Screate(H5S_SCALAR)), H5Sclose);
  const Handle type(checkH5Err(H5Tcopy(H5T_C_S1)), H5Tclose);
  checkH5Err(H5Tset_size(type, H5T_VARIABLE));
  const Handle attribute(
      checkH5Err(H5Acreate(object, name.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT)), H5Aclose);
  const char* characters = value.c_str();
  checkH5Err(H5Awrite(attribute, type, &characters));
}

void addFixedLengthAttribute(hid_t object, const std::string& name, const std::string& value) {
  const Handle space(checkH5Err(H5Screate(H5S_SCALAR)), H5Sclose);
  const Handle type(checkH5Err(H5Tcopy(H5T_C_S1)), H5Tclose);
  checkH5Err(H5Tset_size(type, value.size()));
  checkH5Err(H5Tset_strpad(type, H5T_STR_NULLPAD));
  const Handle attribute(
      checkH5Err(H5Acreate(object, name.c_str(), type, space, H5P_DEFAULT, H5P_DEFAULT)), H5Aclose);
  checkH5Err(H5Awrite(attribute, type, value.data()));
}

void addAttribute(hid_t object, const std::string& name, const std::vector<std::string>& values) {
  std::vector<const char*> characters;
  characters.reserve(values.size());
  for (const auto& value : values) {
    characters.push_back(value.c_str());
  }
  const Handle type(checkH5Err(H5Tcopy(H5T_C_S1)), H5Tclose);
  checkH5Err(H5Tset_size(type, H5T_VARIABLE));
  checkH5Err(H5Tset_cset(type, H5T_CSET_UTF8));
  addList(object, name, characters, type, type);
}

void addAttribute(hid_t object, const std::string& name, const std::vector<std::int32_t>& values) {
  addList(object, name, values, H5T_STD_I32LE, H5T_NATIVE_INT32);
}

void addAttribute(hid_t object, const std::string& name, const std::vector<std::int64_t>& values) {
  addList(object, name, values, H5T_STD_I64LE, H5T_NATIVE_INT64);
}

void DatasetWriter::writeRows(const std::string& name, const Type& type, std::size_t rows,
                              std::size_t columns, const Rows& data) const {
  const int dimensions = columns == 0 ? 1 : 2;

  std::uint64_t firstRow = rows;
  MPI_Scan(MPI_IN_PLACE, &firstRow, 1, MPI_UINT64_T, MPI_SUM, comm);
  firstRow -= rows;
  std::uint64_t totalRows = rows;
  MPI_Allreduce(MPI_IN_PLACE, &totalRows, 1, MPI_UINT64_T, MPI_SUM, comm);

  // all ranks write as often; at least one row at once, however small the pieces are
  const std::size_t rowsAtOnce = std::max<std::size_t>(
      1, settings.chunkSize / (std::max<std::size_t>(columns, 1) * type.bytes));
  std::uint64_t rounds = (rows + rowsAtOnce - 1) / rowsAtOnce;
  MPI_Allreduce(MPI_IN_PLACE, &rounds, 1, MPI_UINT64_T, MPI_MAX, comm);

  const std::array<hsize_t, 2> fileSize{totalRows, columns};
  const Handle fileSpace(checkH5Err(H5Screate_simple(dimensions, fileSize.data(), nullptr)),
                         H5Sclose);
  const std::array<hsize_t, 2> memorySize{std::min(rows, rowsAtOnce), columns};
  const Handle memorySpace(checkH5Err(H5Screate_simple(dimensions, memorySize.data(), nullptr)),
                           H5Sclose);

  const Handle creation(checkH5Err(H5Pcreate(H5P_DATASET_CREATE)), H5Pclose);
  if (settings.filter != StorageSettings::Filter::None) {
    // the same for all ranks, as they create the dataset together
    const std::array<hsize_t, 2> chunk{
        std::max<hsize_t>(1, std::min<hsize_t>(settings.filterChunkSize, totalRows)), columns};
    checkH5Err(H5Pset_chunk(creation, dimensions, chunk.data()));
    if (settings.filter == StorageSettings::Filter::Deflate) {
      checkH5Err(H5Pset_deflate(creation, static_cast<unsigned>(settings.deflateStrength)));
    } else if (type.isInteger) {
      checkH5Err(H5Pset_scaleoffset(creation, H5Z_SO_INT, H5Z_SO_INT_MINBITS_DEFAULT));
    }
  }
  const Handle dataset(checkH5Err(H5Dcreate(file, ("/" + name).c_str(),
                                            typeOf(type.isInteger, type.isSigned, type.bytes, true),
                                            fileSpace, H5P_DEFAULT, creation, H5P_DEFAULT)),
                       H5Dclose);

  const Handle transfer(checkH5Err(H5Pcreate(H5P_DATASET_XFER)), H5Pclose);
  checkH5Err(H5Pset_dxpl_mpio(transfer, H5FD_MPIO_COLLECTIVE));
  const hid_t memoryType = typeOf(type.isInteger, type.isSigned, type.bytes, false);
  std::size_t written = 0;
  for (std::uint64_t round = 0; round < rounds; ++round) {
    const std::array<hsize_t, 2> count{std::min(rows - written, rowsAtOnce), columns};
    if (count[0] > 0) {
      const std::array<hsize_t, 2> begin{0, 0};
      const std::array<hsize_t, 2> start{firstRow + written, 0};
      checkH5Err(H5Sselect_hyperslab(memorySpace, H5S_SELECT_SET, begin.data(), nullptr,
                                     count.data(), nullptr));
      checkH5Err(H5Sselect_hyperslab(fileSpace, H5S_SELECT_SET, start.data(), nullptr, count.data(),
                                     nullptr));
    } else {
      // ranks without (further) data still take part in the collective write
      checkH5Err(H5Sselect_none(memorySpace));
      checkH5Err(H5Sselect_none(fileSpace));
    }
    checkH5Err(
        H5Dwrite(dataset, memoryType, memorySpace, fileSpace, transfer, data(written, count[0])));
    written += count[0];
  }
}

} // namespace puml::hdf5
