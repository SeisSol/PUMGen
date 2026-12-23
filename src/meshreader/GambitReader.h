// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#ifndef PUMGEN_SRC_MESHREADER_GAMBITREADER_H_
#define PUMGEN_SRC_MESHREADER_GAMBITREADER_H_

#include <cstddef>
#include <cstdint>
#include <fstream>
#include <string>
#include <vector>

namespace puml {

/** The group of an element */
struct ElementGroup {
  std::size_t element;
  int group;
};

/** The boundary condition of a face of an element */
struct GambitBoundaryFace {
  std::size_t element;
  unsigned int face;
  int type;
};

/**
 * Reads a mesh of tetrahedra in the neutral format of Gambit. All lines of a section have the same
 * length (but for the boundary conditions, where they may not), so that a part of the mesh can be
 * read without the ones before it. All numbers count from zero, unlike in the file.
 */
class GambitReader {
  public:
  /**
   * Opens the file and finds its sections.
   */
  explicit GambitReader(const std::string& meshFile);

  [[nodiscard]] std::size_t vertexCount() const { return vertices.lines; }
  [[nodiscard]] std::size_t elementCount() const { return elements.lines; }
  /** The number of entries of all groups; every element should be in exactly one group */
  [[nodiscard]] std::size_t groupEntryCount() const;
  [[nodiscard]] std::size_t boundaryFaceCount() const;

  // All of these read count items from the item start on, to a buffer which has to be large enough

  /** Three coordinates per vertex */
  void readVertices(std::size_t start, std::size_t count, double* coordinates);
  /** Four vertices per element */
  void readElements(std::size_t start, std::size_t count, std::uint64_t* elementVertices);
  void readGroups(std::size_t start, std::size_t count, ElementGroup* entries);
  void readBoundaries(std::size_t start, std::size_t count, GambitBoundaryFace* faces);

  private:
  struct FileSection {
    /** Where the section starts */
    std::size_t position = 0;
    /** The number of lines, or of items if a line has several */
    std::size_t lines = 0;
    std::size_t lineSize = 0;
  };

  struct ElementSection : FileSection {
    /** Where the vertices start in a line */
    std::size_t vertexStart = 0;
    std::size_t vertexSize = 0;
  };

  struct GroupSection : FileSection {
    std::size_t elementSize = 0;
    int group = 0;
  };

  struct BoundarySection : FileSection {
    int type = 0;
    // the sizes of the columns, in lines of the same length
    std::size_t elementSize = 0;
    std::size_t elementTypeSize = 0;
    std::size_t faceSize = 0;
    bool variableLineLength = false;
  };

  std::string nextLine();
  void expectEndOfSection(const char* section);
  void findVertices();
  void findElements();
  void findGroup(GroupSection& section);
  void findBoundary(BoundarySection& section);

  std::ifstream file;
  FileSection vertices;
  ElementSection elements;
  std::vector<GroupSection> groups;
  std::vector<BoundarySection> boundaries;
};

} // namespace puml

#endif // PUMGEN_SRC_MESHREADER_GAMBITREADER_H_
