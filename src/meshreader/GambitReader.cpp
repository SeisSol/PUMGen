// SPDX-FileCopyrightText: 2017 SeisSol Group
// SPDX-FileCopyrightText: 2017 Technical University of Munich
//
// SPDX-License-Identifier: BSD-3-Clause
// SPDX-FileContributor: Sebastian Rettenberger <sebastian.rettenberger@tum.de>

#include "GambitReader.h"

#include <limits>
#include <sstream>

#include "utils/logger.h"
#include "utils/stringutils.h"

namespace puml {

namespace {

constexpr const char* FileId = "** GAMBIT NEUTRAL FILE";
constexpr const char* EndOfSection = "ENDOFSECTION";
constexpr const char* NodalCoordinates = "NODAL COORDINATES";
constexpr const char* ElementCells = "ELEMENTS/CELLS";
constexpr const char* ElementGroupSection = "ELEMENT GROUP";
constexpr const char* BoundaryConditions = "BOUNDARY CONDITIONS";

/** Number of characters of a coordinate */
constexpr std::size_t CoordinateSize = 20;
/** Number of elements in a line of a group */
constexpr std::size_t ElementsPerGroupLine = 10;
/** Number of characters of the name of a set of faces */
constexpr std::size_t SetNameSize = 32;

constexpr auto WholeLine = std::numeric_limits<std::streamsize>::max();

/** The first line of a set of faces */
struct SetHeader {
  std::string name;
  std::size_t faces = 0;
};

/**
 * Reads <name> <kind of data> <number of faces> <number of values> <code>. The name has its own
 * columns and may have blanks; in a line without these columns, it is the first word.
 */
SetHeader parseSetHeader(const std::string& line) {
  constexpr std::size_t Numbers = 4;
  if (line.size() > SetNameSize) {
    auto name = line.substr(0, SetNameSize);
    utils::StringUtils::trim(name);
    std::istringstream stream(line.substr(SetNameSize));
    std::vector<std::size_t> numbers;
    for (std::size_t number = 0; stream >> number;) {
      numbers.push_back(number);
    }
    if (!name.empty() && numbers.size() >= Numbers) {
      return {name, numbers[1]};
    }
  }
  SetHeader header;
  int kind = 0;
  std::istringstream(line) >> header.name >> kind >> header.faces;
  return header;
}

/**
 * The boundary condition of a set, given by the digits at the end of its name; this works for
 * Simmetrix and the default tags of gmsh, which are actually strings.
 */
int boundaryTypeOf(const SetHeader& set) {
  const auto& name = set.name;
  if (name.empty() || name.back() < '0' || name.back() > '9') {
    logWarning() << "The" << set.faces << "faces of the set" << name
                 << "get the boundary condition 0, as its name does not end with a number";
  }
  int type = 0;
  int multiplier = 1;
  for (auto it = name.rbegin(); it != name.rend() && '0' <= *it && *it <= '9'; ++it) {
    type += multiplier * (*it - '0');
    multiplier *= 10;
  }
  // remove offset once
  return type >= 100 ? type - 100 : type;
}

template <typename T> void parse(const char* text, std::size_t size, T& value) {
  std::istringstream stream(std::string(text, size));
  stream >> value;
}

} // namespace

std::string GambitReader::nextLine() {
  std::string line;
  std::getline(file, line);
  return line;
}

void GambitReader::expectEndOfSection(const char* section) {
  auto line = nextLine();
  utils::StringUtils::rtrim(line); // remove \r
  if (line != EndOfSection) {
    logError() << "Invalid Gambit format: End of" << section << "expected, found" << line;
  }
}

GambitReader::GambitReader(const std::string& meshFile) : file(meshFile) {
  if (!file) {
    logError() << "Could not open mesh file" << meshFile.c_str();
  }

  nextLine(); // the version
  auto line = nextLine();
  utils::StringUtils::trim(line);
  if (line != FileId) {
    logError() << "Not a Gambit mesh file:" << meshFile.c_str();
  }
  nextLine(); // the internal name
  nextLine(); // PROGRAM: Gambit VERSION: x.y.z
  nextLine(); // the date
  nextLine(); // the names of the following numbers

  std::size_t groupCount = 0;
  std::size_t boundaryCount = 0;
  std::size_t dimensions = 0;
  file >> vertices.lines >> elements.lines >> groupCount >> boundaryCount >> dimensions;
  nextLine(); // the rest of the line
  if (dimensions != 3) {
    logError() << "Gambit file does not contain a 3 dimensional mesh";
  }
  line = nextLine();
  utils::StringUtils::trim(line);
  if (line != EndOfSection) {
    logError() << "Invalid Gambit format: End of header expected, found" << line;
  }

  findVertices();
  findElements();
  groups.resize(groupCount);
  for (auto& group : groups) {
    findGroup(group);
  }
  boundaries.resize(boundaryCount);
  for (auto& boundary : boundaries) {
    findBoundary(boundary);
  }
}

void GambitReader::findVertices() {
  auto line = nextLine();
  if (line.find(NodalCoordinates) == std::string::npos) {
    logError() << "Invalid Gambit format: Coordinates expected, found" << line;
  }
  vertices.position = file.tellg();
  vertices.lineSize = nextLine().size() + 1;
  file.seekg(vertices.position + vertices.lines * vertices.lineSize);
  expectEndOfSection("coordinates");
}

void GambitReader::findElements() {
  auto line = nextLine();
  if (line.find(ElementCells) == std::string::npos) {
    logError() << "Invalid Gambit format: Elements expected, found" << line;
  }
  elements.position = file.tellg();
  line = nextLine();
  elements.lineSize = line.size() + 1;
  file.seekg(elements.position + elements.lines * elements.lineSize);

  std::istringstream stream(line);
  std::size_t skipped = 0;
  stream >> skipped >> skipped >> skipped; // the element, its kind, and its number of vertices
  stream.seekg(1, std::stringstream::cur); // the white space
  elements.vertexStart = stream.tellg();
  // TODO works only for tetrahedrals
  utils::StringUtils::rtrim(line);
  if ((line.size() - elements.vertexStart) % 4 != 0) {
    logError() << "Invalid Gambit format: Mesh does not seem to contain tetrahedrals";
  }
  elements.vertexSize = (line.size() - elements.vertexStart) / 4;
  expectEndOfSection("elements");
}

void GambitReader::findGroup(GroupSection& section) {
  auto line = nextLine();
  while (line == EndOfSection) {
    line = nextLine();
  }
  if (line.find(ElementGroupSection) == std::string::npos) {
    logError() << "Invalid Gambit format: Group expected, found" << line;
  }

  // GROUP: <group> ELEMENTS: <number of elements> ...
  std::string name;
  std::istringstream(nextLine()) >> name >> section.group >> name >> section.lines;

  nextLine();
  nextLine();
  section.position = file.tellg();
  if (section.lines == 0) {
    expectEndOfSection("group");
    return;
  }
  line = nextLine();
  section.lineSize = line.size() + 1;
  utils::StringUtils::rtrim(line);
  if (line.size() % ElementsPerGroupLine != 0) {
    logError() << "Invalid Gambit format: Mesh does not contain" << ElementsPerGroupLine
               << "in one group line";
  }
  section.elementSize = line.size() / ElementsPerGroupLine;

  file.seekg(section.position + (section.lines / ElementsPerGroupLine) * section.lineSize);
  if (section.lines % ElementsPerGroupLine != 0) {
    // the last line has fewer elements
    const auto missing = ElementsPerGroupLine - section.lines % ElementsPerGroupLine;
    file.seekg(section.lineSize - missing * section.elementSize, std::ifstream::cur);
  }
  expectEndOfSection("group");
}

void GambitReader::findBoundary(BoundarySection& section) {
  auto line = nextLine();
  while (line == EndOfSection) {
    line = nextLine();
  }
  if (line.find(BoundaryConditions) == std::string::npos) {
    logError() << "Invalid Gambit format: Boundaries expected, found" << line;
  }

  const auto header = parseSetHeader(nextLine());
  section.lines = header.faces;
  section.type = boundaryTypeOf(header);

  section.position = file.tellg();
  if (section.lines == 0) {
    expectEndOfSection("boundaries");
    return;
  }

  // try lines of the same length first
  line = nextLine();
  section.lineSize = line.size() + 1;
  std::istringstream stream(line);
  std::size_t skipped = 0;
  stream >> skipped;
  section.elementSize = stream.tellg();
  stream >> skipped;
  section.elementTypeSize = static_cast<std::size_t>(stream.tellg()) - section.elementSize;
  stream >> skipped;
  const auto end = stream.tellg() == -1 ? line.size() : static_cast<std::size_t>(stream.tellg());
  section.faceSize = end - section.elementSize - section.elementTypeSize;

  file.seekg(section.position + section.lines * section.lineSize);
  line = nextLine();
  utils::StringUtils::rtrim(line); // remove \r
  if (line != EndOfSection) {
    logWarning() << "Gambit format does not seem to have a fixed boundary "
                    "line length. Trying with variable line length";
    section.variableLineLength = true;
    section.lineSize = 0;

    file.clear(); // the first try may have led beyond the end of the file
    file.seekg(section.position);
    for (std::size_t i = 0; i < section.lines; ++i) {
      file.ignore(WholeLine, '\n');
    }
    expectEndOfSection("boundaries");
  }
}

std::size_t GambitReader::groupEntryCount() const {
  std::size_t count = 0;
  for (const auto& group : groups) {
    count += group.lines;
  }
  return count;
}

std::size_t GambitReader::boundaryFaceCount() const {
  std::size_t count = 0;
  for (const auto& boundary : boundaries) {
    count += boundary.lines;
  }
  return count;
}

void GambitReader::readVertices(std::size_t start, std::size_t count, double* coordinates) {
  // the coordinates are at the end of a line
  constexpr std::size_t Size = 3 * CoordinateSize;
  file.clear();
  file.seekg(vertices.position + start * vertices.lineSize + vertices.lineSize - Size - 1);

  std::vector<char> buffer(Size);
  for (std::size_t i = 0; i < count; ++i) {
    file.read(buffer.data(), Size);
    for (std::size_t j = 0; j < 3; ++j) {
      parse(&buffer[j * CoordinateSize], CoordinateSize, coordinates[i * 3 + j]);
    }
    file.seekg(vertices.lineSize - Size, std::fstream::cur);
  }
}

void GambitReader::readElements(std::size_t start, std::size_t count,
                                std::uint64_t* elementVertices) {
  const auto size = 4 * elements.vertexSize;
  file.clear();
  file.seekg(elements.position + start * elements.lineSize + elements.vertexStart);

  std::vector<char> buffer(size);
  for (std::size_t i = 0; i < count; ++i) {
    file.read(buffer.data(), static_cast<std::streamsize>(size));
    for (std::size_t j = 0; j < 4; ++j) {
      auto& vertex = elementVertices[i * 4 + j];
      parse(&buffer[j * elements.vertexSize], elements.vertexSize, vertex);
      --vertex;
    }
    file.seekg(elements.lineSize - size, std::fstream::cur);
  }
}

void GambitReader::readGroups(std::size_t start, std::size_t count, ElementGroup* entries) {
  file.clear();
  auto section = groups.begin();
  const auto seek = [&]() {
    // to the group with the entry, some of which may be empty
    while (start >= section->lines) {
      start -= section->lines;
      ++section;
    }
    file.seekg(section->position + (start / ElementsPerGroupLine) * section->lineSize +
               (start % ElementsPerGroupLine) * section->elementSize);
  };

  std::vector<char> buffer;
  for (std::size_t i = 0; i < count; ++i, ++start) {
    if (i == 0 || start >= section->lines) {
      seek();
    } else if (start % ElementsPerGroupLine == 0) {
      // the end of the line before
      file.seekg(section->lineSize - section->elementSize * ElementsPerGroupLine,
                 std::fstream::cur);
    }
    buffer.resize(section->elementSize);
    file.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
    parse(buffer.data(), buffer.size(), entries[i].element);
    --entries[i].element;
    entries[i].group = section->group;
  }
}

void GambitReader::readBoundaries(std::size_t start, std::size_t count, GambitBoundaryFace* faces) {
  file.clear();
  auto section = boundaries.begin();
  const auto seek = [&]() {
    // to the set with the face, some of which may be empty
    while (start >= section->lines) {
      start -= section->lines;
      ++section;
    }
    file.seekg(section->position + start * section->lineSize);
    if (section->variableLineLength) {
      for (std::size_t i = 0; i < start; ++i) {
        file.ignore(WholeLine, '\n');
      }
    }
  };

  std::vector<char> buffer;
  for (std::size_t i = 0; i < count; ++i, ++start) {
    if (i == 0 || start >= section->lines) {
      seek();
    }
    auto& entry = faces[i];
    if (section->variableLineLength) {
      std::size_t elementType = 0;
      file >> entry.element >> elementType >> entry.face;
    } else {
      const auto faceStart = section->elementSize + section->elementTypeSize;
      buffer.resize(faceStart + section->faceSize);
      file.read(buffer.data(), static_cast<std::streamsize>(buffer.size()));
      parse(buffer.data(), section->elementSize, entry.element);
      parse(&buffer[faceStart], section->faceSize, entry.face);
      file.seekg(section->lineSize - buffer.size(), std::fstream::cur);
    }
    --entry.element;
    --entry.face;
    entry.type = section->type;
  }
}

} // namespace puml
