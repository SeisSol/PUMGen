// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause
#include "MeshCheck.h"

#include <algorithm>
#include <cmath>
#include <initializer_list>
#include <iterator>
#include <limits>
#include <numeric>
#include <sstream>
#include <string>
#include <tuple>
#include <utility>

#include "FaceKey.h"
#include "ParallelVertexFilter.h"
#include "helper/Exchange.h"
#include "utils/logger.h"

namespace puml {

namespace {

using Point = std::array<double, 3>;

constexpr int WholeCell = -1;
constexpr std::size_t MaxExamples = 3;

constexpr std::uint64_t MaxRounds = 16;
/** So many vertices in a row belong to the same round and rank when faces are matched */
constexpr std::uint64_t VerticesPerBlock = 256;

// what the boundary conditions mean, unless SeisSol is configured in another way

constexpr int Periodic = 6;
constexpr int FirstFaultTag = 65;

/** Whether faces with the boundary condition lie between two cells */
constexpr bool isInnerCondition(int condition) {
  return condition == 0 || condition == 3 || condition == Periodic || condition >= FirstFaultTag;
}

constexpr bool isKnownCondition(int condition) {
  return (condition >= 0 && condition <= 7) || condition >= FirstFaultTag;
}

/**
 * The cells and faces with defects this rank has found.
 */
class DefectList {
  public:
  void add(Defect defect, std::uint64_t cell, int face = WholeCell, int condition = 0) {
    auto& [count, examples] = found[static_cast<std::size_t>(defect)];
    ++count;
    insert(examples, {cell, face, condition, {}});
  }

  /** Adds something which is neither a cell nor a face, and has no example */
  void add(Defect defect) { ++found[static_cast<std::size_t>(defect)].count; }

  void addMany(Defect defect, std::uint64_t count) {
    found[static_cast<std::size_t>(defect)].count += count;
  }

  /** Whether any rank has found one of the defects. Collective. */
  [[nodiscard]] bool hasAny(std::initializer_list<Defect> defects, MPI_Comm comm) const {
    int any = std::any_of(
                  defects.begin(), defects.end(),
                  [&](Defect defect) { return found[static_cast<std::size_t>(defect)].count > 0; })
                  ? 1
                  : 0;
    MPI_Allreduce(MPI_IN_PLACE, &any, 1, MPI_INT, MPI_MAX, comm);
    return any != 0;
  }

  /** Joins what all ranks have found; the result is the same on all of them. Collective. */
  [[nodiscard]] std::vector<Finding> collect(MPI_Comm comm) const {
    int size = 1;
    MPI_Comm_size(comm, &size);
    std::vector<Found> all(static_cast<std::size_t>(size) * DefectCount);
    MPI_Allgather(found.data(), sizeof(found), MPI_BYTE, all.data(), sizeof(found), MPI_BYTE, comm);

    std::vector<Finding> findings;
    for (std::size_t d = 0; d < DefectCount; ++d) {
      Found joined;
      for (std::size_t i = d; i < all.size(); i += DefectCount) {
        joined.count += all[i].count;
        for (const auto& example : all[i].examples) {
          insert(joined.examples, example);
        }
      }
      if (joined.count > 0) {
        findings.push_back({static_cast<Defect>(d), joined.count, {}});
        std::copy_if(joined.examples.begin(), joined.examples.end(),
                     std::back_inserter(findings.back().examples),
                     [](const DefectExample& example) { return example.cell != NoCell; });
      }
    }
    return findings;
  }

  private:
  constexpr static std::uint64_t NoCell = std::numeric_limits<std::uint64_t>::max();
  using Examples = std::array<DefectExample, MaxExamples>;
  struct Found {
    std::uint64_t count = 0;
    /** In ascending order, with NoCell behind the last one */
    Examples examples{{{NoCell, 0, 0, {}}, {NoCell, 0, 0, {}}, {NoCell, 0, 0, {}}}};
  };

  static void insert(Examples& examples, DefectExample example) {
    for (auto& other : examples) {
      if (std::tie(example.cell, example.face) < std::tie(other.cell, other.face)) {
        std::swap(example, other);
      }
    }
  }

  std::array<Found, DefectCount> found;
};

// the cells

/**
 * For every corner of a cell three other vertices, in the order in which they span a positive
 * volume together with it. The volumes at the corners of a tetrahedron are all the same, and four
 * edges meet at the tip of a pyramid.
 */
struct Corners {
  std::size_t count;
  std::array<std::array<std::size_t, 4>, MaxCellVertices> vertices;
};

const Corners& cornersOf(CellType type) {
  static const Corners Tetrahedron{1, {{{0, 1, 2, 3}}}};
  static const Corners Hexahedron{8,
                                  {{{0, 1, 3, 4},
                                    {1, 2, 0, 5},
                                    {2, 3, 1, 6},
                                    {3, 0, 2, 7},
                                    {4, 7, 5, 0},
                                    {5, 4, 6, 1},
                                    {6, 5, 7, 2},
                                    {7, 6, 4, 3}}}};
  static const Corners Wedge{
      6, {{{0, 1, 2, 3}, {1, 2, 0, 4}, {2, 0, 1, 5}, {3, 5, 4, 0}, {4, 3, 5, 1}, {5, 4, 3, 2}}}};
  static const Corners Pyramid{4, {{{0, 1, 3, 4}, {1, 2, 0, 4}, {2, 3, 1, 4}, {3, 0, 2, 4}}}};
  switch (type) {
  case CellType::Hexahedron:
    return Hexahedron;
  case CellType::Wedge:
    return Wedge;
  case CellType::Pyramid:
    return Pyramid;
  case CellType::Tetrahedron:
  default:
    return Tetrahedron;
  }
}

template <typename T, std::size_t N>
bool hasDuplicates(const std::array<T, N>& values, std::size_t count) {
  for (std::size_t i = 1; i < count; ++i) {
    for (std::size_t j = 0; j < i; ++j) {
      if (values[i] == values[j]) {
        return true;
      }
    }
  }
  return false;
}

Point operator-(const Point& a, const Point& b) { return {a[0] - b[0], a[1] - b[1], a[2] - b[2]}; }

double squaredLength(const Point& a) { return a[0] * a[0] + a[1] * a[1] + a[2] * a[2]; }

double determinant(const Point& a, const Point& b, const Point& c) {
  return a[0] * (b[1] * c[2] - b[2] * c[1]) + a[1] * (b[2] * c[0] - b[0] * c[2]) +
         a[2] * (b[0] * c[1] - b[1] * c[0]);
}

enum class Orientation { Positive, Negative, Flat, Folded };

Orientation orientationOf(CellType type, const std::array<Point, MaxCellVertices>& vertices) {
  std::size_t positive = 0;
  std::size_t negative = 0;
  const auto& corners = cornersOf(type);
  for (std::size_t i = 0; i < corners.count; ++i) {
    const auto& [corner, first, second, third] = corners.vertices[i];
    const auto& x = vertices[corner];
    const auto a = vertices[first] - x;
    const auto b = vertices[second] - x;
    const auto c = vertices[third] - x;
    const double volume = determinant(a, b, c);
    // what the precision of the coordinates and of this computation may change, at most
    const double length =
        std::sqrt(std::max({squaredLength(a), squaredLength(b), squaredLength(c)}));
    const double distance = std::max({std::abs(x[0]), std::abs(x[1]), std::abs(x[2])}) + length;
    const double tolerance =
        16 * std::numeric_limits<double>::epsilon() * distance * length * length;
    positive += volume > tolerance ? 1 : 0;
    negative += volume < -tolerance ? 1 : 0;
  }
  if (positive > 0 && negative > 0) {
    return Orientation::Folded;
  }
  if (positive + negative < corners.count) {
    return Orientation::Flat;
  }
  return positive > 0 ? Orientation::Positive : Orientation::Negative;
}

/**
 * Checks every cell by itself.
 *
 * @return Whether the vertices of the cells are in the order of a mirrored one
 */
std::vector<bool> checkCells(const CellVertices& cells, std::uint64_t firstCell,
                             DefectList& defects) {
  std::vector<bool> mirrored(cells.cellCount());
  for (std::size_t i = 0; i < cells.cellCount(); ++i) {
    const auto cell = firstCell + i;
    const auto type = cells.type(i);
    const auto count = shapeOf(type).vertexCount;

    std::array<std::uint64_t, MaxCellVertices> numbers{};
    std::copy_n(cells.numbers(i), count, numbers.begin());
    if (hasDuplicates(numbers, count)) {
      defects.add(Defect::RepeatedVertex, cell);
      continue;
    }
    if (cells.isPeriodic() && hasDuplicates(cells.identified(i), count)) {
      defects.add(Defect::ThinPeriodicMesh, cell);
    }

    const auto vertices = cells.coordinates(i);
    if (!std::all_of(vertices.begin(), vertices.begin() + static_cast<std::ptrdiff_t>(count),
                     [](const Point& x) { return std::isfinite(x[0] + x[1] + x[2]); })) {
      defects.add(Defect::InvalidCoordinates, cell);
      continue;
    }
    switch (orientationOf(type, vertices)) {
    case Orientation::Positive:
      break;
    case Orientation::Negative:
      mirrored[i] = true;
      defects.add(Defect::MirroredCell, cell);
      break;
    case Orientation::Flat:
      defects.add(Defect::FlatCell, cell);
      break;
    case Orientation::Folded:
      defects.add(Defect::FoldedCell, cell);
      break;
    }
  }
  return mirrored;
}

// the faces

/** A face as one of its cells has it */
struct CellFace {
  FaceKey vertices;
  std::uint64_t cell;
  std::int32_t condition;
  std::uint8_t face;
  /**
   * The order in which the vertices go around the face, seen from outside of the cell: the opposite
   * order differs in the last bit
   */
  std::uint8_t order;
};
static_assert(sizeof(CellFace) == 48);

/**
 * The order of the vertices around a face, as CellFace has it.
 *
 * @param mirrored Whether the vertices of the cell are in the order of a mirrored one
 */
std::uint8_t orderAround(const CellShape& shape, std::size_t face,
                         const std::array<std::uint64_t, MaxCellVertices>& cellVertices,
                         const FaceKey& sorted, bool mirrored) {
  std::array<std::uint64_t, MaxFaceVertices> around{};
  const auto count = shape.faceVertexCount[face];
  for (std::size_t k = 0; k < count; ++k) {
    around[k] = cellVertices[shape.faceVertices[face][k]];
  }
  const auto smallest = static_cast<std::size_t>(
      std::distance(around.begin(), std::find(around.begin(), around.end(), sorted[0])));
  const auto next = around[smallest + 1 < count ? smallest + 1 : 0];
  const auto previous = around[smallest > 0 ? smallest - 1 : count - 1];
  std::size_t order = (next < previous) != mirrored ? 0 : 1;
  if (count == 4) {
    // which vertex is the one opposite of the smallest
    const auto opposite = around[(smallest + 2) % 4];
    order += 2 * static_cast<std::size_t>(std::distance(
                     sorted.begin(), std::find(sorted.begin(), sorted.end(), opposite)));
  }
  return static_cast<std::uint8_t>(order);
}

/** Whether a face has a vertex more than once, by its sorted vertices */
bool isDegenerate(const FaceKey& key) {
  return key[0] == key[1] || key[1] == key[2] || (key[2] == key[3] && key[3] != NoVertex);
}

/**
 * Calls the function for the faces of the cells with isWanted(cell): function(cell, face in the
 * cell, index of the face, its vertices as the cell has them, its key). It leaves out degenerate
 * faces, whose cells have a defect of their own.
 */
template <typename Predicate, typename Function>
void forEachFace(const CellVertices& cells, Predicate&& isWanted, Function&& function) {
  std::size_t firstFace = 0;
  for (std::size_t cell = 0; cell < cells.cellCount(); ++cell) {
    const auto& shape = shapeOf(cells.type(cell));
    if (isWanted(cell)) {
      const auto vertices = cells.identified(cell);
      for (std::size_t face = 0; face < shape.faceCount; ++face) {
        const auto key = faceKey(shape, face, vertices.data());
        if (!isDegenerate(key)) {
          function(cell, face, firstFace + face, vertices, key);
        }
      }
    }
    firstFace += shape.faceCount;
  }
}

/**
 * Where the cells of a face meet; it is the same for all faces with the same smallest vertex.
 */
struct MeetingPoint {
  std::uint64_t round;
  std::uint64_t rank;
  /** The number of the smallest vertex among those which the rank has in this round */
  std::uint64_t slot;
};

class FaceCheck {
  public:
  FaceCheck(DefectList& defects) : defects(defects) {}

  ConditionCounts outerFaces;
  ConditionCounts innerFaces;

  /** Checks faces, for which all of their cells have to be given. */
  void checkAll(CellFace* begin, CellFace* end) {
    std::sort(begin, end, [](const CellFace& a, const CellFace& b) {
      return std::tie(a.vertices, a.cell, a.face) < std::tie(b.vertices, b.cell, b.face);
    });
    while (begin != end) {
      const auto* next = std::find_if(
          begin + 1, end, [&](const CellFace& other) { return other.vertices != begin->vertices; });
      check(begin, next);
      begin += std::distance<const CellFace*>(begin, next);
    }
  }

  private:
  /** Checks a face by all of its cells. */
  void check(const CellFace* begin, const CellFace* end) {
    const auto& a = *begin;
    const auto count = std::distance(begin, end);
    const auto add = [&](Defect defect) { defects.add(defect, a.cell, a.face, a.condition); };
    // where the boundary conditions are not the same, the largest is the one which was given
    const auto condition = std::max_element(begin, end, [](const CellFace& x, const CellFace& y) {
                             return x.condition < y.condition;
                           })->condition;
    ++(count == 1 ? outerFaces : innerFaces)[condition];

    if (!std::all_of(begin, end, [](const CellFace& x) { return isKnownCondition(x.condition); })) {
      add(Defect::UnknownCondition);
    }
    if (count > 2) {
      add(Defect::CrowdedFace);
      return;
    }
    if (count == 1) {
      if (a.condition == Periodic) {
        add(Defect::LonePeriodicFace);
      } else if (isInnerCondition(a.condition)) {
        add(Defect::MissingNeighbor);
      }
      return;
    }
    const auto& b = begin[1];
    if ((a.order ^ b.order) != 1) {
      add(Defect::OverlappingCells);
    }
    // the periodic boundary condition is the same as none here
    const auto comparable = [](int x) { return x == Periodic ? 0 : x; };
    if (comparable(a.condition) != comparable(b.condition)) {
      add(Defect::UnequalConditions);
    }
    if ((isKnownCondition(a.condition) && !isInnerCondition(a.condition)) ||
        (isKnownCondition(b.condition) && !isInnerCondition(b.condition))) {
      add(Defect::UnexpectedNeighbor);
    }
  }

  DefectList& defects;
};

/**
 * Brings the cells of every face together, in several rounds to need less memory. Collective.
 */
void checkFaces(const Mesh& mesh, const CellVertices& cells, const std::vector<bool>& mirrored,
                std::uint64_t firstCell, std::size_t facesPerRound, FaceCheck& check,
                MPI_Comm comm) {
  int size = 1;
  MPI_Comm_size(comm, &size);
  std::uint64_t mostFaces = mesh.boundaries.size();
  MPI_Allreduce(MPI_IN_PLACE, &mostFaces, 1, MPI_UINT64_T, MPI_MAX, comm);
  std::uint64_t vertexCount = mesh.vertexCount();
  MPI_Allreduce(MPI_IN_PLACE, &vertexCount, 1, MPI_UINT64_T, MPI_SUM, comm);
  const std::uint64_t rounds = std::clamp<std::uint64_t>(mostFaces / facesPerRound, 1, MaxRounds);
  const auto meetingPoint = [&](const FaceKey& key) {
    const auto block = key[0] / VerticesPerBlock;
    return MeetingPoint{block / size % rounds, block % size,
                        block / size / rounds * VerticesPerBlock + key[0] % VerticesPerBlock};
  };
  const auto slotCount = (vertexCount / VerticesPerBlock / size / rounds + 1) * VerticesPerBlock;

  // the rounds in which a cell has faces, with a bit for each; and how many faces go to every rank
  std::vector<std::uint16_t> roundsOf(cells.cellCount());
  static_assert(MaxRounds <= 16);
  std::vector<std::vector<std::size_t>> counts(rounds, std::vector<std::size_t>(size));
  forEachFace(
      cells, [](std::size_t /*cell*/) { return true; },
      [&](std::size_t cell, std::size_t /*face*/, std::size_t /*index*/, const auto& /*vertices*/,
          const FaceKey& key) {
        const auto point = meetingPoint(key);
        roundsOf[cell] |= static_cast<std::uint16_t>(1U << point.round);
        ++counts[point.round][point.rank];
      });

  for (std::uint64_t round = 0; round < rounds; ++round) {
    ValuesByRank<CellFace> outgoing{{}, counts[round]};
    std::vector<std::size_t> next(size + 1, 0);
    std::partial_sum(counts[round].begin(), counts[round].end(), next.begin() + 1);
    outgoing.values.resize(next[size]);
    forEachFace(
        cells, [&](std::size_t cell) { return ((roundsOf[cell] >> round) & 1U) != 0; },
        [&](std::size_t cell, std::size_t face, std::size_t index, const auto& vertices,
            const FaceKey& key) {
          const auto point = meetingPoint(key);
          if (point.round == round) {
            outgoing.values[next[point.rank]] = {
                key, firstCell + cell, mesh.boundaries[index], static_cast<std::uint8_t>(face),
                orderAround(shapeOf(cells.type(cell)), face, vertices, key, mirrored[cell])};
            ++next[point.rank];
          }
        });
    const auto incoming = exchangeByRank(outgoing, comm).values;
    outgoing.values = {};

    // a counting sort brings the faces with the same smallest vertex together
    std::vector<std::size_t> place(slotCount + 1, 0);
    for (const auto& face : incoming) {
      ++place[meetingPoint(face.vertices).slot + 1];
    }
    std::partial_sum(place.begin(), place.end(), place.begin());
    std::vector<CellFace> faces(incoming.size());
    for (const auto& face : incoming) {
      auto& next = place[meetingPoint(face.vertices).slot];
      faces[next] = face;
      ++next;
    }
    std::size_t begin = 0;
    for (std::size_t slot = 0; slot < slotCount; ++slot) {
      // it has moved behind the last face of the slot
      const auto end = place[slot];
      check.checkAll(faces.data() + begin, faces.data() + end);
      begin = end;
    }
  }
}

/**
 * Fills in where the examples are. Collective.
 */
void locate(std::vector<Finding>& findings, const CellVertices& cells, std::uint64_t firstCell,
            MPI_Comm comm) {
  std::vector<Point> positions;
  for (const auto& finding : findings) {
    for (const auto& example : finding.examples) {
      Point position{};
      if (example.cell >= firstCell && example.cell < firstCell + cells.cellCount()) {
        const auto cell = example.cell - firstCell;
        const auto& shape = shapeOf(cells.type(cell));
        const auto vertices = cells.coordinates(cell);
        const bool whole = example.face == WholeCell;
        const auto count = whole ? shape.vertexCount : shape.faceVertexCount[example.face];
        for (std::size_t k = 0; k < count; ++k) {
          const auto& vertex = vertices[whole ? k : shape.faceVertices[example.face][k]];
          for (std::size_t d = 0; d < 3; ++d) {
            position[d] += vertex[d] / static_cast<double>(count);
          }
        }
      }
      positions.push_back(position);
    }
  }
  if (!positions.empty()) {
    MPI_Allreduce(MPI_IN_PLACE, positions.data(), static_cast<int>(3 * positions.size()),
                  MPI_DOUBLE, MPI_SUM, comm);
  }
  auto position = positions.begin();
  for (auto& finding : findings) {
    for (auto& example : finding.examples) {
      example.position = *position;
      ++position;
    }
  }
}

/**
 * Counts the vertices which have the same coordinates as another one, if parts of the mesh might
 * not be connected. Collective.
 */
void checkCoincidence(const Mesh& mesh, DefectList& defects, MPI_Comm comm) {
  if (!defects.hasAny({Defect::MissingNeighbor, Defect::LonePeriodicFace}, comm) ||
      defects.hasAny({Defect::InvalidCoordinates}, comm)) {
    return;
  }
  // a vertex which belongs to no cell may have any coordinates
  std::vector<double> coordinates;
  coordinates.reserve(mesh.geometry.size());
  for (std::size_t i = 0; i < mesh.geometry.size(); i += 3) {
    const auto* x = &mesh.geometry[i];
    if (std::isfinite(x[0] + x[1] + x[2])) {
      coordinates.insert(coordinates.end(), x, x + 3);
    }
  }
  const auto unique = filterVertices(coordinates, comm).coordinates.size() / 3;
  std::array<std::uint64_t, 2> counts{coordinates.size() / 3, unique};
  int rank = 0;
  MPI_Comm_rank(comm, &rank);
  MPI_Allreduce(MPI_IN_PLACE, counts.data(), 2, MPI_UINT64_T, MPI_SUM, comm);
  if (rank == 0) {
    defects.addMany(Defect::CoincidentVertices, counts[0] - counts[1]);
  }
}

/** The number of the first cell of this rank in the whole mesh. Collective. */
std::uint64_t firstCellOf(const Mesh& mesh, MPI_Comm comm) {
  const std::uint64_t count = mesh.cellCount();
  std::uint64_t first = 0;
  MPI_Exscan(&count, &first, 1, MPI_UINT64_T, MPI_SUM, comm);
  return first;
}

/** What to say about a defect: "<text>: <count>, e.g. <examples>. <hint>" */
struct Description {
  const char* text;
  const char* hint;
};

Description describe(Defect defect, const MeshCheckResult& result) {
  switch (defect) {
  case Defect::NoCells:
    return {"The mesh has no cells",
            "If a gmsh model has physical groups, gmsh only saves what belongs to one of them; so "
            "the volumes need a Physical Volume as well."};
  case Defect::InvalidCoordinates:
    return {"Cells with coordinates which are not finite", ""};
  case Defect::RepeatedVertex:
    return {"Cells which have a vertex more than once", ""};
  case Defect::ThinPeriodicMesh:
    return {"Cells which reach from one periodic boundary to the opposite one",
            "The mesh has to be at least three cells thick in every periodic direction."};
  case Defect::MirroredCell:
    return {"Cells of negative volume, whose vertices are in the order of a mirrored cell",
            "SeisSol 1.3 computes wrong results with them; later versions reorder the vertices."};
  case Defect::FlatCell:
    return {"Flat cells, which have no volume", ""};
  case Defect::FoldedCell:
    return {"Folded cells, which are turned inside out at some of their corners", ""};
  case Defect::CrowdedFace:
    return {"Faces which belong to more than two cells",
            result.periodic
                ? "The mesh has to be at least three cells thick in every periodic direction."
                : ""};
  case Defect::OverlappingCells:
    return {"Faces with both of their cells on the same side", ""};
  case Defect::LonePeriodicFace:
    return {"Periodic faces (boundary condition 6) without a cell on the other side",
            "The source has to tell which vertices are the same, e.g. by Periodic Surface in "
            "gmsh."};
  case Defect::MissingNeighbor:
    return {"Outer faces whose boundary condition (0, 3, or from 65 on) needs two cells", ""};
  case Defect::UnexpectedNeighbor:
    return {"Inner faces with the boundary condition of an outer face (1, 2, 4, 5 or 7)", ""};
  case Defect::UnequalConditions:
    return {"Inner faces with different boundary conditions on their two sides", ""};
  case Defect::UnknownCondition:
    return {"Faces with a boundary condition which SeisSol does not know (8 to 64)", ""};
  case Defect::CoincidentVertices:
    return {"Vertices at the same place as another one",
            "Parts of the mesh touch each other there without being connected; in gmsh, "
            "BooleanFragments or Coherence connects them."};
  }
  return {"", ""};
}

std::string describe(const Finding& finding, const MeshCheckResult& result) {
  const auto [text, hint] = describe(finding.defect, result);
  std::ostringstream message;
  message.precision(8);
  message << text;
  if (finding.defect != Defect::NoCells) {
    message << ": " << finding.count;
  }
  const char* separator = finding.count > finding.examples.size() ? ", e.g. " : ", ";
  for (const auto& example : finding.examples) {
    message << separator;
    if (example.face != WholeCell) {
      message << "face " << example.face << " of ";
    }
    const auto& x = example.position;
    message << "cell " << example.cell << " at (" << x[0] << ", " << x[1] << ", " << x[2] << ")";
    separator = "; ";
  }
  message << ".";
  if (hint[0] != 0) {
    message << " " << hint;
  }
  return message.str();
}

} // namespace

void checkVertexNumbers(const Mesh& mesh, MPI_Comm comm) {
  std::uint64_t vertexCount = mesh.vertexCount();
  MPI_Allreduce(MPI_IN_PLACE, &vertexCount, 1, MPI_UINT64_T, MPI_SUM, comm);
  const auto firstCell = firstCellOf(mesh, comm);
  std::size_t first = 0;
  for (std::size_t cell = 0; cell < mesh.cellCount(); ++cell) {
    const auto count = shapeOf(mesh.cellTypes[cell]).vertexCount;
    for (std::size_t i = first; i < first + count; ++i) {
      if (mesh.connectivity[i] >= vertexCount) {
        logError() << "The cell" << firstCell + cell << "has the vertex" << mesh.connectivity[i]
                   << ", but the mesh has only" << vertexCount << "vertices";
      }
    }
    first += count;
  }
}

MeshCheckResult checkMesh(const Mesh& mesh, const CellVertices& vertices, MPI_Comm comm,
                          std::size_t facesPerRound) {
  MeshCheckResult result;
  result.periodic = vertices.isPeriodic();
  result.cells = mesh.cellCount();
  MPI_Allreduce(MPI_IN_PLACE, &result.cells, 1, MPI_UINT64_T, MPI_SUM, comm);
  int rank = 0;
  MPI_Comm_rank(comm, &rank);

  DefectList defects;
  if (result.cells == 0 && rank == 0) {
    defects.add(Defect::NoCells);
  }
  const auto firstCell = firstCellOf(mesh, comm);
  const auto mirrored = checkCells(vertices, firstCell, defects);
  FaceCheck faces(defects);
  checkFaces(mesh, vertices, mirrored, firstCell, facesPerRound, faces, comm);
  checkCoincidence(mesh, defects, comm);

  result.findings = defects.collect(comm);
  locate(result.findings, vertices, firstCell, comm);
  result.outerFaces = sumOverRanks(faces.outerFaces, comm);
  result.innerFaces = sumOverRanks(faces.innerFaces, comm);
  return result;
}

bool reportMeshCheck(const MeshCheckResult& result) {
  // most of the inner faces have none
  auto innerFaces = result.innerFaces;
  innerFaces.erase(0);
  logInfo() << "Boundary conditions of the outer faces:" << describe(result.outerFaces).c_str();
  logInfo() << "Boundary conditions of the inner faces:" << describe(innerFaces).c_str();
  bool usable = true;
  bool unusualConditions = false;
  for (const auto& finding : result.findings) {
    logWarning() << describe(finding, result).c_str();
    usable = usable && !isError(finding.defect);
    unusualConditions = unusualConditions || (finding.defect >= Defect::MissingNeighbor &&
                                              finding.defect <= Defect::UnknownCondition);
  }
  if (unusualConditions) {
    logWarning() << "SeisSol only accepts these boundary conditions if its parameter file gives "
                    "them another meaning.";
  }
  return usable;
}

} // namespace puml
