// SPDX-FileCopyrightText: 2026 SeisSol Group
//
// SPDX-License-Identifier: BSD-3-Clause

#ifndef PUMGEN_TESTS_SIMMODSUITE_SIMSTANDIN_H_
#define PUMGEN_TESTS_SIMMODSUITE_SIMSTANDIN_H_

/**
 * A stand-in for SimModSuite, to build and to test PUMGen without a license.
 *
 * It holds nothing of SimModSuite: it declares the functions which PUMGen calls, as far as open
 * source codes show how they are used, and does not generate meshes. Instead, its models are text
 * files which hold the mesh already (see Model.cpp). It checks that the functions are called in a
 * sensible order, and that what they return is deleted.
 *
 * Whether PUMGen works with SimModSuite itself can only be tested with SimModSuite.
 */

#include <array>
#include <map>
#include <memory>
#include <set>
#include <string>
#include <utility>
#include <vector>

#include "SimStandInVersion.h"

/** What is thrown, and why a model is not valid */
#if SIM_STANDIN_MAJOR < 18
class SimError {
#else
class SimInfo {
#endif
  public:
  int code;
  std::string text;
};

namespace simstandin {

#if SIM_STANDIN_MAJOR < 18
using Problem = SimError;
#else
using Problem = SimInfo;
#endif

using Vector = std::array<double, 3>;

/** Something the caller has to delete */
class Handle {
  public:
  explicit Handle(const char* kind);
  virtual ~Handle();
  Handle(const Handle&) = delete;
  Handle& operator=(const Handle&) = delete;

  private:
  const char* kind;
};

// -------------------------------------------------------------------------------------- models

struct Model;

struct ModelItem {
  Model* model = nullptr;
  /** 0 to 3, or 4 for the whole model */
  int dimension = 4;
  int tag = 0;
  virtual ~ModelItem() = default;
};
struct GEntity : ModelItem {};
struct GFace : GEntity {};
struct GRegion : GEntity {
  /** The box which GR_containsPoint takes for the region */
  Vector lower{};
  Vector upper{};
};

struct Attribute {
  std::string imageClass;
};

/** A node of the tree of attributes; as a boundary condition, it has faces */
struct Node {
  std::string name;
  std::string imageClass;
  std::set<int> faces;
  virtual ~Node() = default;
};
struct InfoVoid : Node {};
struct ModelAssociation {
  Node* node;
};

struct SizeData {
  Vector point;
};

/** A case for the mesh or for the boundary conditions, or one of its children */
struct Case : Node {
  Model* model = nullptr;
  bool isAssociated = false;
  std::vector<std::unique_ptr<Node>> children;
  std::vector<std::unique_ptr<ModelAssociation>> associations;

  /** Whether it comes from MS_newMeshCase */
  bool isForMeshers = false;
  /** The order of the elements, in the regions with these tags or in all */
  int order = 1;
  std::set<int> orderRegions;
  std::string sizeName;
  double (*size)(SizeData*, void*) = nullptr;
  void* sizeData = nullptr;
};
struct AttributeManager {
  std::vector<std::unique_ptr<Case>> cases;
};

/** The mesh in the file of a model */
struct StoredMesh {
  struct Cell {
    int region;
    std::vector<int> vertices;
  };
  struct Facet {
    int face;
    std::vector<int> vertices;
  };
  std::vector<Vector> vertices;
  std::map<std::pair<int, int>, Vector> curvedEdges;
  std::vector<Cell> cells;
  std::vector<Facet> facets;
};

struct ModelBase {};
struct NativeModel : Handle {
  NativeModel() : Handle("native model") {}
};

// -------------------------------------------------------------------------------------- meshes

enum class CellShape { Tetrahedron, Wedge, Pyramid, Hexahedron };

struct Point {
  Vector position;
};
struct Entity {
  GEntity* classification = nullptr;
  Vector centroid{};
  int id = 0;
  /** The rank which owns the entity; only known for regions */
  int owner = -1;
};
struct Vertex : Entity {
  Point point;
};
struct Edge : Entity {
  std::array<Vertex*, 2> vertices;
  std::vector<Point> points;
};
struct Region;
struct Face : Entity {
  std::vector<Vertex*> vertices;
  std::array<Region*, 2> regions{};
};
struct Region : Entity {
  CellShape shape;
  std::vector<Vertex*> vertices;
  std::vector<Edge*> edges;
  std::vector<Face*> faces;
};
/** One part of a parallel mesh, or the mesh of a model itself */
struct Mesh {
  Model* model = nullptr;
  /** Only in the mesh of a model: two entities for every place where it intersects itself */
  std::vector<std::unique_ptr<Entity>> intersections;
  std::vector<std::unique_ptr<Vertex>> vertices;
  std::vector<std::unique_ptr<Edge>> edges;
  std::vector<std::unique_ptr<Face>> faces;
  std::vector<std::unique_ptr<Region>> regions;
};

struct Model : ModelBase {
  ModelItem domain;
  std::vector<std::unique_ptr<GEntity>> entities;
  std::vector<GFace*> faces;
  std::vector<GRegion*> regions;
  AttributeManager attributes;
  NativeModel* native = nullptr;
  Mesh surface;
  StoredMesh mesh;
  std::vector<std::unique_ptr<Problem>> problems;
  /** The attributes of the faces in the associated case */
  std::map<int, Attribute> faceAttributes;
};
struct DiscreteModel : Model {};

struct ParallelMesh : Handle {
  ParallelMesh() : Handle("mesh") {}
  Model* model = nullptr;
  bool hasSurface = false;
  int totalParts = 0;
  std::vector<std::unique_ptr<Mesh>> parts;
};

template <typename Item> struct Iterator : Handle {
  explicit Iterator(std::vector<Item*> items) : Handle("iterator"), items(std::move(items)) {}
  Item* next() { return position < items.size() ? items[position++] : nullptr; }
  std::vector<Item*> items;
  std::size_t position = 0;
};

struct List : Handle {
  List() : Handle("list") {}
  std::vector<void*> items;
};

struct Progress : Handle {
  Progress() : Handle("progress") {}
  void (*callback)(const char*, int, int, int, int, void*) = nullptr;
};

struct Mesher : Handle {
  Mesher(const char* kind, Case* meshing, ParallelMesh* mesh)
      : Handle(kind), meshing(meshing), mesh(mesh) {}
  Case* meshing;
  ParallelMesh* mesh;
};
struct SurfaceMesher : Mesher {
  using Mesher::Mesher;
};
struct VolumeMesher : Mesher {
  using Mesher::Mesher;
};

} // namespace simstandin

// ------------------------------------------------------------------------ start, end, messages

enum { Sim_InfoMsg, Sim_DebugMsg, Sim_WarningMsg, Sim_ErrorMsg };

void SimModel_start();
void SimModel_stop();
void SimPartitionedMesh_start(int* argc, char*** argv);
void SimPartitionedMesh_stop();
void SimDiscrete_start(int);
void SimDiscrete_stop(int);
void MS_init();
void MS_exit();
void Sim_logOn(const char* file);
void Sim_logOff();
void Sim_setMessageHandler(void (*handler)(int type, const char* message));
void Sim_deleteString(char* text);

// old licenses, also in the versions which have the ones of the license manager
void Sim_readLicenseFile(const char* file);
void Sim_unregisterAllKeys();

#if SIM_STANDIN_MAJOR < 18
typedef SimError* pSimError;
int SimError_code(pSimError);
const char* SimError_toString(pSimError);
#else
typedef SimInfo* pSimInfo;
int SimInfo_code(pSimInfo);
const char* SimInfo_toString(pSimInfo);
#endif

int PMU_rank();
int PMU_size();

typedef simstandin::Progress* pProgress;
pProgress Progress_new();
void Progress_delete(pProgress);
void Progress_setCallback(pProgress, void (*callback)(const char* what, int level, int startVal,
                                                      int endVal, int currentVal, void*));

typedef simstandin::List* pPList;
pPList PList_new();
void PList_delete(pPList);
void* PList_next(pPList, void** position);
void* PList_item(pPList, int i);
int PList_size(pPList);

// -------------------------------------------------------------------------------------- models

typedef simstandin::ModelBase* pModel;
typedef simstandin::Model* pGModel;
typedef simstandin::DiscreteModel* pDiscreteModel;
typedef simstandin::NativeModel* pNativeModel;
typedef simstandin::ModelItem* pModelItem;
typedef simstandin::GEntity* pGEntity;
typedef simstandin::GFace* pGFace;
typedef simstandin::GRegion* pGRegion;
typedef simstandin::Mesh* pMesh;
typedef simstandin::Iterator<simstandin::GFace>* GFIter;
typedef simstandin::Iterator<simstandin::GRegion>* GRIter;

pGModel GM_load(const char* file, pNativeModel, pProgress);
pNativeModel GM_nativeModel(pGModel);
void NM_release(pNativeModel);
int GM_isValid(pGModel, int level, pPList problems);
pMesh DM_getMesh(pDiscreteModel);
pModelItem GM_domain(pGModel);
pGEntity GM_entityByTag(pGModel, int dimension, int tag);
int GM_numFaces(pGModel);
GFIter GM_faceIter(pGModel);
pGFace GFIter_next(GFIter);
void GFIter_delete(GFIter);
GRIter GM_regionIter(pGModel);
pGRegion GRIter_next(GRIter);
void GRIter_delete(GRIter);
int GEN_tag(pGEntity);
int GR_containsPoint(pGRegion, double* point);

// ---------------------------------------------------------------------------------- attributes

typedef simstandin::AttributeManager* pAManager;
typedef simstandin::Node* pANode;
typedef simstandin::Case* pACase;
typedef simstandin::InfoVoid* pAttInfoVoid;
typedef simstandin::ModelAssociation* pModelAssoc;
typedef simstandin::Attribute* pAttribute;

#if SIM_STANDIN_MAJOR < 2024
pAManager GM_attManager(pGModel);
#else
pAManager GM_attManager(pGModel, bool);
#endif
pAManager AMAN_new();
pACase AMAN_findCase(pAManager, const char* name);
pACase AMAN_newCase(pAManager, const char* name, const char* type, pModel);
pAttInfoVoid AMAN_newAttInfoVoid(pAManager, const char* name, const char* type);
void AttNode_setImageClass(pANode, const char* name);
pPList AttNode_children(pANode);
void AttCase_addNode(pACase, pANode);
pModelAssoc AttCase_newModelAssoc(pACase, pANode);
void AMA_addGEntity(pModelAssoc, pGEntity);
void AttCase_setModel(pACase, pGModel);
void AttCase_associate(pACase, pProgress);
void AttCase_unassociate(pACase);
pAttribute GEN_attrib(pGEntity, const char* type);
char* Attribute_imageClass(pAttribute);

// ------------------------------------------------------------------------------------- meshing

struct MeshingOptions {};
typedef simstandin::SizeData* pSizeAttData;
typedef simstandin::ParallelMesh* pParMesh;
typedef simstandin::SurfaceMesher* pSurfaceMesher;
typedef simstandin::VolumeMesher* pVolumeMesher;

enum { ShapeMetricType_AspectRatio = 1 };
enum { ElementType_Triangle = 1 };
enum { MS_userDefinedType = 1 << 8 };

pACase MS_newMeshCase(pGModel);
void MS_deleteMeshCase(pACase);
void MS_processSimModelerMeshingAtts(pACase from, pACase to, MeshingOptions*);
void MS_setMeshSize(pACase, pModelItem, int type, double size, const char* expression);
void MS_setSizeAttFunc(pACase, const char* name, double (*size)(pSizeAttData, void*), void* data);
int SizeAttData_point(pSizeAttData, double* point);
void MS_setGlobalSizeGradationRate(pACase, double rate);
void MS_setVolumeShapeMetric(pACase, pModelItem, int metric, double value);
#if SIM_STANDIN_MAJOR < 11
void MS_setSurfaceShapeMetric(pACase, pModelItem, int metric, double value);
#else
void MS_setSurfaceShapeMetric(pACase, pModelItem, int metric, int element, double value);
#endif
void MS_addCubeRefinement(pACase, double size, double* center, double* width, double* height,
                          double* depth);
#if SIM_STANDIN_MAJOR < 15
void MS_setMeshSizePropagation(pACase, pGEntity, int type, double distance, double factor);
#else
void MS_setMeshSizePropagation(pACase, pGEntity, int, int type, double distance, double factor);
#endif
void MS_useDiscreteGeometryMesh(pACase, pGEntity, int noModification);
void MS_setNoMesh(pACase, pGEntity, int);
void MS_setMeshOrder(pACase, int order);
int MS_checkMeshIntersections(pMesh, pPList entities, pProgress);

pParMesh PM_new(int, pGModel, int parts);
void PM_setTotalNumParts(pParMesh, int parts);
int PM_numParts(pParMesh);
pMesh PM_mesh(pParMesh, int part);
void M_release(pParMesh);

pSurfaceMesher SurfaceMesher_new(pACase, pParMesh);
void SurfaceMesher_setSmoothing(pSurfaceMesher, int level);
void SurfaceMesher_setSmoothType(pSurfaceMesher, int type);
void SurfaceMesher_setFaceRotationLimit(pSurfaceMesher, double angle);
void SurfaceMesher_setSnapForDiscrete(pSurfaceMesher, int snap);
void SurfaceMesher_execute(pSurfaceMesher, pProgress);
void SurfaceMesher_delete(pSurfaceMesher);

pVolumeMesher VolumeMesher_new(pACase, pParMesh);
#if SIM_STANDIN_MAJOR < 2024
void VolumeMesher_setSmoothing(pVolumeMesher, int level);
#else
void VolumeMesher_setSmoothLevel(pVolumeMesher, int level);
#endif
void VolumeMesher_setSmoothType(pVolumeMesher, int type);
void VolumeMesher_setOptimization(pVolumeMesher, int optimization);
void VolumeMesher_setEnforceSize(pVolumeMesher, int enforce);
void VolumeMesher_execute(pVolumeMesher, pProgress);
void VolumeMesher_delete(pVolumeMesher);

// -------------------------------------------------------------------------------------- meshes

typedef simstandin::Entity* pEntity;
typedef simstandin::Vertex* pVertex;
typedef simstandin::Edge* pEdge;
typedef simstandin::Face* pFace;
typedef simstandin::Region* pRegion;
typedef simstandin::Point* pPoint;
typedef simstandin::Iterator<simstandin::Vertex>* VIter;
typedef simstandin::Iterator<simstandin::Edge>* EIter;
typedef simstandin::Iterator<simstandin::Face>* FIter;
typedef simstandin::Iterator<simstandin::Region>* RIter;

VIter M_vertexIter(pMesh);
pVertex VIter_next(VIter);
void VIter_delete(VIter);
EIter M_edgeIter(pMesh);
pEdge EIter_next(EIter);
void EIter_delete(EIter);
FIter M_classifiedFaceIter(pMesh, pGEntity, int closure);
pFace FIter_next(FIter);
void FIter_delete(FIter);
RIter M_regionIter(pMesh);
RIter M_classifiedRegionIter(pMesh, pGEntity);
pRegion RIter_next(RIter);
void RIter_delete(RIter);

int EN_id(pEntity);
void EN_setID(pEntity, int id);
int EN_isOwnerProc(pEntity);
pGEntity EN_whatIn(pEntity);
int EN_whatInType(pEntity);
void EN_centroid(pEntity, double* centroid);

void V_coord(pVertex, double* coordinates);
pVertex E_vertex(pEdge, int i);
int E_numPoints(pEdge);
pPoint E_point(pEdge, int i);
void P_coord(pPoint, double* coordinates);
pPList F_vertices(pFace, int direction);
pRegion F_region(pFace, int side);

enum rType { Rtet, Rwedge, Rpyramid, Rhex, Runknown };
rType R_topoType(pRegion);
pPList R_vertices(pRegion, int);
pPList R_edges(pRegion, int);
pFace R_face(pRegion, int i);
double R_aspectRatio(pRegion);

#endif // PUMGEN_TESTS_SIMMODSUITE_SIMSTANDIN_H_
