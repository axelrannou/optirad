# Geometry Module (`optirad_geometry`)

The geometry module provides spatial data structures and operations: 3D grids, volumes, structures with contour rasterization, coordinate systems, and mathematical utilities.

**Library:** `optirad_geometry`  
**Dependencies:** `optirad_utils`  
**Optional:** OpenMP (voxel dilation)

## Files

| File | Description |
|------|-------------|
| `Grid.hpp/cpp` | 3D grid with coordinate transforms |
| `Volume.hpp/cpp` | Templated 3D volume on a Grid |
| `Structure.hpp/cpp` | ROI with contours and voxel rasterization |
| `StructureSet.hpp/cpp` | Collection of structures |
| `CoordinateSystem.hpp/cpp` | Patient↔world, voxel↔world transforms |
| `MathUtils.hpp` | Vec3, Mat3, rotation matrices, BEV↔LPS transforms |
| `VoxelDilation.hpp` | 3D morphological dilation (header-only) |

## Classes

### Grid

Defines a 3D rectilinear grid with DICOM image orientation and coordinate transforms.

```cpp
class Grid {
    // Setup
    void setDimensions(size_t nx, size_t ny, size_t nz);
    void setSpacing(double dx, double dy, double dz);      // mm
    void setOrigin(const Vec3& origin);                     // mm, LPS
    void setPatientPosition(const std::string& pos);        // e.g. "HFS"
    void setImageOrientation(const std::array<double, 6>& orient);
    void setSliceThickness(double thickness);

    // Queries
    std::array<size_t, 3> getDimensions() const;            // {nx, ny, nz}
    Vec3 getSpacing() const;                                // {dx, dy, dz}
    Vec3 getOrigin() const;
    size_t getNumVoxels() const;                            // nx × ny × nz

    // Coordinate transforms
    Vec3 voxelToPatient(const Vec3& ijk) const;             // Voxel → LPS
    Vec3 patientToVoxel(const Vec3& lps) const;             // LPS → Voxel

    // Direction vectors (from image orientation)
    Vec3 getRowDirection() const;
    Vec3 getColumnDirection() const;
    Vec3 getSliceDirection() const;

    // Coordinate arrays for each axis
    std::vector<double> getXCoordinates() const;
    std::vector<double> getYCoordinates() const;
    std::vector<double> getZCoordinates() const;

    // Static helpers
    static Grid createDoseGrid(const Grid& ctGrid, const Vec3& doseResolution);
    static std::vector<size_t> mapVoxelIndices(const Grid& fromGrid, const Grid& toGrid,
                                                const std::vector<size_t>& fromIndices);
};
```

#### Coordinate System

OptiRad uses the DICOM LPS (Left-Posterior-Superior) patient coordinate system:

**Voxel-to-patient transform:**

The `voxelToPatient()` method applies the DICOM affine transform:

$$P = O + i \cdot \Delta x \cdot \hat{r} + j \cdot \Delta y \cdot \hat{c} + k \cdot \Delta z \cdot \hat{s}$$

Where:
- $O$ = grid origin (image position of first slice)
- $\Delta x, \Delta y, \Delta z$ = voxel spacing
- $\hat{r}, \hat{c}, \hat{s}$ = row, column, slice direction vectors

#### Dose Grid Creation

`Grid::createDoseGrid()` creates a dose calculation grid from the CT grid with different resolution:

```cpp
Grid doseGrid = Grid::createDoseGrid(ctGrid, {2.5, 2.5, 2.5});  // 2.5mm dose grid
```

Voxel indices can be mapped between grids:
```cpp
auto doseIndices = Grid::mapVoxelIndices(ctGrid, doseGrid, ctIndices);
```

### Volume\<T\>

Template class for 3D volumetric data stored on a `Grid`.

```cpp
template<typename T>
class Volume {
    void setGrid(const Grid& grid);
    const Grid& getGrid() const;
    void allocate();                                // Allocate memory for grid dimensions

    T& at(size_t i, size_t j, size_t k);            // 3D access
    const T& at(size_t i, size_t j, size_t k) const;

    T* data();                                      // Raw data pointer
    const T* data() const;
    size_t size() const;                            // Total number of voxels

    std::vector<double> getXCoordinates() const;
    std::vector<double> getYCoordinates() const;
    std::vector<double> getZCoordinates() const;
};
```

**Type aliases:**
```cpp
using CTVolume   = Volume<int16_t>;    // Hounsfield Units
using DoseVolume = Volume<double>;      // Dose in Gy
```

**Memory layout:** Data is stored as a flat 1D array in row-major order (i varying fastest). Index: `k * ny * nx + j * nx + i`.

### Structure

Represents a single Region of Interest (ROI) with contour data and rasterized voxel indices.

```cpp
struct Contour {
    std::vector<std::array<double, 3>> points;     // LPS coordinates (mm)
    double zPosition = 0.0;                         // Slice position
};

class Structure {
    void setName(const std::string& name);
    void setType(const std::string& type);          // "TARGET", "OAR", "EXTERNAL", "UNKNOWN"
    void setROINumber(int num);
    void setColor(uint8_t r, uint8_t g, uint8_t b);

    // Contour data (from DICOM RT-STRUCT)
    void addContour(const Contour& contour);
    const std::vector<Contour>& getContours() const;
    size_t getContourCount() const;

    // Voxel indices (after rasterization)
    void setVoxelIndices(const std::vector<size_t>& indices);
    const std::vector<size_t>& getVoxelIndices() const;
    size_t getVoxelCount() const;

    // Optimization parameters
    void setPriority(int priority);
    void setAlphaX(double alpha);                   // Radiobiology parameter
    void setBetaX(double beta);                     // Radiobiology parameter

    // Visibility (GUI)
    void setVisible(bool visible);
    bool isVisible() const;

    // Rasterize contours to voxel indices
    void rasterizeContours(const Grid& ctGrid);
};
```

#### Structure Types

| Type | Description | Typical Use |
|------|-------------|-------------|
| `TARGET` | Target volume (PTV, CTV, GTV) | Optimization target with prescribed dose |
| `OAR` | Organ at risk | Dose constraint (overdose penalty) |
| `EXTERNAL` | External body contour | Patient outline |
| `UNKNOWN` | Unclassified structure | — |

#### Contour Rasterization

`rasterizeContours()` converts polygon contours to a set of voxel indices on the CT grid using a scanline algorithm:

1. For each contour slice, find the matching CT slice by z-position
2. Apply point-in-polygon test for each voxel center on that slice
3. Collect all enclosed voxel linear indices

### StructureSet

Collection of `Structure` objects with batch operations.

```cpp
class StructureSet {
    void addStructure(std::unique_ptr<Structure> structure);
    const Structure* getStructure(size_t index) const;
    Structure* getStructure(size_t index);
    const Structure* getStructureByName(const std::string& name) const;
    size_t getCount() const;
    void clear();

    // Rasterize all structure contours on the grid
    void rasterizeContours(const Grid& ctGrid);
};
```

**Ownership:** `StructureSet` owns `Structure` objects via `std::unique_ptr`. Move-only (copy deleted).

### CoordinateSystem

Patient↔world and voxel↔world coordinate transformations.

```cpp
class CoordinateSystem {
    Vec3 patientToWorld(const Vec3& patient) const;
    Vec3 worldToPatient(const Vec3& world) const;
    Vec3 voxelToWorld(int i, int j, int k) const;
    void worldToVoxel(const Vec3& world, int& i, int& j, int& k) const;

    void setOrigin(const Vec3& origin);
    void setSpacing(const Vec3& spacing);
};
```

### Mathematical Utilities (`geometry/MathUtils.hpp`)

#### Types

```cpp
using Vec3 = std::array<double, 3>;

struct Mat3 {
    double m[3][3];
    Mat3();                     // Identity matrix
    Vec3 operator*(const Vec3& v) const;    // Matrix-vector product
};
```

#### Vector Operations

```cpp
double dot(const Vec3& a, const Vec3& b);
Vec3   cross(const Vec3& a, const Vec3& b);
double norm(const Vec3& v);
Vec3   normalize(const Vec3& v);
Vec3   vecAdd(const Vec3& a, const Vec3& b);
Vec3   vecSub(const Vec3& a, const Vec3& b);
Vec3   vecScale(const Vec3& v, double s);
```

#### Matrix Operations

```cpp
Mat3 transpose(const Mat3& m);
Mat3 matMul(const Mat3& a, const Mat3& b);
Mat3 inverse(const Mat3& m);
```

#### Rotation Matrix

```cpp
Mat3 getRotationMatrix(double gantryAngleDeg, double couchAngleDeg);
```

Returns the combined gantry + couch rotation matrix used to transform between BEV (Beam's Eye View) and LPS (patient) coordinates.

#### BEV ↔ LPS Transforms

```cpp
Vec3 vecMulMatTranspose(const Vec3& v, const Mat3& m);
```

Used for transforming ray positions and directions between beam and patient coordinate systems.

### Voxel Dilation (`VoxelDilation.hpp`)

3D morphological dilation with 26-connectivity for margin expansion.

```cpp
std::vector<size_t> dilateVoxels(
    const std::vector<size_t>& targetVoxelIndices,     // 0-based linear indices, column-major
    const std::set<size_t>& allVoxelIndices,           // 0-based, patient surface
    const std::array<size_t, 3>& dimensions,           // {ny, nx, nz}
    const std::array<double, 3>& spacing,              // {dy, dx, dz} mm
    const std::array<double, 3>& margin);              // {mx, my, mz} mm
```

**Algorithm:**
1. Compute dilation steps per axis: `steps_i = round(margin_i / spacing_i)`; the number of
   rounds is `max(steps_i)` (a non-positive count returns the target unchanged)
2. Load the patient surface into a flat `uint8_t` occupancy grid over the linear index
   space, sized `max(ny*nx*nz, largest input index + 1)`, so membership is O(1)
3. Round 1 expands the whole target set; later rounds expand only the voxels claimed by
   the previous round (frontier-diff). The per-round neighbourhood only shrinks, so this
   yields the same set as re-expanding everything while doing O(new) work per round
4. Each round uses the 26-connected neighbourhood restricted to the axes whose step count
   still covers that round; voxels on the grid border are skipped so nothing wraps off-grid
5. Only neighbours inside the patient surface are claimed. Claims are an atomic
   test-and-clear of the occupancy byte, so each voxel is claimed once and the result is
   independent of thread scheduling
6. The output is sorted and de-duplicated, matching the earlier `std::set`-based contract

Indices are not validated against `dimensions`. An out-of-range target index (>= `ny*nx*nz`)
is kept in the result but never expanded from, because its subscripts can pass the border
test and its neighbours would then fall outside the grid. The previous `std::set` version
expanded such indices too and invented extra voxels from their modulo-neighbours; that was
an artefact of unvalidated input and is deliberately not reproduced. Out-of-range entries in
`allVoxelIndices` are inert in both versions.

The frontier scan is OpenMP-parallel (thread-local buffers, sequential merge) and falls
back to the same sequential loop when OpenMP is unavailable. The grid costs one byte per
voxel of the index space (51 MB for a 512x512x198 CT) in place of the red-black tree the
previous version kept for the patient surface.

**Cost of the rewrite** (TITAN RTX host, 8 cores, Release build, output voxel set
byte-identical before and after in every case) — *attributed, not reproducible in-repo*. Neither
column can be re-derived from the tree: the "before" implementation no longer exists, and nothing in
`src/` or `apps/` times the `dilateVoxels` call or the plan-prep run, so there is no command that
prints the "after" figures either. What *is* reproducible in-repo is the output-set identity itself —
`SlabPhantom`/`test_dilation_ops` pin the dilated voxel set, and running the CLI on Burdenko-001
reproduces the result-voxel counts quoted in the table. Treat the seconds as history, not as a
regression target.

| What was timed | Before | After | Speedup |
|---|---|---|---|
| `dilateVoxels` alone, Burdenko-001 production call (512x512x198, 6.0 M surface voxels, 1.83 M target voxels, 3 mm margin -> 4 rounds, 2,236,937 result voxels) | 23.9-24.7 s | 0.39-0.40 s | ~61x |
| same call at 5 mm margin (7 rounds, 2,600,032 result voxels) | 47.1-48.8 s | 0.47-0.49 s | ~100x |
| `optirad_cli interactive` -> `load` + `plan --from-rtplan`, whole run | 29.8 s | 4.7-4.8 s | ~6.2x |

The first two rows time only the `dilateVoxels` call, replayed three times in one process
with the real DICOM loaded. The "before" figure is the first replay, which is what the
workflow actually performs; the third replay of the old version drops to ~14.7 s once the
allocator has cached the freed tree nodes, so do not use a repeated-call benchmark to
reproduce it. The last row is the whole plan-prep run, so it also contains DICOM import,
rasterisation and the target-coordinate conversion, and is the number to compare against
when regression-testing end to end.

**Use case:** Expanding target volume for ray generation in `PhotonIMRTStfGenerator`.

## Related Documentation

- [Core Module](core.md) — Uses Grid/ Volume for PatientData, beams use MathUtils for BEV↔LPS
- [Dose Module](dose.md) — SiddonRayTracer operates on the Grid/Volume
- [Steering Module](steering.md) — VoxelDilation used for target margin expansion
