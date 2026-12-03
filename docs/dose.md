# Dose Calculation Module (`optirad_dose`)

The dose module provides the dose calculation engine, sparse dose influence matrix, ray tracing algorithms, plan analysis, dose storage, multi-dose management, and supporting mathematical tools.

**Library:** `optirad_dose`  
**Dependencies:** `optirad_core`, `optirad_geometry`  
**Optional:** OpenMP (parallel dose calculation)

## Files

| File | Description |
|------|-------------|
| `IDoseEngine.hpp` | Abstract dose engine interface |
| `DoseEngineFactory.hpp/cpp` | Factory for creating engines |
| `engines/PencilBeamEngine.hpp/cpp` | Bortfeld SVD pencil beam engine |
| `DoseInfluenceMatrix.hpp/cpp` | Sparse Dij matrix (COO → CSR) |
| `FluenceDoseModel.hpp/cpp` | Matrix-free pencil beam model (per-beam voxel geometry, FFT dose) |
| `FluenceDoseOperator.hpp/cpp` | `IDoseOperator` adapter over a `FluenceDoseModel` |
| `IDoseOperator.hpp` | Linear weight→dose map interface (Dij or matrix-free) |
| `DoseMatrix.hpp/cpp` | 3D dose result grid |
| `DoseManager.hpp` | Multi-dose selection, comparison, and stats cache |
| `DijSerializer.hpp/cpp` | Binary serialization + caching |
| `SiddonRayTracer.hpp/cpp` | Siddon 1985 ray-voxel tracing |
| `CudaRayTracer.hpp/cu` | GPU Siddon radiological-depth trace (persistent per-thread buffers) |
| `SSDCalculator.hpp/cpp` | Source-to-surface distance |
| `RadDepthCalculator.hpp/cpp` | Radiological depth calculation |
| `PlanAnalysis.hpp/cpp` | DVH, statistics, quality indices |
| `DoseCalcOptions.hpp` | Dose calculation parameters |
| `FFT2D.hpp` | 2D FFT convolution (header-only) |
| `GridInterpolant2D.hpp` | 2D bilinear interpolation (header-only) |

## Interfaces

### IDoseEngine

Abstract interface for dose calculation engines.

```cpp
using DoseCalcProgressCallback = std::function<void(int, int, const std::string&)>;
// (currentBeam, totalBeams, message)

class IDoseEngine {
    virtual std::string getName() const = 0;

    virtual DoseInfluenceMatrix calculateDij(
        const Plan& plan, const Stf& stf,
        const PatientData& patientData, const Grid& doseGrid) = 0;

    virtual DoseMatrix calculateDose(
        const DoseInfluenceMatrix& dij,
        const std::vector<double>& weights,
        const Grid& grid) = 0;

    void setProgressCallback(DoseCalcProgressCallback cb);
    void setCancelFlag(std::atomic<bool>* flag);
    void setOptions(const DoseCalcOptions& opts);
};
```

### DoseCalcOptions

```cpp
struct DoseCalcOptions {
    double absoluteThreshold = 1e-6;    // Minimum absolute dose to store (Gy)
    double relativeThreshold = 1e-4;   // Minimum relative dose fraction per bixel
    bool excludeExternal = true;        // no Dij rows for body-only voxels (coarse lattice kept)
    int externalSampleStep = 3;         // keep every n-th body voxel per axis
    int numThreads = 0;                 // 0 = use all available threads
};
```

## Dose Engine

### PencilBeamEngine

Implements the Bortfeld (1993) SVD pencil beam algorithm with FFT-convolved lateral kernels.

**Inherits:** `IDoseEngine`

```cpp
class PencilBeamEngine : public IDoseEngine {
    std::string getName() const override;   // "PencilBeam"

    DoseInfluenceMatrix calculateDij(
        const Plan& plan, const Stf& stf,
        const PatientData& patientData, const Grid& doseGrid) override;

    DoseMatrix calculateDose(
        const DoseInfluenceMatrix& dij,
        const std::vector<double>& weights,
        const Grid& grid) override;
};
```

#### Algorithm Overview

The pencil beam algorithm decomposes dose into depth and lateral components:

$$D(x, y, z) = \sum_{i=1}^{3} w_i \cdot D_{\text{depth},i}(z) \cdot K_{\text{lateral},i}(x, y, z)$$

Where the three kernel components are:
1. **Primary** ($\beta_1$) — Direct photon interactions
2. **First scatter** ($\beta_2$) — Single-scattered photons
3. **Second scatter** ($\beta_3$) — Multiple-scattered photons

**Steps per beam:**

1. **Ray tracing** — Use `SiddonRayTracer` to find voxel intersections along each ray
2. **SSD computation** — Use `SSDCalculator` for source-to-surface distance per ray
3. **Radiological depth** — Use `RadDepthCalculator` to compute water-equivalent depths through electron density
4. **Depth dose** — Apply Bortfeld analytical depth-dose model with SVD decomposition
5. **Lateral convolution** — Convolve fluence with lateral spread kernels using `FFT2D`
6. **Assembly** — Populate `DoseInfluenceMatrix` with (voxel, bixel, dose) triplets

#### Machine Parameters Used

| Parameter | Source | Description |
|-----------|--------|-------------|
| `betas[3]` | `MachineData` | Lateral kernel widths (σ) |
| `m` | `MachineData` | Scatter-to-primary ratio |
| `primaryFluence` | `MachineData` | Off-axis fluence profile |
| `kernel[].kernelN` | `MachineData` | Depth-dependent kernel profiles |
| `penumbraFWHMatIso` | `MachineData` | Penumbra full width at half max |
| `SAD`, `SCD` | `MachineMeta` | Source distances |

### DoseEngineFactory

```cpp
class DoseEngineFactory {
    static std::unique_ptr<IDoseEngine> create(const std::string& engineName);
};
```

Currently supports: `"PencilBeam"`.

## Matrix-free fluence dose

`PencilBeamEngine::buildFluenceModel()` returns a `FluenceDoseModel`: per-beam voxel geometry
(radiological depth and lateral isocenter-plane offsets) with no stored Dij. `FluenceDoseOperator`
adapts it to `IDoseOperator`, so the optimizers, sequencers and DAO use it exactly like a matrix.
Bixel weights are rasterized into fluence images and the dose is the FFT convolution — nothing
proportional to the number of Dij entries is stored. On CUDA the records and the convolution are
device-resident (`FluenceDoseModel: CUDA enabled, … geometry resident`); if the model exceeds the
residency budget it falls back to per-beam streaming, which is far slower.

**CUDA is a hard runtime requirement for dose calculation.** There is no CPU compute fallback:
`FluenceDoseModel::enableCuda()` throws (with the needed/free/budget memory figures) when the
device or the `--gpu-memory-mb` budget cannot hold the model, and `FluenceDoseOperator` refuses to
construct over a model without its CUDA backend. `--backend cpu` is accepted by the CLI parser and
errors politely; the GUI offers only Auto/CUDA. A build without `OPTIRAD_ENABLE_CUDA=ON` still
compiles (CI, GPU-less dev boxes) but dose calculation throws at runtime. The CPU rasterize/gather/
FFT paths stay compiled as the reference implementation for the CPU-vs-CUDA comparison tests, which
opt in explicitly twice: `FluenceModelOptions::allowCpuModelForTests` to build the host-only model
and `FluenceDoseOperator::RequireCuda::No` to wrap it in an operator; production callers never pass
either. The legacy stored-Dij path still records `CPU` as its compute backend; `computeDomainCovered-
FinalDose()` maps it to Auto (the final-dose model is matrix-free and CUDA-required regardless of
which engine produced the Dij) — removed with the Dij engine (M4).
`calculateDoseDirect()` is CUDA-only as well (it forces GPU radiological-depth tracing internally
and restores the caller's options afterwards).

The voxel records themselves are built on the host: per-beam preparation (BEV geometry,
radiological-depth trace via `CudaRayTracer`, record math) is embarrassingly parallel and runs
under `#pragma omp parallel for schedule(dynamic, 1)` (honoring `DoseCalcOptions::numThreads`);
a serial assembly phase then adds the kernel tables in first-seen beam order and calls `addBeam`
beam-major, so the record arrays are bitwise identical to a serial build regardless of thread
count. `FluenceDoseModel::recordHash()` (FNV-1a over kernel slots and record bytes, in beam order)
fingerprints this and is asserted stable across calls and thread counts in
`test_fluence_dose_model` (`RecordBuildDeterminism`). Records are uploaded to the device once, at
`enableCuda()`; the build phase stays on the host.

`CudaRayTracer::depths()` is thread-safe and allocation-free in steady state: each calling thread
gets a private slot (created lazily under a mutex that is never held across a kernel launch) with
grow-only device buffers for the targets and depths, pinned host staging for the async copies, and
its own non-blocking stream. The former per-call `cudaMalloc`/`cudaFree` serialised the concurrent
per-beam traces because `cudaFree` synchronises the whole device, and the legacy default stream
would still have serialised them; the slot design removes both. Capacities double from 1024 entries
and never shrink, so the footprint is bounded by (number of build threads) x (largest beam);
`capacityBytes()` reports the total. The trace kernel and its output are unchanged — concurrent and
sequential calls are bitwise identical (`CudaRayTracerTest.ConcurrentDepthCallsAreBitwiseIdenticalToSequential`).

`FluenceModelOptions::coverFullDomain` selects the voxel set:

- **false (default, optimize loop):** the structures plus a coarse lattice of body voxels
  (`externalSampleStep`), matching `calculateDij()`. The model reports `hasAllRows() == false`;
  the normal tissue objective still reads `isRowComputed()` and sees the same voxels.
- **true (final dose):** every voxel of the external body — the exact domain `calculateDoseDirect()`
  deposits into — so `hasAllRows() == true`. The pipelines use such a model to produce the plan's
  final dose as a single device-side gather instead of a full ray re-trace of the dose cube. The
  optimize-loop model is never domain-covered, so optimization results are unchanged.

The final-dose gather replaces the former `calculateDoseDirect()` re-trace at the three workflow
call sites (`OptimizationPipeline`, `LeafSequencingPipeline`, `ArcPipeline::computeDeliveredDose`),
all routed through `computeDomainCoveredFinalDose()` in `core/workflow/FinalDose.cpp` with the
fluence pixel size, backend and GPU budget of the workflow options. It is the same engine math;
the residual against a direct calculation is the fluence pixel discretisation, validated in
`test_fluence_dose_model` (`GatherFinalDoseMatchesDirectOnJohnDoe`, guarded on the JOHN_DOE data):
the test asserts a 100 % pass rate at 3 %/2 mm global gamma on a 4-field patient plan, with the
maximum deviation of the order of 2 % of peak dose (machine-dependent).

### Deterministic CUDA accumulation (CSR)

The CUDA forward and adjoint passes are bitwise reproducible run to run: the same model and the
same fluence produce identical dose, gradient and objective bits on every evaluation. (The GPU path
is thread-count independent by construction, so the objective is identical at every
`OMP_NUM_THREADS` — verified, not enforced.) The former `atomicAdd` accumulation had no ordering
guarantee, so the objective jittered in the last digits every run (and, over a long DAO run, enough
to change the accepted-step history and the final objective in its 4th digit). The summation order
is now fixed by construction:

- **Gather (forward):** at upload each beam's records are stored in voxel order by a stable host
  counting sort (ties keep the build order), so each voxel's records form one contiguous group.
  `gatherDose` launches one thread per record; the first thread of each group sums the group in
  stored order and writes the voxel once. No offsets array is stored — the group boundaries are
  implicit in the sorted records — so the CSR costs no extra device memory, only a few ms of host
  sort per model (logged at upload).
- **Scatter (adjoint):** in the constructor, per beam, `buildScatterCsr` expands the (voxel-ordered)
  records into their four bilinear corner contributions and groups them by fluence pixel with a
  counting sort (`rowOffsets[pixels+1]` + `rowIndices[4 * count]`, ~16 B per record). It is built
  eagerly — not lazily at first gradient use — so an allocation failure lands inside
  `enableCuda()`, where it throws with the memory numbers instead of aborting an optimization
  mid-run; the
  cost (a few hundred ms on a 36-beam arc stage) is logged and gated on actual free device memory.
  `scatterGradient` reduces one pixel per warp: lanes take the row's entries in a fixed
  strided order and a fixed 5-step shuffle butterfly folds the three component partials, writing
  each pixel of all three planes in one launch (the atomic version launched one kernel per
  component). Pixels with no records take a fast path that just writes zeros.
- **Objectives:** the objective value is reduced with per-block partials into a scratch array and
  summed by a single fixed-order block (`reduceValue`) instead of `atomicAdd`. The voxel-gradient
  `atomicAdd`s are already deterministic — each objective's voxel indices are uniqueness-checked at
  layout setup, so distinct threads touch distinct slots.

This changes consumption only: the records, `recordHash()`, the kernel math and `--fmad=false` are
untouched. Where the old order summed the same terms, results are bitwise identical (measured: the
JOHN_DOE 4-field dose dump matched to the bit); where the transpose re-groups terms, the difference
is last-bit only (~1e-13 relative on the fluence-image adjoint). Measured on the TITAN RTX: the
4-field IMRT optimize loop is at parity; the deterministic transpose costs ~5 % on the IMRT adjoint
phase and ~6 % on a 36-beam arc stage's adjoint phase (gather cost unchanged), which shows up as
~+8-10 % on a full DAO run — the price of reproducibility on the primary GPU path.
`test_fluence_dose_model` (`CudaFluenceTest.RepeatedEvaluationIsBitwiseIdentical`) asserts repeated
`computeDose`/`computeGradient` calls return identical bits.

## Dose Influence Matrix

### DoseInfluenceMatrix

Sparse matrix mapping bixel weights to voxel doses: $\vec{d} = D_{ij} \cdot \vec{w}$

Uses a two-phase construction pattern:

```cpp
class DoseInfluenceMatrix {
    DoseInfluenceMatrix(size_t numVoxels, size_t numBixels);

    // Phase 1: COO construction
    void setValue(size_t voxel, size_t bixel, double value);
    void reserveNonZeros(size_t nnz);
    void appendBatch(const std::vector<uint32_t>& rows,
                     const std::vector<uint32_t>& cols,
                     const std::vector<float>& vals);
    void endBlock();                   // close pending COO into one CSR block (one per beam)

    // Phase transition
    void finalize();                   // closes any pending block, makes read-only
    bool isFinalized() const;

    // Phase 2: CSR access
    double getValue(size_t voxel, size_t bixel) const;
    double operator()(size_t voxel, size_t bixel) const;

    // Key operations
    std::vector<double> computeDose(const std::vector<double>& weights) const;
    void accumulateTransposeProduct(const std::vector<double>& voxelGrad,
                                    std::vector<double>& grad) const;

    // Dimensions
    size_t getNumVoxels() const;
    size_t getNumBixels() const;
    size_t getNumNonZeros() const;

    // Block access (for serialization)
    const std::vector<Block>& getBlocks() const;   // Block = {rowPtrs, colIndices (uint32), values (float)}
    void addBlock(Block block);
    void loadCSR(std::vector<size_t> rowPtrs,
                 std::vector<size_t> colIndices,
                 std::vector<double>  values);
};
```

#### COO → CSR Storage

**COO (Coordinate) format** — Used during construction:
- Triplets `(row, col, value)` appended in arbitrary order
- Thread-safe batch append via `appendBatch()`

**CSR (Compressed Sparse Row) blocks** — Used for computation:
- The engine closes one block per beam (`endBlock()`), so only one beam's COO entries are in memory at a time
- `rowPtrs[i]` = start of row `i` in `colIndices`/`values`; columns are global bixel indices
- 8 bytes per non-zero (uint32 column + float value); sums are accumulated in double
- `computeDose()` and the transpose product loop over the blocks

#### Key Operations

**Forward:** Compute dose from weights (used in optimization loop):
```cpp
std::vector<double> dose = dij.computeDose(weights);
// dose[v] = Σ_b dij(v,b) × weights[b]
```

**Transpose:** Compute gradient w.r.t. weights (used for L-BFGS-B):
```cpp
dij.accumulateTransposeProduct(voxelGradient, weightGradient);
// weightGradient[b] += Σ_v dij(v,b) × voxelGradient[v]
```

### DijSerializer

Binary serialization with deterministic caching.

```cpp
class DijSerializer {
    static bool save(const DoseInfluenceMatrix& dij, const std::string& filePath);
    static DoseInfluenceMatrix load(const std::string& filePath);
    static bool exists(const std::string& filePath);

    static std::string buildCacheKey(const std::string& patientName,
                                      int numBeams, double bixelWidth, double doseResX);
    static std::string getCacheDir();
};
```

**Binary format (v3):**
- Magic: `"ODIJ"` (4 bytes)
- Version: `3` (uint32)
- Dimensions: numVoxels, numBixels, numBlocks (uint64 each)
- Per block: nnz (uint64), rowPtrs (uint32), colIndices (uint32), values (float)

**Cache key format:** `<PatientName>_<numBeams>beams_bw<bixelWidth>_res<resolution>mm_thr<relativeThreshold>_e<engineVersion>.dij`

Example: `DOE^JOHN_90beams_bw7.0_res2.5mm.dij`

### DoseMatrix

3D dose result on a grid.

```cpp
class DoseMatrix {
    void setGrid(const Grid& grid);
    void allocate();
    double& at(size_t i, size_t j, size_t k);
    double getMax() const;
    double getMean() const;
    double* data();
    size_t size() const;
};
```

### DoseManager

`DoseManager` tracks multiple dose maps in the GUI, including imported dose, optimization results, and deliverable dose after leaf sequencing.

```cpp
struct DoseEntry {
    int id = 0;
    std::string name;
    std::shared_ptr<DoseMatrix> dose;
    std::shared_ptr<Grid> grid;
};

class DoseManager {
public:
    int addDose(const std::string& name,
                std::shared_ptr<DoseMatrix> dose,
                std::shared_ptr<Grid> grid);
    void removeDose(int idx);
    const DoseEntry* getSelected() const;
    const DoseEntry* getCompare() const;
    void setSelected(int idx);
    void setCompare(int idx);
    int count() const;
    int version() const;
    const std::vector<DoseEntry>& getEntries() const;
    void clear();
    void renameDose(int idx, const std::string& newName);

    const std::vector<StructureDoseStats>& getOrComputeStats(
        int entryIdx,
        const PatientData& patient,
        double prescribedDose = 60.0);

    void invalidateStatsCache(int entryId);
    void clearStatsCache();
    int nextOptimizationNumber() const;
    void incrementOptimizationCount();
    int nextLeafSeqNumber() const;
    void incrementLeafSeqCount();
};
```

Key responsibilities:

- hold multiple named dose maps,
- manage current selection and optional comparison selection,
- cache per-dose `PlanAnalysis` statistics,
- expose a monotonically increasing `version()` so GUI panels know when to refresh,
- and provide stable IDs so optimization and sequencing caches can be linked to specific dose entries.

## Ray Tracing

### SiddonRayTracer

Implementation of the Siddon (1985) parametric ray-voxel intersection algorithm.

```cpp
struct RayTraceResult {
    std::vector<size_t> voxelIndices;
    std::vector<double> intersectionLengths;   // mm
    std::vector<double> densities;
    double totalDistance = 0.0;                 // mm
};

class SiddonRayTracer {
    static RayTraceResult trace(
        const Vec3& source, const Vec3& target,
        const Grid& grid, const double* densityData = nullptr);

    static std::vector<std::pair<size_t, double>> traceRadDepth(
        const Vec3& source, const Vec3& target,
        const Grid& grid, const double* densityData);
};
```

**Algorithm:**
1. Compute parametric intersections of the ray with all grid planes (X, Y, Z)
2. Merge intersection parameters into sorted sequence
3. For each segment between consecutive intersections, compute the voxel index and intersection length
4. Optionally accumulate radiological depth (length × density)

### SSDCalculator

Source-to-surface distance computation.

```cpp
class SSDCalculator {
    static double computeSSD(
        const Vec3& source, const Vec3& target,
        const Grid& grid, const double* densityData,
        double densityThreshold = 0.05);

    static std::vector<double> computeBeamSSDs(
        const Vec3& sourcePoint,
        const std::vector<Vec3>& rayTargets,
        const Grid& grid, const double* densityData,
        double densityThreshold = 0.05);
};
```

The SSD is the distance from the source to the first voxel where electron density exceeds the threshold (patient surface entry point).

### RadDepthCalculator

Radiological depth (water-equivalent path length) computation.

```cpp
class RadDepthCalculator {
    static std::unordered_map<size_t, double> computeRadDepths(
        const Vec3& sourcePoint, const Grid& grid,
        const double* densityData,
        const std::vector<size_t>& voxelIndices);

    static std::vector<std::pair<size_t, double>> computeRayRadDepths(
        const Vec3& sourcePoint, const Vec3& targetPoint,
        const Grid& grid, const double* densityData);
};
```

**Radiological depth** at a voxel is the integral of electron density along the ray from the surface to that voxel:

$$z_{\text{rad}} = \int_{\text{surface}}^{z} \rho_e(s) \, ds$$

## Plan Analysis

### PlanAnalysis

Per-structure dose statistics and DVH computation.

```cpp
struct StructureDoseStats {
    std::string name, type;
    size_t numVoxels;
    double minDose, maxDose, meanDose, stdDose;
    double d2, d5, d50, d95, d98;          // Dx% (Gy)
    double v20, v40, v50, v60;             // VxGy (%)
    double conformityIndex, homogeneityIndex;
    std::vector<double> sortedDoses;
};

struct DVHCurveData {
    std::string structureName;
    std::vector<float> doses;              // Gy
    std::vector<float> volumes;            // %
};

class PlanAnalysis {
    static std::vector<StructureDoseStats> computeStats(
        const DoseMatrix& dose, const PatientData& patient,
        const Grid& doseGrid, double prescribedDose = 60.0);

    static std::vector<DVHCurveData> computeDVHCurves(
        const std::vector<StructureDoseStats>& stats,
        double maxDose, int numBins = 200);

    static void print(const std::vector<StructureDoseStats>& stats,
                      std::ostream& os = std::cout);

    static double computeDx(const std::vector<double>& sortedDoses, double percentile);
    static double computeVx(const std::vector<double>& sortedDoses, double doseThreshold);
};
```

#### Quality Indices

| Metric | Definition | Description |
|--------|-----------|-------------|
| **Dx%** | Minimum dose to x% of the volume | D95 = dose received by 95% of the volume |
| **VxGy** | Percentage of volume receiving ≥ x Gy | V20 = % receiving ≥ 20 Gy |
| **CI** | $\frac{V_{\text{target receiving } \geq \text{Rx}}}{V_{\text{target}}}$ | Conformity Index (ideal = 1.0) |
| **HI** | $\frac{D_2 - D_{98}}{D_{50}}$ | Homogeneity Index (ideal = 0.0) |

## Mathematical Tools

### FFT2D

Cooley-Tukey 2D FFT for lateral kernel convolution.

```cpp
class FFT2D {
    using Complex = std::complex<double>;

    static void fft2(std::vector<Complex>& data, size_t rows, size_t cols, bool inverse = false);

    static std::vector<double> convolve2D(
        const std::vector<double>& a, size_t aRows, size_t aCols,
        const std::vector<double>& b, size_t bRows, size_t bCols);

    static std::vector<double> convolve2DSame(
        const std::vector<double>& a, size_t aRows, size_t aCols,
        const std::vector<double>& b, size_t bRows, size_t bCols);

    static size_t nextPow2(size_t n);
};
```

`convolve2DSame()` returns a result with the same dimensions as input `a` (centered crop of the full convolution).

### GridInterpolant2D

Bilinear interpolation on a regular 2D grid.

```cpp
class GridInterpolant2D {
    GridInterpolant2D(double xMin, double xMax, size_t nx,
                      double yMin, double yMax, size_t ny,
                      const std::vector<double>& data);

    double operator()(double x, double y) const;   // Returns 0 outside bounds

    std::vector<double> evaluate(const std::vector<double>& xs,
                                  const std::vector<double>& ys) const;
    bool isValid() const;
};
```

Used by the pencil beam engine for interpolating depth-dependent kernel values at arbitrary positions.

## Usage Example

```cpp
// Create engine
auto engine = DoseEngineFactory::create("PencilBeam");
engine->setOptions({.absoluteThreshold = 1e-6, .relativeThreshold = 1e-4});
engine->setProgressCallback([](int beam, int total, const std::string& msg) {
    std::cout << "Beam " << beam << "/" << total << ": " << msg << "\n";
});

// Calculate Dij
auto doseGrid = Grid::createDoseGrid(patientData->getGrid(), {2.5, 2.5, 2.5});
auto dij = engine->calculateDij(*plan, *stf, *patientData, doseGrid);

// Check cache
std::string cacheKey = DijSerializer::buildCacheKey("DOE^JOHN", 9, 7.0, 2.5);
DijSerializer::save(dij, cacheKey);

// Compute dose from optimized weights
auto doseMatrix = engine->calculateDose(dij, weights, doseGrid);

// Analyze
auto stats = PlanAnalysis::computeStats(doseMatrix, *patientData, doseGrid, 60.0);
PlanAnalysis::print(stats);
auto dvhCurves = PlanAnalysis::computeDVHCurves(stats, doseMatrix.getMax());
```

## Related Documentation

- [Architecture](architecture.md) — Pipeline overview and module dependencies
- [Optimization Module](optimization.md) — Uses Dij for fluence optimization
- [Geometry Module](geometry.md) — Grid and Volume used for dose calculation
