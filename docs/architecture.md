# OptiRad — Architecture Overview

This document describes the global architecture of OptiRad, a modular C++17 radiotherapy treatment planning system (TPS).

## System Overview

OptiRad provides a complete treatment planning pipeline: DICOM import, structure management, dose calculation, fluence optimization, leaf sequencing, and plan analysis. The source tree is organized into 11 primary modules plus a shared workflow orchestration library, consumed by CLI and GUI front-ends.

## Module Dependency Graph

```
optirad_utils           ← leaf library, no dependencies
    ↑
optirad_geometry        ← Grid, Volume, Structure, coordinate math
    ↑
├── optirad_segmentation ← BODY contour generation from CT
│
optirad_core            ← Patient, Plan, Beam, Machine, Stf, Aperture, FluenceMap
    ↑
├── optirad_io          ← DICOM import/export, machine loading
├── optirad_phsp        ← IAEA phase-space beam sources
├── optirad_steering    ← STF generation (header-only INTERFACE library)
└── optirad_dose        ← Dose engines, matrix-free fluence model, ray tracing, plan analysis, dose manager
    ↑
    ├── optirad_optimization ← L-BFGS-B optimizer, objectives, constraints
    └── optirad_sequencing   ← Leaf sequencing and deliverable dose

optirad_workflow        ← Shared plan / dose / optimize / sequence pipelines
    ↑
optirad_validation      ← Validation harnesses: gamma, decision metrics, water/slab phantoms,
                          phase-space reference scorer (links optirad_phsp PUBLICLY: its public
                          header names PhaseSpaceBeamSource)
    ↑
optirad_gui             ← GUI application
```

Each module is built as a separate CMake library (`add_library`), except `optirad_steering` which is an INTERFACE (header-only) library. In addition, `optirad_workflow` provides shared orchestration logic reused by the front-ends.

## Treatment Planning Pipeline

The end-to-end treatment planning workflow follows a linear pipeline:

```
 ┌─────────────┐    ┌─────────────┐    ┌─────────────┐    ┌─────────────┐    ┌──────────┐    ┌────────────┐    ┌─────────┐
 │ Load DICOM  │───▶│ Create Plan │───▶│ Generate STF│───▶│ Build       │───▶│ Optimize │───▶│ Sequence   │───▶│ Analyze │
 │ (io)        │    │ (core)      │    │ (steering)  │    │ dose model  │    │ (optim.) │    │ Leaves     │    │ (dose)  │
 └─────────────┘    └─────────────┘    └─────────────┘    └─────────────┘    └──────────┘    └────────────┘    └─────────┘
     │                  │                  │                   │                 │                  │                │
 PatientData         Plan +             Stf / PSF           FluenceDoseModel  Optimized        Apertures +      PlanAnalysis
 (CT, ED,            Machine            beams               + Operator        weights          deliverable      (DVH, Dx%,
 structures,                                                                   (matrix-free)    dose             CI, HI)
 optional BODY)
```

**Step details:**

1. **Load DICOM** — `DicomImporter::importAll()` reads CT series, RT-STRUCT, RT-Plan, RT-Dose. HU values are converted to electron density, and `BodyContourGenerator` can create a BODY structure when no external contour is present.
2. **Create Plan** — `PlanBuilder` configures `Plan` with machine, gantry angles, bixel width, fractions, and isocenter.
3. **Generate STF / Build PSF** — `PhotonIMRTStfGenerator::generateStf()` creates beams with target-aware ray positions for generic machines, while `PhaseSpaceBuilder` creates one `PhaseSpaceBeamSource` per beam for phase-space machines.
4. **Build dose model** — `DoseCalculationPipeline` creates the dose grid and calls `PencilBeamEngine::buildFluenceModel()`, wrapping the result in a `FluenceDoseOperator`. The dose is matrix-free: nothing proportional to a dose-influence matrix is stored, and CUDA is a hard requirement.
5. **Optimize** — `OptimizationPipeline` builds objectives, runs `LBFGSOptimizer`, computes forward dose, and stores statistics.
6. **Sequence Leaves** — `LeafSequencingPipeline` converts optimized weights into `FluenceMap`s, sequences apertures, and recomputes deliverable dose.
7. **Analyze** — `PlanAnalysis::computeStats()` and `computeDVHCurves()` generate per-structure statistics and DVH data for both optimized and deliverable dose maps.

## Design Patterns

### Strategy Pattern (Abstract Interfaces)

All major computation components are defined via abstract interfaces, enabling extension without modification:

| Interface | Purpose | Implementations |
|-----------|---------|-----------------|
| `IDoseEngine` | Dose calculation (direct dose + matrix-free model build) | `PencilBeamEngine`; plus `PhaseSpaceReferenceEngine` in `optirad_validation`, a scorer that is not an optimizer backend and is not in the factory |
| `IDoseOperator` | Matrix-free weight→dose map used by optimizers/sequencers | `FluenceDoseOperator` |
| `IOptimizer` | Fluence optimization | `LBFGSOptimizer` |
| `IDataImporter` | Data import | `DicomImporter` |
| `IDataExporter` | Data export | `DicomExporter` |
| `IStfGenerator` | STF generation | `PhotonIMRTStfGenerator` |
| `IPanel` | GUI panel | 10 panel implementations |
| `IView` | GUI view | `SliceView`, `View3D`, `DVHView`, `BevView` |

### Factory Pattern

Optimizer creation is abstracted via a factory; dose engines are constructed directly by the
pipelines (`PencilBeamEngine engine;`), and `DoseEngineFactory` provides the same by-name
construction for callers that need it (currently the dose tests):

```cpp
auto engine    = DoseEngineFactory::create("PencilBeam");
auto optimizer = OptimizerFactory::create("LBFGS");
```

### Template Method

`ObjectiveFunction` defines the abstract `compute()` and `gradient()` methods, with shared logic for weight, structure binding, and voxel index mapping. Four concrete implementations specialize the computation.

### Matrix-Free Dose Operator (FluenceDoseModel / FluenceDoseOperator)

The stored dose-influence matrix (Dij) engine was removed; the matrix-free pencil beam path is the only
dose representation:
1. **Build phase:** `PencilBeamEngine::buildFluenceModel()` traces radiological depths on the GPU and stores
   per-beam voxel geometry only (about 24 B per voxel and beam).
2. **Evaluation:** bixel weights are rasterized into fluence images and convolved with the lateral kernels via
   FFT (`FluenceDoseOperator::computeDose`); the adjoint gathers the gradient back to bixels.
3. **CUDA is required:** the operator refuses a model without its CUDA backend; the CPU rasterize/gather/FFT
   paths stay compiled only as the test reference (explicit test opt-in).
4. **Device scheduling is process-wide startup state:** both `main()` entry points (`apps/optirad_cli`,
   `apps/optirad_gui`) call `configureCudaDeviceScheduling()` before any CUDA work, and the three CUDA
   funnels of the dose path (`PencilBeamEngine::buildFluenceModel`, `PencilBeamEngine::calculateDoseDirect`,
   `FluenceDoseModel::enableCuda`) call it again as a one-shot safety net, so the per-beam stream syncs of
   the GPU tracer block instead of spinning no matter which entry point started the run;
   see [Dose module](dose.md#blocking-sync-device-scheduling).

### Pipeline Pattern

Both CLI and GUI orchestrate the planning workflow as a sequential pipeline, with each step producing output consumed by the next. The shared `optirad_workflow` library centralizes that business logic so the front-ends do not need to duplicate plan-building, dose calculation, optimization, phase-space loading, or sequencing behavior.

### Shared State

- **Workflow layer:** `WorkflowState` holds the shared planning data (`PatientData`, `Plan`, `Stf`, matrix-free dose operator, optimized weights, deliverable dose, `DoseManager`).
- **GUI:** `GuiAppState` extends that model with async task state, dose-selection caches, and view-refresh bookkeeping.

### PIMPL (Pointer to Implementation)

`View3D` uses the PIMPL idiom to hide OpenGL implementation details from the header.

## Build System

### CMake Configuration

- **Standard:** C++17 (`CMAKE_CXX_STANDARD 17`)
- **Minimum CMake:** 3.15
- **Compile commands:** Always exported (`CMAKE_EXPORT_COMPILE_COMMANDS ON`)

### Build Options

| Option | Default | Description |
|--------|---------|-------------|
| `OPTIRAD_BUILD_TESTS` | `ON` | Build GoogleTest unit tests |
| `OPTIRAD_BUILD_GUI` | `ON` | Build GUI application |
| `OPTIRAD_ENABLE_CUDA` | `OFF` | CUDA dose backend. **CUDA is a hard runtime requirement for dose calculation**: a build without it compiles (CI, GPU-less dev boxes) but every dose entry point throws at runtime with a clear message. There is no CPU compute fallback. Non-CUDA builds are compile-only for CI; the test suite requires CUDA at runtime. |

### Conditional Compilation

| Define | Source | Description |
|--------|--------|-------------|
| `OPTIRAD_HAS_DCMTK` | `find_package(DCMTK QUIET)` | DICOM support available |
| `OPTIRAD_HAS_TBB` | `find_package(TBB QUIET)` | Parallel RT-STRUCT parsing |
| `OPTIRAD_HAS_CUDA` | `OPTIRAD_ENABLE_CUDA=ON` | CUDA dose backend compiled in; required to run dose calculation |
| `OPTIRAD_DATA_DIR` | CMake cache variable | Path to `data/` directory |

### External Dependencies

| Dependency | Method | Required |
|------------|--------|----------|
| nlohmann/json v3.11.3 | `FetchContent` | Always |
| Dear ImGui | Vendored (`external/imgui/`) | GUI only |
| GoogleTest | `find_package` | Tests only |
| DCMTK | `find_package` (optional) | No |
| TBB | `find_package` (optional) | No |
| OpenMP | `find_package` (optional) | No |
| GLFW, GLEW, OpenGL, glm | `find_package` | GUI only |

## Threading Model

OptiRad uses three parallelism strategies:

1. **OpenMP** — Used in compute-heavy loops across most modules:
   - Dose calculation (per-beam, per-ray parallel iteration)
   - STF generation (parallel beam construction)
   - Voxel dilation (parallel neighbor search)
   - Matrix-free fluence model preparation (per-beam record build)

2. **TBB** — Used for task-parallel RT-STRUCT parsing (when available):
   - `RTStructParser` parallelizes structure extraction across ROIs
    - `BodyContourGenerator` can parallelize per-slice BODY contour generation

3. **`std::thread`** — Used in the GUI for async long-running tasks:
    - Dose calculation, optimization, STF generation, and leaf sequencing run in background threads
   - Progress is communicated via `GuiAppState::taskProgress` and `taskStatus`
   - Cancellation via `std::atomic<bool> cancelFlag`

## Data Flow

### Central Data Container: `PatientData`

```
PatientData
├── Patient              → Demographics (name, ID)
├── Volume<int16_t>      → CT volume (Hounsfield Units)
├── Volume<double>        → Electron density (derived from CT)
└── StructureSet         → Collection of Structure objects
    └── Structure        → Name, type, color, contours, rasterized voxel indices
```

`PatientData` is created by `DicomImporter` and shared (via `std::shared_ptr`) across all pipeline stages.

### Dose Operator: `IDoseOperator` (matrix-free)

The linear map from bixel weights to voxel doses, $d = A \cdot w$, is implemented by `FluenceDoseOperator`
over a `FluenceDoseModel` — no matrix proportional to voxels × bixels is ever stored.

- **Dimensions:** `numVoxels × numBixels` (typically millions × thousands)
- **Storage:** per-beam voxel geometry (about 24 B per voxel and beam) plus fluence-image FFT spectra
- **Key operations:**
  - `computeDose(weights)` → dose vector (rasterize + FFT convolution, on GPU)
  - `accumulateTransposeProduct(gradient, output)` → transpose for optimization gradient

### Optimization Loop

```
                    ┌─────────────────────┐
                    │   Initial weights    │
                    │   w = [1, 1, ..., 1] │
                    └─────────┬───────────┘
                              │
                    ┌─────────▼───────────┐
                    │  dose = A · w        │
                    └─────────┬───────────┘
                              │
                    ┌─────────▼───────────┐
                    │  Compute objectives  │
                    │  f(dose), ∇f(dose)   │
                    └─────────┬───────────┘
                              │
                    ┌─────────▼───────────┐
                    │  Gradient w.r.t. w   │
                    │  ∇w = Aᵀ × ∇f       │
                    └─────────┬───────────┘
                              │
                    ┌─────────▼───────────┐
                    │  L-BFGS-B update     │
                    │  w ← w + α × d      │
                    │  (with bounds [0,∞)) │
                    └─────────┬───────────┘
                              │
                    ┌─────────▼───────────┐
                    │  Converged?          │──No──▶ Loop
                    └─────────┬───────────┘
                            Yes
                    ┌─────────▼───────────┐
                    │  OptimizationResult  │
                    └─────────────────────┘
```

## Module Documentation

For detailed documentation of each module, see:

- [Core Module](core.md) — Patient, Plan, Beam, Machine, Stf
- [Geometry Module](geometry.md) — Grid, Volume, Structure, coordinate systems
- [I/O Module](io.md) — DICOM import/export, machine loading
- [Dose Module](dose.md) — Dose engines, matrix-free dose operator, ray tracing, plan analysis,
  and the validation harnesses (`src/validation/`: gamma, DVH-delta / dose-error sensitivity,
  water and slab phantoms)
- [Optimization Module](optimization.md) — L-BFGS-B optimizer, objective functions, constraints
- [Phase-Space Module](phsp.md) — IAEA format, beam sources
- [Segmentation Module](segmentation.md) — Automatic BODY contour generation from CT
- [Sequencing Module](sequencing.md) — Leaf sequencing and deliverable dose recomputation
- [Steering Module](steering.md) — STF generation
- [GUI Module](gui.md) — Application, panels, views, 3D renderers
- [Utilities Module](utils.md) — Logger, Config, Timer, math, interpolation
- [Acknowledgments](acknowledgments.md) — Upstream references and matRad attribution
