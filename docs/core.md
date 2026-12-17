# Core Module (`optirad_core`)

The core module defines the central domain model for OptiRad: patient data, treatment plans, beams, machines, steering files, fluence containers, and workflow-facing sequencing types.

**Library:** `optirad_core`  
**Dependencies:** `optirad_utils`, `optirad_geometry`  
**Optional:** OpenMP (parallel STF generation)

## Files

| File | Description |
|------|-------------|
| `Patient.hpp/cpp` | Patient demographics |
| `PatientData.hpp/cpp` | Central data container |
| `Plan.hpp/cpp` | Treatment plan |
| `Beam.hpp/cpp` | Beam definition and ray generation |
| `Ray.hpp` | Single beamlet/ray |
| `Aperture.hpp` | Step-and-shoot aperture and sequencing result types |
| `FluenceMap.hpp` | 2D fluence map extracted from optimizer weights |
| `Machine.hpp/cpp` | Linear accelerator parameters |
| `HuToRedCurve.hpp/cpp` | CT-HU → relative-electron-density curve: the knots, their validation gate, and the shipped instance |
| `Stf.hpp/cpp` | Steering file (beam collection) |
| `workflow/*.hpp/cpp` | Shared orchestration pipelines (`optirad_workflow`) |

## Classes

### Patient

Simple value type holding patient demographics.

```cpp
class Patient {
    void setName(const std::string& name);
    void setID(const std::string& id);
    const std::string& getName() const;
    const std::string& getID() const;
};
```

### PatientData

Central container for all patient-related data. Analogous to matRad's `ct` + `cst` structure.

```cpp
class PatientData {
    // Patient info
    void setPatient(std::unique_ptr<Patient> patient);
    Patient* getPatient();

    // CT volume (HU values, int16_t). Replacing it drops the derived ED volume.
    void setCTVolume(std::unique_ptr<Volume<int16_t>> ct);
    Volume<int16_t>* getCTVolume();

    // Electron density volume (for dose calculation)
    Volume<double>* getEDVolume();

    // Structures (ROIs)
    void setStructureSet(std::unique_ptr<StructureSet> structures);
    StructureSet* getStructureSet();

    // Grid from CT
    const Grid& getGrid() const;

    // Validation
    bool hasValidCT() const;
    bool hasStructures() const;
    bool isValid() const;

    // HU → electron density conversion (piecewise linear HLUT). Allocates a fresh ED volume on the
    // CT grid and records the curve that produced it; the default argument is the shipped curve.
    void convertHUtoED(const HuToRedCurve& curve = HuToRedCurve::defaultCurve());

    // The curve behind getEDVolume(), and the dose-time hook: refills the volume in place when
    // `curve` differs from it, and does nothing when the two agree.
    const HuToRedCurve& electronDensityCurve() const;
    void applyElectronDensityCurve(const HuToRedCurve& curve) const;

    // The shipped curve, as a single-HU query. Delegates to HuToRedCurve::defaultCurve(), which
    // holds the arithmetic; convertHUtoED()'s lookup table is built from that too, and so is the
    // slab harness. There is one implementation of the knots.
    static double relativeElectronDensity(int hu);
};
```

**Ownership model:** `PatientData` owns `Patient`, CT `Volume`, ED `Volume`, and `StructureSet` via `std::unique_ptr`. It is shared across the pipeline via `std::shared_ptr<PatientData>`.

#### HU → Electron Density Conversion

The `convertHUtoED()` method applies a piecewise linear HLUT (Hounsfield Lookup Table),
evaluated through a precomputed per-HU lookup (branchless, OpenMP-parallel above 100k voxels).
The curve itself is the type `HuToRedCurve` — the single implementation, from which the lookup
table is filled; `PatientData::relativeElectronDensity(int hu)` is the shipped instance's single-HU
query and delegates to `HuToRedCurve::defaultCurve().eval`. Callers must go through one of those
rather than carry their own copy of the knots: a harness that duplicates the table predicts from the
same numbers the engine used, so a uniformly wrong curve would still pass every check against it.

**The curve is generic and uncalibrated.** It is a tissue-independent table, and there is no
calibration mechanism, no phantom or commissioning data in this repository, and no commissioned
response model here; the curve has **not been validated against any independent density truth** (no
measurement, no vendor HLUT, no CT-calibration phantom). Densities derived from it are the
codebase's current opinion of HU → RED, not a commissioned mapping, and must not be presented as
one. A machine file may replace it (`data.hu_to_red`, `docs/io.md`); a curve read from a file has
exactly this status and no better one — it does not become commissioned by having been written
down. Changing the low-HU end additionally moves the geometric patient surface discontinuously —
see *Requirements carried into the collapsed-cone work* in `docs/dose.md`. That coupling is the
reason a machine-supplied curve is not a cosmetic setting.

The patient's ED volume carries the curve that produced it
(`PatientData::electronDensityCurve()`). The dose engine aligns the volume with the machine's curve
before tracing rays and leaves it alone when the two already agree, so switching machines does not
silently dose on the previous machine's densities and does not re-convert when there is nothing to
re-convert.

The shipped curve, `HuToRedCurve::defaultCurve()`:

| HU Range | Electron Density | Tissue |
|----------|-----------------|--------|
| HU ≤ -1000 | ED = 0.001 (floor) | Air |
| -1000 < HU ≤ -700 | ED = 0.001 + (HU + 1000) × 0.299/300 | Near-air / lung ramp |
| -700 < HU ≤ 0 | ED = 1.0 + HU/1000 | Lung / fat / soft tissue |
| 0 < HU ≤ 100 | ED = 1.0 + 0.001 × HU | Soft tissue |
| 100 < HU ≤ 1000 | ED = 1.1 + (HU − 100) × 0.300/900 | Bone |
| HU > 1000 | ED = 1.400 (clamped) | Bone |

**The right-hand column is an algebraic description of the segments, not the arithmetic the code
performs.** `HuToRedCurve::defaultCurve()` (reached as `PatientData::relativeElectronDensity`) is the
normative source, and it evaluates every
segment in one shared form, `e0 + (e1 − e0) × (HU − h0) / (h1 − h0)`, over the knot pairs
(−1000, 0.001), (−700, 0.300), (0, 1.000), (100, 1.100), (1000, 1.400). The table's per-segment
simplifications (0.299/300, 1.1 + …) are algebraically equivalent but round differently: transcribing
them literally disagrees with the shipped curve at 621 of the 65,536 int16 HU values, at most 2 ULP
away (19 of them at 2 ULP, first disagreement at HU −699; HU 1000 is in the set — the table's form
gives `1.4000000000000001` where the curve returns `1.4`). Anything that must agree **bit-for-bit** —
a reference implementation in a test — must use the knot-interpolation form, not the column above.
`refRed` in `tests/validation/test_slab_phantom.cpp` is that form and is bit-identical across all
65,536 values. Regenerate the four counts with:

```python
import struct
K = ((-1000, .001), (-700, .300), (0, 1.), (100, 1.100), (1000, 1.400))
def engine(h):                                    # knot-interpolation form, as the code ships it
    for (h0, e0), (h1, e1) in zip(K, K[1:]):
        if h <= h1:
            return e0 if h <= h0 else (e1 if h >= h1 else e0 + (e1 - e0) * (h - h0) / (h1 - h0))
    return K[-1][1]
def doc(h):                                       # the closed forms printed in the table above
    return (.001 if h <= -1000 else .001 + (h + 1000) * .299 / 300 if h <= -700
            else 1 + h / 1e3 if h <= 0 else 1 + .001 * h if h <= 100
            else 1.1 + (h - 100) * .3 / 900 if h <= 1000 else 1.4)
def ulp(a, b):                                    # ULP distance, same sign assumed
    ia, ib = (struct.unpack('<q', struct.pack('<d', x))[0] for x in (a, b))
    return abs(ia - ib) if (a < 0) == (b < 0) else 10**9
d = [(h, ulp(engine(h), doc(h))) for h in range(-32768, 32768) if engine(h) != doc(h)]
print(len(d), max(u for _, u in d), sum(1 for _, u in d if u == 2), d[0][0])
print(engine(1000), repr(doc(1000)))          # the HU 1000 case
```

Notes:
- The floor at HU ≤ −1000 is 0.001 (physical RED of air ≈ 0.0012), never 0, so rays retain a
  finite — if negligible — attenuation. The −1000…−700 segment follows the physical density
  ramp (≈ 1 + HU/1000), so near-air voxels keep near-air density.
- The two interior knots are not free parameters. HU is defined from the linear attenuation
  relative to water, so mass density — and hence RED — is linear in HU for low-Z tissue, and
  −700 → 0.300 and 100 → 1.100 both sit on that ramp — as **knots**, not as evaluations of the
  formula: `1 + (-700)/1000` lands one ULP above the literal 0.300, while `1 + 100/1000` reproduces
  1.100 bit for bit. That one-ULP gap is why the curve walks its five knots rather than evaluating
  the ramp. The lung knot is
  independently corroborated by ICRU-46 lung RED ≈ 0.295 (*unverified here — not checked against a
  local copy of the report*). Only the two ends depart from the ramp: the air floor must be strictly
  positive, and the bone segment must terminate rather than extrapolate.
- The bone segment is capped at RED 1.400 at HU 1000 and clamped above it (cortical bone is
  RED ≈ 1.25–1.40 per Schneider, Pedroni & Lomax, *Phys. Med. Biol.* 41(1):111–124, 1996,
  ICRU-46 compositions). The previous open-ended 0.0005/HU slope reached 1.55 at HU 1000 and
  ≈ 17.4 at the int16 maximum — both unphysical.
- Water (HU 0) maps to exactly 1.000; the golden water-phantom PDD anchors depend on it.
- The mapping is monotone non-decreasing, continuous, strictly positive and clamped at both
  ends. Unit tests: `tests/core/test_hu_to_ed.cpp`, which pins all 65,536 int16 entries
  bit-exactly against an independent branch implementation — so only the five knot values can
  drift, never the arithmetic that evaluates them.
- The 1.400 cap is the nearest double to 1.4 (bits `3ff6666666666666`), so a comparison against the
  literal `1.400` is bit-exact and `EXPECT_DOUBLE_EQ` against it is safe. Printing that same double
  with `%.17g` shows `1.3999999999999999`, which is a rendering of it, not a different value — do not
  "correct" a comparison on the strength of that output.

The same test file additionally pins the whole table as one FNV-1a hash over its little-endian
doubles, `0x844c17b6f35ae0a4`. The bit-exactness test above compares against a reference held in the
test itself, so it cannot catch a knot value changed in the code *and* in that reference at once, nor
a change to the order the table is walked; a single constant can. Regenerate it with:

```python
import struct
K = ((-1000, .001), (-700, .300), (0, 1.), (100, 1.100), (1000, 1.400))
def engine(h):                                    # knot-interpolation form, as the code ships it
    for (h0, e0), (h1, e1) in zip(K, K[1:]):
        if h <= h1:
            return e0 if h <= h0 else (e1 if h >= h1 else e0 + (e1 - e0) * (h - h0) / (h1 - h0))
    return K[-1][1]
h = 14695981039346656037                          # FNV-1a 64-bit offset basis
for v in (engine(i - 32768) for i in range(65536)):
    for b in struct.pack('<d', v):
        h ^= b; h = (h * 1099511628211) & 0xFFFFFFFFFFFFFFFF
print(hex(h))
```

### Plan

Defines a treatment plan configuration.

```cpp
class Plan {
    void setName(const std::string& name);
    void setRadiationMode(const std::string& mode);   // "photons" (default)
    void setMachine(const Machine& machine);
    void setNumOfFractions(int n);                     // default: 30
    void setStfProperties(const StfProperties& stf);
    void setPatientData(std::shared_ptr<PatientData> data);

    void addBeam(const Beam& beam);
    const std::vector<Beam>& getBeams() const;
    size_t getNumBeams() const;

    // Compute isocenter from target structure center of mass
    std::array<double, 3> computeIsoCenter() const;

    void setDoseGridResolution(const std::array<double, 3>& res);  // default: {2.5, 2.5, 2.5} mm

    // Run-scoped target margin (see docs/steering.md "Run-Scoped Target Margin").
    // PlanBuilder dilates the target once per run and carries the world coordinates here so
    // every later STF generator in the run reuses them. Reuse is guarded by a METADATA
    // fingerprint of the inputs (grid geometry, per-structure (type, voxel count) list, CT
    // presence, bixel width): targetMarginMatches() refuses the margin if any of that
    // changed, and the caller falls back to a fresh dilation. Same-size mask edits are NOT
    // detected — see the PRECONDITION comment in Plan.hpp.
    struct TargetMarginFingerprint { /* dims, spacing, origin, orientation, per-structure
                                        (type, voxelCount) list, hasValidCT, bixelWidth */ };
    static TargetMarginFingerprint targetMarginFingerprintOf(const PatientData& data);
    void setTargetMarginCoords(std::optional<std::vector<Vec3>> coords,
                               TargetMarginFingerprint fingerprint);
    void setTargetMarginCoords(std::optional<std::vector<Vec3>> coords);  // no fingerprint:
        // reuse never matches; tests and hand-assembled plans only
    const std::optional<std::vector<Vec3>>& getTargetMarginCoords() const;
    bool targetMarginMatches(const PatientData& data) const;

    void printSummary() const;
};
```

### Beam

Represents a single treatment beam with angular geometry and a collection of rays/bixels.

```cpp
class Beam {
    // Angular parameters
    void setGantryAngle(double angle);          // degrees
    void setCouchAngle(double angle);           // degrees

    // Geometry
    void setIsocenter(const Vec3& iso);         // LPS coordinates (mm)
    void setBixelWidth(double width);           // mm (default: 7.0)
    void setSAD(double sad);                    // mm (default: 1000.0)
    void setSCD(double scd);                    // mm (default: 500.0)

    // Source points
    const Vec3& getSourcePointBev() const;      // Source in BEV coordinates
    const Vec3& getSourcePoint() const;         // Source in LPS coordinates
    void computeSourcePoints();                 // Compute from gantry/couch angles

    // Rays
    void addRay(const Ray& ray);
    const std::vector<Ray>& getRays() const;
    size_t getNumOfRays() const;
    size_t getTotalNumOfBixels() const;

    // Ray generation
    void generateRays(double bixelWidth, const std::array<double, 2>& fieldSize);
    void generateRaysFromTarget(const std::vector<Vec3>& targetWorldCoords,
                                double bixelWidth,
                                const Vec3& ctResolution);
    void computePhotonRayCorners();             // Compute beamlet corners at iso and SCD planes
    void setAllRayEnergies(double energy);
};
```

#### Beam Geometry

- **SAD** (Source-to-Axis Distance): Distance from radiation source to isocenter (typically 1000 mm)
- **SCD** (Source-to-Collimator Distance): Distance from source to collimator plane (typically 500 mm)
- **BEV** (Beam's Eye View): Coordinate system looking from source through isocenter
- **LPS** (Left-Posterior-Superior): DICOM patient coordinate system

The `computeSourcePoints()` method uses the gantry and couch rotation matrix (from `geometry/MathUtils.hpp`) to transform the source position from BEV to LPS coordinates.

### Ray

Single beamlet within a beam. Each ray defines a pencil beam direction.

```cpp
class Ray {
    // BEV coordinates
    void setRayPosBev(const Vec3& pos);
    void setTargetPointBev(const Vec3& target);

    // LPS (patient) coordinates
    void setRayPos(const Vec3& pos);
    void setTargetPoint(const Vec3& target);

    // Beamlet geometry (photon-specific)
    void setBeamletCornersAtIso(const std::array<Vec3, 4>& corners);
    void setRayCornersSCD(const std::array<Vec3, 4>& corners);

    // Energy
    void setEnergy(double energy);              // default: 6.0 MV
    double getEnergy() const;

    size_t getNumOfBixels() const;              // Always returns 1 for photons
};
```

### Aperture and Sequencing Types

The core module also defines the data structures shared between optimization, sequencing, and GUI BEV rendering.

```cpp
struct Aperture {
    std::vector<double> bankA;
    std::vector<double> bankB;
    double weight = 0.0;
    int segmentIndex = 0;
};

struct LeafSequenceResult {
    std::vector<Aperture> segments;
    size_t beamIndex = 0;
    double totalMU = 0.0;
    double fluenceFidelity = 0.0;
    std::vector<int> quantizedFluence;
    double calFac = 0.0;
    int numLevels = 0;
    std::vector<double> leafPairBoundariesZ;
    std::vector<double> leafPairFluence;
    int leafPairFluenceCols = 0;
    double originX = 0.0;
};

struct LeafSequencerOptions {
    int numLevels = 15;
    double minSegmentMU = 0.0;
    double leafPositionResolution = 0.5;
};
```

- `Aperture` stores one step-and-shoot segment as a pair of leaf-bank openings at isocenter plane plus MU weight.
- `LeafSequenceResult` stores the per-beam deliverable representation, fidelity metrics, and fluence data reused by the sequencing module and `BevView`.
- `LeafSequencerOptions` configures intensity quantization, minimum segment MU filtering, and leaf-position snapping.

### FluenceMap

`FluenceMap` is a lightweight 2D BEV grid extracted from the global optimizer weight vector for one beam.

```cpp
class FluenceMap {
public:
    static FluenceMap fromBeamWeights(const Beam& beam,
                                      const std::vector<double>& weights,
                                      size_t globalOffset);

    double getValue(int row, int col) const;
    std::vector<double> getProfile(int row) const;
    std::vector<int> mapToLeafPairs(const MachineGeometry& mlc) const;
    double getMaxFluence() const;

    int getNumRows() const;
    int getNumCols() const;
    double getBixelWidth() const;
    double getOriginX() const;
    double getOriginZ() const;
};
```

The map is organized in BEV coordinates:

- rows correspond to beam-space `Z`,
- columns correspond to beam-space `X`,
- and `mapToLeafPairs()` bridges the optimizer grid to physical MLC leaf-pair geometry.

### Machine

Defines a linear accelerator's physical parameters. Two machine types are supported:

#### MachineType Enum

```cpp
enum class MachineType { Generic, PhaseSpace };
```

#### Machine Components

| Component | Description |
|-----------|-------------|
| `MachineMeta` | Basic metadata: name, radiation mode, SAD, SCD, machine type |
| `MachineData` | Physical parameters: beta values, energy, primary fluence profile, dose kernels, penumbra FWHM |
| `MachineConstraints` | Mechanical limits: gantry rotation speed, leaf speed, monitor unit rate |
| `MachineGeometry` | Geometric parameters: jaw ranges, MLC configuration, field sizes, phase-space file paths |

```cpp
class Machine {
    const MachineMeta& getMeta() const;
    const MachineData& getData() const;
    const MachineConstraints& getConstraints() const;
    const MachineGeometry& getGeometry() const;

    // Convenience
    const std::string& getName() const;
    double getSAD() const;
    double getSCD() const;
    MachineType getMachineType() const;
    bool isPhaseSpace() const;
};
```

#### Supported Machines

| Machine | Type | Configuration |
|---------|------|--------------|
| Generic | `MachineType::Generic` | Single JSON file (`machine_photons_Generic.json`) |
| Varian_TrueBeam6MV | `MachineType::PhaseSpace` | JSON config + 6 IAEA phase-space file pairs |

#### Kernel Data (MachineData)

The pencil beam engine uses three kernel components from `MachineData`:

- `betas[0]` (β₁) — Primary kernel width parameter
- `betas[1]` (β₂) — First scatter kernel width parameter
- `betas[2]` (β₃) — Second scatter kernel width parameter
- `m` — Scatter-to-primary ratio
- `primaryFluence` — Radial primary fluence profile
- `kernel[]` — Depth-dependent kernel profiles at various SSDs

### Stf (Steering File)

Manages the collection of beams for a treatment plan.

```cpp
class Stf {
    void addBeam(const Beam& beam);
    const Beam* getBeam(size_t index) const;
    size_t getCount() const;
    bool isEmpty() const;
    const std::vector<Beam>& getBeams() const;

    // Aggregates
    size_t getTotalNumOfRays() const;
    size_t getTotalNumOfBixels() const;

    // Batch operations
    void computeAllSourcePoints();
    void generateAllRays(double bixelWidth, const std::array<double, 2>& fieldSize);
    void printSummary() const;
};
```

## Workflow Orchestration (`optirad_workflow`)

The `src/core/workflow/` subdirectory is built as a separate orchestration library named `optirad_workflow`. It extracts the common planning pipelines used by both the CLI and the GUI.

### WorkflowState

`WorkflowState` is the shared pipeline state container used to carry data across planning stages.

```cpp
struct WorkflowState {
    std::shared_ptr<PatientData> patientData;
    std::shared_ptr<Plan> plan;
    std::shared_ptr<StfProperties> stfProps;
    std::shared_ptr<Stf> stf;
    std::vector<std::shared_ptr<PhaseSpaceBeamSource>> phaseSpaceSources;
    std::shared_ptr<IDoseOperator> doseOp;   // matrix-free operator
    std::shared_ptr<Grid> doseGrid;
    std::shared_ptr<Grid> computeGrid;
    std::vector<double> optimizedWeights;
    std::shared_ptr<DoseMatrix> doseResult;
    std::vector<LeafSequenceResult> leafSequences;
    std::vector<double> deliverableWeights;
    std::shared_ptr<DoseMatrix> deliverableDoseResult;
    std::vector<StructureDoseStats> deliverableStats;
    DoseManager doseManager;

    bool dicomLoaded() const;
    bool planCreated() const;
    bool stfGenerated() const;
    bool phaseSpaceLoaded() const;
    bool doseOperatorReady() const;
    bool optimizationDone() const;
    bool leafSequenceDone() const;
    bool doseAvailable() const;

    void syncSelectedDose();
    void resetPlan();
    void resetStf();
    void resetPhaseSpace();
    void resetDoseOperator();
    void resetLeafSequence();
    void resetOptimization();
    void resetAllDoses();
};
```

### Pipeline Builders

The workflow layer groups the main shared execution paths:

| Type | Purpose |
|------|---------|
| `PlanBuilder` | Build a `Plan`, `StfProperties`, and generic-machine `Stf` from a `PlanConfig` |
| `DoseCalculationPipeline` | Create the dose grid and build the matrix-free fluence model and operator |
| `OptimizationPipeline` | Build objectives, run the optimizer, compute forward dose, and generate statistics |
| `PhaseSpaceBuilder` | Build one `PhaseSpaceBeamSource` per beam for phase-space machines |
| `LeafSequencingPipeline` | Convert optimized weights into fluence maps, sequence apertures, compute deliverable dose, and report statistics |

Representative configuration types:

```cpp
struct PlanConfig {
    std::string radiationMode = "photons";
    std::string machineName = "Generic";
    int numFractions = 30;
    double bixelWidth = 7.0;
    std::vector<double> gantryAngles;
    std::vector<double> couchAngles;
};

struct DoseCalcPipelineOptions {
    std::array<double, 3> resolution = {2.5, 2.5, 2.5};
    int numThreads = 0;
    bool excludeExternal = true;
    double fluencePixelMm = 1.5;
    DoseComputeBackend computeBackend = DoseComputeBackend::Auto;
    size_t gpuMemoryBudgetMiB = 0;
};

struct OptimizationConfig {
    int maxIterations = 400;
    double tolerance = 1e-5;
    double targetDose = 0.0;   // prescription (Gy), required: the pipelines throw if not > 0
    NtoSettings nto;   // Eclipse-style normal tissue objective
    double spatialSmoothingWeight = 0.0;
    double l2RegWeight = 0.0;
    double l1RegWeight = 0.0;
};
```

These pipeline types keep CLI and GUI behavior aligned while isolating the treatment-planning business logic from presentation code.

## Plan Analysis (`PlanAnalysis`)

`PlanAnalysis::computeStats` samples every structure's CT voxel centres inside every loaded dose
grid (trilinearly), sorts the samples, and reports per-structure statistics plus a set of geometric
plan-quality descriptors. `PlanAnalysis::computePlanQualityIndices` aggregates the latter across
structures into one course-level `PlanQualityIndices`.

> **These indices are geometric descriptors computed on estimated, not commissioned, beam data.**
> They are reporting quantities. Nothing here is a clinical criterion, and none of them should be
> used to characterise a plan for treatment without clinical validation.

### Per-structure fields

| Field | Definition | Applies to |
|---|---|---|
| `minDose`, `maxDose`, `meanDose`, `stdDose` | over the sampled doses (`minDose` clamps the GPU path's ~1e-16 negative interpolation artefact to 0) | all |
| `d2`, `d5`, `d50`, `d95`, `d98` | dose covering x% of the volume, linear interpolation between ranks | all |
| `v20`, `v40`, `v50`, `v60` | % volume receiving ≥ x Gy | all |
| `conformityIndex` | **coverage ratio** `V_ref_in_target / V_target` — *not* Paddick's CI; kept with this meaning for backward compatibility | targets |
| `homogeneityIndex` | `(D2 − D98) / D50` | targets |
| `volumeCm3` | `numVoxels × CT voxel volume`; per-axis spacing, no isotropy assumed | all |
| `integralDoseGyCm3` | `Σ dose_i × CT voxel volume` [Gy·cm³] | all |
| `bodySource` | `"imported-external"` \| `"generated-body"` \| `""` | externals |
| `paddickCI` | `(V_TV,RI)² / (V_TV · V_RI)` — all three volumes on the **dose grid**, so CI ≤ 1 | targets |
| `r50` | `V_50% / V_target` — both on the **dose grid**, so R50 ≥ 1 when the target is inside the 50 % isodose | targets |
| `gradientIndex` | `Σ_i V_RI,i / V_PI,i` over the isodoses at 1.0, 0.9 … 0.2 × Rx — both volumes per term on the **dose grid** | targets |
| `doseGradientScore` | `(V_100% / V_50%)^(1/3)` | targets |
| `refIsoDoseVolumeCm3`, `halfRefIsoDoseVolumeCm3` | V_RI and V_50% over the whole dose grid, so the ratios above are auditable | targets |
| `targetVolumeDoseGridCm3` | the V_TV those ratios actually used (dose-lattice), so R50 and DSC can be reproduced from the reported volumes alone — `volumeCm3` is CT-sampled and would not. **Not CI**: Paddick's CI needs `V_TV,RI` as well, and that intersection volume is never exported, so CI cannot be recomputed from this table | targets |

**The isodose levels are formed as `prescribedDose * k / 10.0` with integer `k`, not
`(k/10.0) * prescribedDose`, and `k == 10` returns `prescribedDose` unchanged.** This is a
**latent-bug fix, not a reported-value change**: on the data on disk it changes nothing, and it is
recorded here so that a future plan which *does* hit it is understood rather than re-litigated. It
still needs clinical sign-off before the indices are used, for the reasons at the top of this section
— but not because these numbers moved.

*How the bug works.* The fraction form is one ulp off at some prescriptions, in **both** directions.
At **rx = 63 Gy** (the Burdenko cohort's own prescription) `0.8 * 63.0` = `50.400000000000006` while
a vendor voxel decoded as `5040 * 0.01` is exactly `50.4`, so a shell sitting precisely on the 80 %
level failed `>=` and was dropped from `V_RI` **and** `V_PI`; levels 40 % and 20 % are off the same
way. Level 70 % is off the other way — `(7/10) * 63.0` = `44.099999999999994`, one ulp *below* the
level, which **admits** voxels strictly under 44.1 that belong to no shell. The old form was not a
pure under-count.

*What it actually cost, measured.* All 37 patients on disk with an RTDOSE were compared, taking rx
from the RTPLAN through the importer's own predicate and testing thresholds against the actual
decoded dose buffer:

* 14 of 37 have at least one level whose threshold *double* differs between the two forms —
  rx 48 → {8, 7, 6, 4, 3, 2}; rx 63 → {8, 7, 4, 2}; rx 45 → {7}; rx 61.2 → {8, 7, 6, 4, 3, 2};
  rx 59.4 → {8, 4, 2}; rx 41 → {8, 6, 4, 3, 2}; rx 36.9 → {9, 7}; rx 66 → {8, 7, 4, 2};
  rx 61.8 → {9}; rx 42 → {9}. rx 54 / 60 / 61.5 / 64 / 67.65 / 65.999901 are identical at all nine
  levels. Regenerate that table from the prescription set alone (the set is what the importer
  resolves from each directory's RTPLAN; it is listed here so the arithmetic is auditable without a
  DICOM tree):

  ```
  python3 -c "rx=[36.9,41,42,45,48,54,59.4,60,61.2,61.5,61.8,63,64,65.999901,66,67.65]; \
  L=[9,8,7,6,5,4,3,2]; \
  print([(r,[k for k in L if r*k/10.0!=(k/10.0)*r]) for r in rx])"
  ```

  Note the two counts this sentence compresses: **14 of 37 is a *directory* count** (the 37 patients
  share only 16 distinct prescriptions — 60 Gy alone appears 11 times), and of those 14 directories,
  the differing thresholds come from **10 distinct** prescriptions. The per-rx table above is by
  prescription, not by patient.
* **Voxels sitting exactly on a moved level: 0, in every one of the 37 patients** (0 across 264 M
  dose voxels). **ΔV_RI = 0 at all nine levels for all 37.** The closest any voxel comes to a moved
  level is 1.20e-11 Gy (4D_LUNG_ANON41964, rx 48) and 2.99e-4 Gy (Burdenko-022, rx 61.8) — at least
  10³ ulps away everywhere. *Attributed, not reproducible by a single in-repo command*: regenerate by
  importing each of the 37 (the `pydicom` script further down this section identifies the population)
  and, for each of the nine levels, counting voxels whose decoded dose lies between the two threshold
  doubles and comparing the resulting `V_RI`.

So the honest statement is: **the fix changes no reported index on any plan on disk.** It removes a
one-ulp misclassification that fires only when a shell lands exactly on a level — which vendor data
quantised to 0.01 Gy by `DoseGridScaling` *can* produce, and the rx = 63 fixture demonstrates. Do not
conflate that fixture with the cohort measurement: the fixture **simulates** on-level voxels (it
places voxels exactly on levels so the misclassification is forced to fire), while the cohort
measurement says this data contains **none**. Both statements are true; they are different claims, and
a count of simulated on-level voxels is not a count of affected patients.

*Why the exact form rather than a tolerance.* `rx * k / 10.0` changes only *which double* approximates
the level, never what the level means. A relative tolerance (`d >= thr * (1 - eps)`) instead admits a
**band** — it also counts voxels genuinely below the level by up to `eps · thr`, so the answer depends
on the size of a constant nobody commissioned and cannot be tuned safe in both directions.

### Isodose threshold rounding (auditable numbers)

`rx * k / 10.0` is the correctly-rounded double of the decimal level for **every whole-Gy
prescription**. The two alternative orderings are not. Counted over **rx = 1…1000 Gy × the nine
levels (9 000 pairs)** — the range is whole-Gy prescriptions from 1 to 1000 inclusive; 819 pairs is
rx 1…91 and 900 is rx 1…100, so a claim must name its range:

| range (rx) | pairs | `rx*k/10` (used) | `(k/10)*rx` | `(rx/10)*k` |
|---|---|---|---|---|
| 1…91 | 819 | **0** | **194** | **189** |
| 1…100 | 900 | **0** | **214** | **210** |
| 1…1000 | 9 000 | **0** | **2149** | **2020** |

Regenerate with:

```
python3 -c "from fractions import Fraction as F; L=[10,9,8,7,6,5,4,3,2]; r=range(1,1001); \
print(sum(rx*k/10.0!=float(F(rx*k,10)) for rx in r for k in L), \
      sum((k/10.0)*rx!=float(F(rx*k,10)) for rx in r for k in L), \
      sum((rx/10.0)*k!=float(F(rx*k,10)) for rx in r for k in L))"
```

`float(Fraction(rx*k,10))` is correctly rounded by the language, so the reference is the exact
decimal level and the comparison is not itself a float artefact. The mismatch count depends on the
exact form of the comparison — `rx*k/10.0`, `k/10.0*rx` and `rx/10.0*k` are three different
expressions and give three different answers — so quote the expression alongside the number.

Residual, against a **named** reference (the two readings differ, so "within one ulp" without one is
meaningless). Over a deterministic lattice of 40 000 prescriptions in 0.5…100 Gy × the nine levels
(360 000 pairs):

* against the **exact binary** value of `rx·k/10`: exact 86.0 % of the time, **0** pairs beyond 1 ulp,
  worst gap 1 ulp;
* against the correctly-rounded **decimal** level — the physically meaningful reference, since a plan
  states "80 % of 63 Gy" as a decimal and a vendor stores 0.01 Gy integers: exact 77.7 % of the time,
  **570** of 360 000 pairs beyond 1 ulp, worst gap **2 ulp**.

`k == 10` returns the prescription unchanged. That branch is **defensive, not load-bearing for this
cohort**: `rx * 10 / 10.0 != rx` for 14.46 % of doubles drawn uniformly from [0.5, 1000] Gy, but for
**0 of the 99 996** prescriptions on a 0.1 Gy grid up to 10 000 Gy, and for none of the 37
prescriptions in `data/dicom/` (two of those — 67.65 and 65.999901 Gy — are off the 0.1 Gy grid and
are still identity-stable). It is kept because it is correct and free, not because the cohort needs
it. `PlanQualityIndices.ReferenceIsodoseIsThePrescriptionItself` now pins it with a prescription for
which the identity genuinely fails; before that test the branch was unexercised and deleting it left
the suite green.

A **known-clean alternative** is recorded rather than implemented: compare in stored cGy units,
`round(d / scaling) >= round(rx * k * 100 / 10)`. Because DICOM dose lives on a 0.01 Gy grid both
sides are integers and the comparison is exact — no ulp question at all. It needs `DoseGridScaling`
to reach this path, which it currently does not.

Pinned by `PlanQualityIndices.ShellExactlyOnAnIsodoseLevelAt63GyIsCounted`, which reports GI
14.216666666666667 against the old form's 15.083333333333334 **on a fixture built to place voxels
exactly on levels**. **No dose value changes** — only which voxels a level counts — and the
delivered-dose anchors are bitwise unchanged.

"Targets" means the exact-set predicate `type contains "TARGET"` **or** `name contains
PTV/CTV/GTV` — deliberately not `Structure::isTarget()`, which also accepts type `PTV`/`CTV`/`GTV`.
The two predicates are not equivalent and `src/validation/DoseDecisionMetrics.cpp` mirrors this one
because it consumes the same producer.

### Volume conventions

* **Every volume in the CI family** (`V_TV`, `V_TV,RI`, `V_RI`, `V_50%`, `V_PI,i`) is counted on
  the **dose grid** and scaled by the **dose-grid** voxel volume. The target mask is resampled
  CT→dose by `PlanAnalysis::resampleTargetMaskOntoDoseGrid`, which returns the **same dose-index
  set** as `Grid::resampleMaskNearestToGrid` — the target-driven nearest-neighbour mapping the
  pencil-beam engine uses — but walks the mask's own voxels instead of the whole dose grid.
  `V_TV,RI`/`V_PI,i` are read from the *native* dose values on that lattice (no interpolation,
  since the samples already sit on dose voxel centres).

  The two functions are deliberately **separate**, not one sped up: `PencilBeamEngine` consumes
  `Grid::resampleMaskNearestToGrid`, and any change to its output would move the target footprint
  and with it the canonical dose anchors. The reporting path cannot touch that map, so it gets a
  second implementation of it. The millisecond figures in this paragraph are *attributed, not
  reproducible by a single in-repo command* — neither `resampleTargetMaskOntoDoseGrid` nor
  `Grid::resampleMaskNearestToGrid` is instrumented, and the `OPTIRAD_LOG_RESCALE_FALLBACK` line
  described below reports the decline *reason*, not a duration; regenerate with an external
  profiler over the two maps on that plan. On Burdenko-001 (CT 512×512×198 @ 0.7461²×1.25 mm,
  imported RTDOSE 356×207×186 @ 1×1×1.25 mm = 13.7 M dose voxels) the target-driven scan costs
  ~307 ms per target
  regardless of mask size — 30 k voxels and 1.57 M voxels take the same time, because the cost is
  the scan — while the source-driven one takes 0.95 ms for `GTV_FLAIR` and 44.8 ms for `Brain-PTV`
  (6.8×–325× per target, 1229 ms → 61 ms over the four targets), and replaces a transient
  CT-sized ~66 MB mask copy with a 1.7 MB dose-grid bitmap. `DoseDecisionMetrics` calls
  `computeStats` once per dose offset in a bisection loop, so the saving compounds ~12–24×.
  Equivalence is asserted over randomised mixed-grid cases (`ResampleMatchesTheEngineMappingOnRandomisedGrids`),
  including the two places a separable per-axis preimage is easiest to get wrong: dose spacing an
  exact integer multiple of the CT spacing (only one residue class of CT indices is reachable, and
  when the origins are offset by half a CT step an exact tie decides which one wins — `std::round`
  breaks ties away from zero), and a CT coarser than the dose grid (the
  preimage of one CT voxel is a long run that is *not* centred on the dose voxel nearest the CT
  centre). Masks with repeated voxel indices are included too: nearest-neighbour is a function, so
  distinct CT voxels can never claim the same dose voxel, and only a duplicated mask can expose a
  missing dedupe. Non-axis-aligned orientations fall back to the reference rather than being
  approximated, because there the map genuinely does not factorise per axis.

  Three declines send the fast path to the reference: non-axis-aligned orientation, a per-axis
  preimage the forward scan finds non-contiguous, and the cost guard. Each is reported **once per
  reason** when the environment variable `OPTIRAD_LOG_RESCALE_FALLBACK=1` is set, through
  `Logger::info`:

  ```
  OPTIRAD_LOG_RESCALE_FALLBACK=1 <binary>     # one line per distinct decline reason
  ```

  It is opt-in and deduplicated because the resample runs once per target inside an OpenMP region, so
  an unthrottled log would print per-target noise on every plan that declines. It is `Logger::info`
  rather than `Logger::debug` because **`Logger::debug` is inert in every build configuration in this
  tree, not just Release**: it is gated on `DEBUG`, and `DEBUG` is defined by no `CMakeLists.txt`, no
  `.cmake`, and 0 times in `build/compile_commands.json` — `-DCMAKE_BUILD_TYPE=Debug` adds `-g` but
  never `-DDEBUG`. (That applies to all `Logger::debug` call sites in `src/` as well.)

  The guard runs **before** the mask's bounding box is
  folded, because the fold itself costs ~50 ms on a 4.8 M-voxel mask and a declined case used to pay
  it and then do the scan anyway — 367 ms against the reference's 304 ms, i.e. slower than not
  having the fast path at all. (Those three figures are *attributed, not reproducible by a single
  in-repo command* — the fold is not instrumented; regenerate with an external profiler over a
  declined case.)

  The guard estimates the emission as `mask * prod_a max(1, |ctSp[a]/doseSp[a]|)` and declines when
  that exceeds the dose grid's voxel count. The `max(1, .)` floor is the point: the previous bound
  was `prod_a (ceil(|ctSp[a]/doseSp[a]|) + 1)`, which is a sound upper bound on the per-axis
  preimage but charges +1 per axis even when the CT is finer than or matched to the dose grid, where
  the true factor is 1. It therefore mis-declined essentially every real plan — a 0.75 mm CT against
  a 1.25 mm dose grid scored 8x its real emission and fell back to a scan 7x slower than the path it
  had just rejected. Over the cohort on disk the old bound declined **52** target rows; the new one
  declines **1**, and that one is a case where the reference genuinely is the cheaper map.

  **Scope of that 267-row denominator, and how to regenerate it.** The population is *every patient
  directory on disk* — all **76** of them — not only those with an RTDOSE. A "target row" is one ROI
  whose `ROIName` matches `PTV|CTV|GTV` (case-insensitive, the name-only half of the exact-set
  predicate) and whose `ROIContourSequence` entry carries a non-empty `ContourSequence`, counted per
  RT Structure Set instance found by `SOPClassUID`. That gives **267 rows over 76 directories**, with
  old-bound declines **52**, new-bound declines **1**, and a decline band of **19**. The subset that
  actually has an RTDOSE is smaller: **37 directories, 159 target rows, 19 old-bound declines, band
  13**. The all-directories figures and the RTDOSE-only figures are different populations — quote the
  scope with the number.
  Regenerate the row counts with (run from the repo root; `pydicom` is already a dependency of the
  validation scripts, not of OptiRad itself):

  ```
  python3 - <<'PY'
  import re
  from pathlib import Path
  import pydicom                      # pip: pydicom
  RTSS, RTDOSE = "1.2.840.10008.5.1.4.1.1.481.3", "1.2.840.10008.5.1.4.1.1.481.2"
  root = Path("data/dicom")           # from the repo root
  dirs = [p for p in sorted(root.iterdir()) if p.is_dir()]
  all_rows = sop_rows = named_rows = n_sop = n_named = 0
  for d in dirs:
      ss, has_sop_dose = [], False
      for f in (p for p in d.rglob("*") if p.is_file()):
          try:
              u = str(pydicom.dcmread(str(f), stop_before_pixels=True, force=True,
                                      specific_tags=["SOPClassUID"]).get("SOPClassUID", ""))
          except Exception:
              continue
          if u == RTSS: ss.append(f)
          elif u == RTDOSE: has_sop_dose = True
      n = 0
      for f in ss:
          ds = pydicom.dcmread(str(f), stop_before_pixels=True)
          if "StructureSetROISequence" not in ds: continue
          cmap = {str(c.ReferencedROINumber): c for c in ds.get("ROIContourSequence", [])}
          for roi in ds.StructureSetROISequence:
              rc = cmap.get(str(roi.ROINumber))
              cs = rc.get("ContourSequence", None) if rc is not None else None
              if cs is not None and len(cs) > 0 and \
                 re.search(r"PTV|CTV|GTV", str(roi.ROIName), re.I): n += 1
      all_rows += n
      # "has an RTDOSE" is ambiguous on this tree and BOTH readings are reported: by SOPClassUID
      # every directory has one (the patient1..N layouts carry a dose instance), by series-directory
      # name only the 37 with an explicit RTDOSE folder do.
      named = any(p.is_dir() and re.search(r"RTDOSE", p.name, re.I) for p in d.iterdir())
      if has_sop_dose: n_sop += 1; sop_rows += n
      if named: n_named += 1; named_rows += n
  print(f"dirs={len(dirs)} target_rows_all={all_rows}")
  print(f"  by SOPClassUID : dirs_with_rtdose={n_sop} rows={sop_rows}")
  print(f"  by series name : dirs_with_rtdose={n_named} rows={named_rows}")
  PY
  ```

  Expected:

  ```
  dirs=76 target_rows_all=267
    by SOPClassUID : dirs_with_rtdose=76 rows=267
    by series name : dirs_with_rtdose=37 rows=159
  ```

  Note what that means for the phrase "every patient with an RTDOSE": on this tree it is ambiguous,
  and the two readings differ by a factor of two in row count. **267 is the all-directories figure and
  159 is the explicit-RTDOSE-series figure.** The "37 patients with an RTDOSE" used for the isodose
  threshold measurement above is the *by series name* reading, which is also the reading the importer
  resolves when a directory carries a named RTDOSE series. The decline
  counts (52 / 1 / 19 and 19 / 1 / 13) additionally need each row's CT and dose grid spacing and mask
  size, i.e. a full import; they are the output of the guard sweep over the same 267 / 159 populations.
  Re-measured on the
  four cases the guard used to decline — *attributed, not reproducible by a single in-repo command*
  (regenerate by timing `resampleTargetMaskOntoDoseGrid` against
  `Grid::resampleMaskNearestToGrid` on those spacing pairs):
  CT 0.75->dose 1.25 mm (2.10 M mask) 69 ms vs the reference's
  505 ms; CT 2->dose 1 mm (250 k) 13.8 vs 91.4; CT = dose 1 mm (901 k) 27.3 vs 42.2; and the one
  case where declining is correct, CT 0.6->dose 2.5 mm (3.78 M mask), 50.2 vs 49.6 ms — the guard
  still declines it, and the two are now within noise instead of the fast path costing 108 ms.
  A wrong guess here costs time only: both branches are exact and agree voxel for voxel.

  **The "never slower" guarantee is bounded, and the bound is stated.** At emission factor 1 the fast
  path costs O(mask) *plus* a dose-grid-sized bitmap, so it loses once **mask/doseN exceeds roughly
  0.6**: measured fast-vs-reference ratios of 0.88 at 0.70, 0.69 at 0.90 and 0.62 at 1.00, and a
  42-combination sweep whose worst ref/fast is 0.876 with 6 of 42 below 0.98 (*attributed, not
  reproducible by a single in-repo command* — regenerate by timing both maps over a spacing sweep). The concrete case is
  CT = dose at 1 mm with a 901 k mask: **27.6 ms fast against 23.2 ms reference**, stable over 7 reps.
  So the correct claim is *"never slower for masks below ~60 % of the dose grid"*, not *"never
  slower"*. It is **not reachable on this cohort** — the largest mask/doseN among non-declined target
  rows is 0.360 — so no plan on disk regresses, and the guard is deliberately left as it is rather
  than tightened to protect a case that does not occur.
* This is a correctness requirement, not a convention choice. Paddick's CI ≤ 1 holds only because
  `V_TV,RI ≤ min(V_TV, V_RI)`, and that inclusion is meaningless across two lattices. The previous
  implementation counted `V_TV`/`V_TV,RI` on the CT lattice against a dose-lattice `V_RI`, which
  gave **CI = 1.14 and R50 = 0.875 for a target with 100 % coverage** on a CT coarser than the dose
  grid — "more than perfectly conformal", and a 50 % isodose volume smaller than the target inside
  it. `CoarseCtGridKeepsPaddickBoundedAndR50AtLeastOne` is the fixture that fails on that code.
* **Flat-index conventions differ in this codebase and both are in play here.** The CT/electron-
  density *volume data* is stored DICOM row-major (second component fastest, `docs/dose.md`), while
  **structure masks and dose data are first-component-fastest** (`idx = i + j·nx + k·nx·ny`;
  `Structure::rasterizeContourOnSlice`, `DoseMatrix::at`, decoded the same way in the sampling loop and in both
  resamplers). The CI family uses the latter on both sides. The two coincide only
  for isotropic spacing with a permutation-symmetric target, so an implementation that mixed them
  would look right on most fixtures.
* `volumeCm3` and `integralDoseGyCm3` are **not** part of the CI family: they stay on the CT
  sampling, because they are per-structure quantities defined over the same samples as every Dx/Vx.
* `V_100%/V_50%` inside DSC is a ratio of two dose-grid volumes, so the voxel volume cancels and
  DSC is resolution-independent to first order.
* **Nearest-neighbour resampling quantises a thin target to whole dose slices, and can miss it
  entirely.** When the dose spacing is an exact integer multiple of the CT spacing along an axis,
  only ONE residue class of CT indices is reachable. The map runs from the dose grid's side —
  `Grid::resampleMaskNearestToGrid` loops over the dose voxels and asks which CT centre is nearest
  to each — so dose centres at 0, 2, 4 … mm on a shared origin hit CT indices 0, 2, 4 … and every
  odd CT slice is unreachable by *aliasing*: no tie occurs at all in that configuration. Exact ties
  are the narrower, separate case: they need the two origins offset by half a CT step, and only then
  does the tie rule pick the winning class — and `std::round` breaks ties AWAY FROM ZERO
  (`round(2.5) = 3`, `round(-2.5) = -3`), a direction in index space, not "downward".
  A target one unreachable slice thick therefore resamples to an
  EMPTY dose mask despite 100 % dose coverage, which would silently report `paddickCI = 0`,
  `r50 = 0`, `gradientIndex = 0` as if the plan had no conformity at all, and contradict the
  `r50 >= 1` promise. That case is DETECTED and flagged (`indicesUnavailableReason`, carried into
  `PlanQualityIndices::note`, surfaced by `print`, the Dose Statistics panel and both CSVs). There
  is deliberately **no** fallback to the CT lattice — that is the mixed-lattice unsoundness above —
  and no overlap sampling, which would inflate `V_TV` and change what the metric means.
* The flag covers only the fully-empty case. A thin target that *does* land on a dose plane is
  measurable but **quantised**: a 1 mm CT slice on a 2 mm dose grid is reported as a 2 mm slab
  (`V_TV` overstated 2×), and a 3 mm target spanning CT slices 3…5 claims only the single dose
  slice whose centre rounds to slice 4 (`V_TV` understated 1.5×). Both are inherent to
  nearest-neighbour onto a coarser lattice, both move CI/R50/GI, and neither is detectable from the
  numbers alone. Thick targets (several dose slices across) are unaffected. Pinned by
  `ThinTargetOnADosePlaneIsMeasurableButQuantisedToWholeDoseSlices` and
  `ThinTargetSpanningADosePlaneUnderstatesItsDoseLatticeVolume`.
* With coverage below 100 %, `volumeCm3`/`integralDoseGyCm3` are the volumes of the *common*
  region — the same caveat that already applies to every Dx/Vx. The CI family is scoped to the dose
  grid instead: `comparisonGrids` restricts the Dx/Vx sampling but deliberately does **not** trim
  the dose-lattice target mask, because `V_RI` is a whole-grid quantity by definition and trimming
  only `V_TV` would mix scopes the way the old code mixed lattices.

### How the aggregate picks its target and body

`computePlanQualityIndices` reduces a whole structure set to one pair of structures, so the
selection rule is part of the reported number:

* **Eligibility** — a structure is a candidate target only if `targetVolumeDoseGridCm3 > 0`, i.e.
  only if the target-only branch of `computeStats` actually ran for it. That field is the one thing
  an organ at risk can never have, so it is what keeps a large OAR out of the target slot; asking
  instead "did any index come out non-zero" is wrong in both directions. An OAR larger than every
  target then cannot win the selection however large it is
  (`LargeOarNeverBecomesTheAggregateTargetWhenNothingIsCovered`), and a plan where no voxel anywhere
  reaches even 20 % of the prescription — whose indices are legitimately all **zero** — is still
  selected and reported with `targetWellCovered == false` rather than reported as unavailable
  (`ZeroDosePlanIsReportedAndFlaggedRatherThanAbsent`). A zero-dose plan must be loud, not absent.
* **Coverage gate** — among the eligible candidates, the **largest by sampled volume that the
  prescription actually covers**:
  `conformityIndex >= PlanQualityIndices::kMinTargetCoverage` (0.9). The gate is load-bearing. On
  Burdenko-001 the largest "target" is `Brain-PTV` at 1092 cm³ — a whole-brain ROI named like a
  target that the focal 63 Gy prescription covers over only 0.87 % of its volume (measured
  0.8721 % — *attributed, not reproducible by a single in-repo command*: regenerate by loading
  Burdenko-001, computing the delivered dose and reading `CI` on the `Brain-PTV` row;
  a 2.6 % figure would need rx ~57.5 Gy, and sweeping the dose resolution from 1 to 5 mm
  gives 0.67-0.85 %, so 2.6 % is not reproducible on this data). Without the gate
  the aggregate would report *that* structure's indices and look authoritative. The gate is
  deliberately on `conformityIndex` (a CT-sampled coverage ratio) and not on any dose-lattice
  volume, so a target whose dose-lattice indices are unmeasurable is excluded by eligibility above,
  not by the gate. If **no** target
  passes the gate, the largest is used anyway and `targetWellCovered == false`, rather than the
  aggregate silently returning nothing. That flag is **surfaced**, not just stored: it is printed by
  `printPlanQualityIndices` ("Target well covered: NO"), shown as a row in the Dose Statistics
  panel, and exported as the `TargetWellCovered` column of the plan-quality CSV — because a fallback
  aggregate is exactly the case a reader needs to be warned about.
* **An assumed prescription is labelled as assumed**, by the same logic and on the same three
  surfaces. When a plan carries no prescription the reporting path substitutes
  `PlanQualityIndices::kDefaultPrescriptionGy`; printed bare, `Prescription: 60.00 Gy` is
  indistinguishable from a plan that genuinely prescribes 60 Gy, and the number is the **divisor** of
  CI/HI/PaddickCI/R50/GI. `prescriptionIsFallback` is therefore a caller assertion passed to
  `computePlanQualityIndices` — it cannot be inferred from the value, which is why the parameter is
  required rather than defaulted — and it renders as `(assumed - plan carries no prescription)` in
  the CLI and `(assumed; plan carries no prescription)` in the panel, and as the
  `PrescriptionIsAssumed` CSV column. The two differ because the panel's only font is ProggyClean
  (`AddFontDefault`, coverage 0x0020-0x00FF), which has no em dash and would print `?`; the CLI writes
  to a terminal and keeps the em dash. See "Rendered GUI text is ASCII-only" in `docs/gui.md`.
* **Body** — the largest external structure, and only if every external present carries the same
  `bodySource` (see below).
* `kMinTargetCoverage` is a reporting heuristic for "which structure was the prescription meant
  for". It is **not** a clinical acceptance criterion and must not be quoted as one.

### The body convention for integral dose

Integral dose depends on what "body" means, and OptiRad has two possible envelopes:

* **`imported-external`** — an EXTERNAL contour from the patient's RTSTRUCT.
* **`generated-body`** — the `BODY` that `BodyContourGenerator` auto-creates when the RTSTRUCT has
  no EXTERNAL structure (`DicomImporter` calls it in that case). Its per-slice mask thresholds the
  CT at −300 HU, **flood-fills exterior air in from the border, and then fills every remaining
  enclosed non-body pixel** — i.e. lung air, airways and sinuses become part of the envelope.

A cavity-filling envelope is not simply a superset of an imported contour: the same generator
thresholds the CT at −300 HU and keeps only the largest connected component, so it also *drops*
low-density tissue an imported EXTERNAL contour includes. The two effects largely cancel, and
which one wins is patient-dependent. A controlled A/B — same patient, same dose, imported EXTERNAL
vs generated BODY — measured (*attributed, not reproducible by a single in-repo command*: regenerate
by loading each patient twice, once with its imported EXTERNAL and once with the generated BODY, and
reading the integral dose from the Dose Statistics panel or the `ID(Gy*cm3)` CSV column):

| case | imported (Gy·cm³) | generated (Gy·cm³) | Δ |
|---|---|---|---|
| Burdenko-001 | 43861.87 | 43835.64 | −0.06 % |
| JOHN_DOE | 49193.95 | 49026.38 | −0.34 % |
| 4D_LUNG_ANON41964 | 12006.12 | 12010.95 | +0.04 % |

Two of three go **down**, so there is no direction to state: the honest conclusion is that integral
dose is **not comparable across body conventions**, not that one convention is larger. Comparing a
`generated-body` number against a vendor number measured on a real EXTERNAL contour is therefore
not a physics discrepancy — it is a convention mismatch. For that reason:

* `bodySource` tags the provenance on the structure row itself (CSV column `BodySource`), not only
  in the aggregate block;
* `PlanQualityIndices` refuses to aggregate (`valid == false`) when both conventions are present at
  once, rather than silently picking one;
* the Dose Statistics panel prints the tag next to the number and states that the two conventions
  are not comparable.

The distinction is detected through `Structure::isPreRasterized()`: `BodyContourGenerator` writes
mask voxel indices directly and is the only production code that sets the flag, while RTSTRUCT
contours are rasterised later and leave it false. The validation phantoms pre-rasterise their
synthetic bodies too, and are correctly labelled `generated-body`.

### Determinism

The isodose counting pass is parallel over the dose grid, with **integer** accumulators combined
serially after the parallel region. Integer addition is associative and commutative, so the counts
— and every ratio derived from them — are bit-identical for any thread schedule and for a
sequential (no-OpenMP) build. Integral dose is a plain sequential sum over the already-sorted
samples, so its accumulation order is fixed by the sort, not by sampling order.
`PlanQualityIndices.IsodoseCountsAreThreadScheduleIndependent` asserts the new fields with exact
equality at 1 thread and at max threads.

### Output surfaces

| Surface | What it shows |
|---|---|
| `PlanAnalysis::print` | per-structure block, with `PaddickCI / R50 / GI / DSC` for targets and `Vol / Integral dose [bodySource]` for everything |
| `PlanAnalysis::printPlanQualityIndices` | the course-level aggregate |
| CLI `optimize` | prints both, after the per-structure table |
| CLI `arcSeq` (DAO and `--from-rtplan`) | prints the aggregate after the arc table |
| CLI `leafSeq` | prints the aggregate after the deliverable table |
| CLI `info` | prints the aggregate for the deliverable dose if present, else the arc result |
| `DoseStatsPanel` | table columns `Vol (cm3)`, `ID (Gy*cm3)`, `PaddickCI`, `R50`, `GI`, `DSC` (hidden by default, enabled from the table menu) plus a "Plan quality indices" block, which includes a **Target well covered** row; when the aggregate is unavailable the block shows the **specific** reason rather than a generic one |
| `DoseStatsCsv.hpp` | the same columns **appended** after `Coverage(%)` so old column positions hold, plus a trailing `Note` on both files: per-structure it carries `indicesUnavailableReason`, at course level `PlanQualityIndices::note`. The course-level aggregate goes to a **sibling file** (`<stats file stem>_PlanQuality.csv`), one row per dose, with `Valid`, `TargetWellCovered` and `PrescriptionIsAssumed` columns — it is *not* appended to the per-structure table, whose fixed column count would make the whole file unparseable |

The GUI's plan-quality columns are declared and filled from one shared list
(`doseStatsQualityColumns()`), and `test_panel_layout.cpp` pins both the header strings and that
each header carries its own field — the mapping is the part most likely to be silently mis-wired.

### Definitions and citations

Two of the definitions carry an *attribution* — the naming is conventional and uncontroversial —
but **neither locator has been verified**, and they are marked as such wherever they appear:

* Paddick CI — attributed to Paddick, *J Neurosurg* 93(Suppl 3):219–222 (2000). **Locator
  unverified.**
* DSC — attributed to Paddick & Lippitz, *J Neurosurg* 105(Suppl):194–201 (2006). **Locator
  unverified.**

R50 and the gradient index are stated in the header comments in our own words as the conventional
definitions (RTOG SBRT normative language for R50; the 0.9…0.2 isodose sum for GI). They are
deliberately **not** cited: no locator for them could be verified, and an unverifiable locator is
worse than none. The same rule now applies to the two above — this codebase has been burned twice by
fabricated references, so the doi strings are struck entirely and only the attribution is kept.

## Usage Example

```cpp
// Create plan
auto plan = std::make_shared<Plan>();
plan->setRadiationMode("photons");
plan->setMachine(machine);
plan->setNumOfFractions(30);
plan->setPatientData(patientData);
plan->setDoseGridResolution({2.5, 2.5, 2.5});

// Configure STF properties
StfProperties stfProps;
stfProps.setGantryAngles(0, 40, 360);   // 9 beams every 40°
stfProps.bixelWidth = 7.0;
stfProps.setUniformIsoCenter(plan->computeIsoCenter());
plan->setStfProperties(stfProps);
```

## Related Documentation

- [Geometry Module](geometry.md) — Grid, Volume, coordinate systems used by core
- [Dose Module](dose.md) — Matrix-free dose operator, dose storage, and `DoseManager` used by workflow state
- [Sequencing Module](sequencing.md) — Uses `Aperture`, `LeafSequenceResult`, and `FluenceMap`
- [Steering Module](steering.md) — STF generation from plan configuration
- [I/O Module](io.md) — Machine loading from JSON files
- [Architecture](architecture.md) — Global pipeline and module dependency graph
