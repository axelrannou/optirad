# Steering Module (`optirad_steering`)

The steering module handles generation of steering file (STF) properties and beam/ray configurations for treatment planning.

**Library:** `optirad_steering` (INTERFACE — header-only)  
**Dependencies:** `optirad_core`, `optirad_geometry` (at include level)

## Files

| File | Description |
|------|-------------|
| `StfProperties.hpp` | Lightweight STF configuration |
| `IStfGenerator.hpp` | Abstract STF generator interface |
| `PhotonIMRTStfGenerator.hpp` | Photon IMRT STF generator with target-aware rays |

## Classes

### StfProperties

Lightweight data structure holding beam angle configuration and bixel parameters.

```cpp
struct StfProperties {
    std::vector<double> gantryAngles;
    std::vector<double> couchAngles;
    size_t numOfBeams = 0;
    double bixelWidth = 7.0;                   // mm
    std::vector<std::array<double, 3>> isoCenters;

    // Gantry angles: start/step/stop or explicit list
    void setGantryAngles(double start, double step, double stopExclusive);
    void setGantryAngles(const std::vector<double>& angles);

    // Couch angles: start/step/stop, explicit list, or uniform
    void setCouchAngles(double start, double step, double stopExclusive);
    void setCouchAngles(const std::vector<double>& angles);
    void setUniformCouchAngle(double angle);

    // Ensure gantry/couch lists match in size (pads couch if needed)
    void ensureConsistentAngles();
    bool isValid() const;

    void setUniformIsoCenter(const std::array<double, 3>& iso);
};
```

**Two modes for combining angles:**

1. **Explicit lists** (paired 1:1, like matRad): `beam[i] = (gantryAngles[i], couchAngles[i])`.
   Both vectors must have the same length.
2. **Start/step/stop** (Cartesian product, multi-arc): `setCouchAngles(start, step, stop)` with step > 0 
   performs a Cartesian product against the existing gantry angles.
   Total beams = numGantry × numCouch.

**Example:** 9 equispaced beams with uniform couch angle:
```cpp
StfProperties props;
props.setGantryAngles(0, 40, 360);  // 0°, 40°, 80°, ..., 320°
props.setUniformCouchAngle(0.0);     // couch = 0° for all beams
props.bixelWidth = 7.0;
props.setUniformIsoCenter(isocenter);
// numOfBeams = 9
```

**Example:** 4 beams with explicit paired lists:
```cpp
StfProperties props;
props.setGantryAngles({0.0, 90.0, 180.0, 270.0});
props.setCouchAngles({0.0, 10.0, 20.0, 30.0});
props.bixelWidth = 7.0;
props.setUniformIsoCenter(isocenter);
// beam 0: gantry=0°, couch=0°
// beam 1: gantry=90°, couch=10°
// ...
```

**Example:** Multi-arc with Cartesian product (start/step/stop):
```cpp
props.setGantryAngles(0, 4, 360);       // 90 gantry entries
props.setCouchAngles(-5.0, 5.0, 10.0);  // 3 couch entries: -5, 0, 5
// Cartesian product: 90 × 3 = 270 beams
// Arc 1: gantry=[0,4,...,356] couch=-5
// Arc 2: gantry=[0,4,...,356] couch=0
// Arc 3: gantry=[0,4,...,356] couch=5
props.setUniformIsoCenter(isocenter);
```

### IStfGenerator

Abstract interface for STF generation strategies.

```cpp
class IStfGenerator {
    virtual ~IStfGenerator() = default;
    virtual std::unique_ptr<StfProperties> generate() const = 0;
};
```

### PhotonIMRTStfGenerator

Photon IMRT steering file generator with target-aware ray placement.

**Inherits:** `IStfGenerator`

```cpp
class PhotonIMRTStfGenerator : public IStfGenerator {
    PhotonIMRTStfGenerator(double start = 0.0, double step = 60.0,
                           double stop = 360.0, double bixelWidth = 7.0,
                           const std::array<double, 3>& iso = {0, 0, 0});

    // Configuration
    void setMachine(const Machine& machine);
    void setFieldSize(const std::array<double, 2>& fieldSize);
    void setRadiationMode(const std::string& mode);
    void setTargetVoxelCoords(const std::vector<Vec3>& coords);
    void setCTResolution(const Vec3& res);
    void setGrid(const Grid& grid);
    void setStructureSet(const StructureSet& ss);

    // Couch angle configuration (paired 1:1 with gantry)
    void setCouchAngles(double start, double step, double stop);
    void setCouchAngles(const std::vector<double>& angles);

    // IStfGenerator override — basic properties only
    std::unique_ptr<StfProperties> generate() const override;

    // Full generation — beams with rays and geometry
    Stf generateStf() const;
};
```

#### Ray Generation Algorithm

The `generateStf()` method creates beams with target-aware ray positions:

1. **Collect target voxels** — Find all TARGET structures and collect their world-coordinate voxel centers
2. **Margin expansion** — Optionally apply 3D morphological dilation (`VoxelDilation`) to expand the target volume by a margin
3. **For each beam angle:**
   a. Create `Beam` with gantry/couch angles, isocenter, SAD/SCD from machine
   b. Compute source point via `computeSourcePoints()`
   c. Generate rays using `generateRaysFromTarget()`:
      - Project target voxels into BEV (Beam's Eye View)
      - Create a regular bixel grid covering the projected target extent
      - Each bixel center becomes a ray position
   d. Compute beamlet corners at isocenter and SCD planes
   e. Set ray energies from machine data
4. **Return** `Stf` containing all beams

#### Target-Aware vs Field-Size Ray Generation

| Method | Description | Use Case |
|--------|-------------|----------|
| `generateRaysFromTarget()` | Rays placed to cover projected target footprint | Default for IMRT — efficient bixel coverage |
| `generateRays()` | Regular grid over fixed field size | Fallback / uniform field |

**OpenMP parallelism:** Beam generation is parallelized across beams when OpenMP is available.

### Run-Scoped Target Margin

`generateStf()` derives its ray positions from a 3D dilation of the target structures (see
[Voxel Dilation](geometry.md#voxel-dilation-voxeldilationhpp)). That expansion depends only on the
structures, the CT grid and the bixel width — never on the beam angles — yet the workflows rebuild a
fresh generator every time they rebuild an STF, so each rebuild dilated the same margin again.

The margin is therefore computed **once per workflow run** and passed in, with no global state:

- `PhotonIMRTStfGenerator::dilateTargetCoords(grid, structureSet, bixelWidth)` is a public static
  holding the collect → dilate → world-coordinates steps that `generateStf()` used to run inline.
  It reports *why* it produced what it produced through a `TargetDilation` out-parameter
  (`Dilated`, `NoTargetStructures`, `TargetStructuresEmpty`). The production caller reads it:
  "no target voxels" takes the empty-target fallback (return the caller's own coordinates),
  while "targets counted but zero dilated points" — a mask rasterized against a different grid —
  does NOT (that would aim rays at stale points); it warns and degrades to field-size rays.
  Without the enum those two empties are indistinguishable. The predicate itself lives once, in
  `StructureSet::isTargetType` (exact PTV/GTV/CTV/TARGET), used by the dilation and its pre-scan.
- `PhotonIMRTStfGenerator::setPrecomputedMargin(true)` is the explicit signal that
  `m_targetCoords` already holds the dilated margin: `computeTargetCoordsWithMargin()` then
  returns it verbatim without needing a grid or structure set at all. (Earlier drafts of this
  pattern got the same effect by *withholding* the grid — which gave "no grid" two meanings:
  a precomputed margin, or a genuine missing-grid defect. The flag removes that ambiguity;
  the flag-true-without-coords case is separately diagnosed with a `Logger::warn`.)
- `PlanBuilder::build` calls the static once, feeds the result to its own generator through
  `setTargetVoxelCoords()` + `setPrecomputedMargin(true)`, and stores the same coordinates on
  the `Plan` via `Plan::setTargetMarginCoords()` — together with a `TargetMarginFingerprint`
  read from the patient data.
- `ArcPipeline::buildControlPointStf` — which already receives the `Plan` — reuses
  `plan.getTargetMarginCoords()` only when the plan was built from the very `PatientData` it is
  handed (pointer identity) **and** `plan.targetMarginMatches(patientData)` confirms the live
  fingerprint: grid dimensions, spacing, origin, image orientation, a per-structure
  (type, voxel count) list, CT presence, and the plan's current bixel width. On any mismatch it
  falls back to the original in-generator dilation path — correct, just slower. Hand-built
  plans, plans made without CT or structures, and mismatched data all take the fallback and
  behave exactly as before.

The fingerprint is **metadata**, not content: it reads grid geometry and per-structure types and
voxel counts, never the masks themselves. It is what makes the carry safe against mutation *under
a live plan*: the identity gate alone cannot see a structure type flipped in place, a mask grown
or shrunk, voxels moved between structures (the per-structure list catches what a summed count
would miss), a grid re-spaced, a plan repointed at a different patient, a CT removed, or
`stfProperties().bixelWidth` changed — every one of those scenarios is served the fresh dilation
instead of the stale margin (probes in the review trail; unit-pinned in `tests/core/test_plan.cpp`
and the reuse/fallback seam in `tests/validation/test_vmat.cpp`). Its known blind spots are
same-size edits: (A) a target mask redrawn with an unchanged voxel count, and (C) a *non-target*
mask (e.g. BODY) edited without changing its count — the dilation is constrained by the union of
all structure voxels, so such an edit does change the margin. Both remain documented preconditions
— callers MUST NOT mutate structures, grid or bixel width after `setTargetMarginCoords` without
rebuilding the plan. Whoever adds an in-place contour editor must invalidate the plan margin on
edit (a version counter bumped by every mutation path is the clean way); extending the fingerprint
to mask contents is deliberately rejected — it reintroduces an O(voxels) scan and a hash-then-use
TOCTOU no better than the fingerprint's snapshot-then-use.

Because the value rides on the `Plan`, it dies with the plan: there is no cache to invalidate, no
key to compare, and no process-wide state. Structure edits in the GUI or CLI always go through a
plan reset (`resetPlan()`) before a new plan is built, so a plan always carries the margin of the
data it was built from; the fingerprint is belt-and-braces on top of that audit.

The two fallbacks in `computeTargetCoordsWithMargin()` (missing grid/structure set, and the
dilation finding no target voxels) are decided before carried coordinates are ever trusted as a
margin, because both return `m_targetCoords` itself — a carried margin must never be dilated a
second time, and an empty carried margin reproduces the old no-target outcome exactly.

**Measured effect** (Burdenko-001, TITAN RTX, 8 threads, interleaved reps against a freshly
built 08bfa51 binary with the same flags; dilations counted from the `Performing 3D dilation` lines
`dilateVoxels` prints) — *attributed, not reproducible by a single in-repo command*. Nothing in
`src/` or `apps/` times the `plan --from-rtplan` run or the `plan` + `arcSeq` workflow end to end:
`createPlan` in `apps/optirad_cli` carries no clock, and every elapsed-time line the CLI prints is a
single phase, never the workflow — the DAO progress table's `Time(s)` column (`ArcPipeline`'s refine
loop), `LeafSequencingPipeline`'s completion line, `OptimizationPipeline`'s and `LBFGSOptimizer`'s
optimize lines, `PencilBeamEngine`'s model-preparation and direct-dose lines, and
`CudaFluenceBackend`'s CSR-build line. None of them spans `plan` or `plan` + `arcSeq`, and the GUI's
"Plan created in Ns" status is not the CLI. Both seconds columns therefore came from an external
shell timer around the run, and the "before" column additionally needs revision 08bfa51 checked out
and rebuilt. What *is* reproducible from the current tree is the **dilation counts** — `dilateVoxels` prints one
`Performing 3D dilation` line per actual dilation, so counting those lines over the same two
workflows reproduces 5 → 1 — and that is the claim the change rests on. Treat the seconds as history,
not as a regression target:

| Workflow | Dilations before | after | Wall time before | after |
|---|---|---|---|---|
| `plan --from-rtplan` | 1 | 1 | 4.76–4.90 s | 4.81–4.96 s (unchanged) |
| `plan --from-rtplan` + `arcSeq --dao-iter 1` (4 DAO stages) | 5 | 1 | 70.5–71.9 s | 64.2–65.0 s |

The DAO run is where the gain is: `runProgressive` rebuilds the control point STF once per
resolution stage, and each rebuild re-dilated the identical 2,236,937-voxel margin (~1.5 s each).
With the margin carried on the plan, the whole workflow dilates once: 5 → 1 at 4 stages, and 7 → 1
at 6 stages (`--dao-coarsest 103`), verified by counting `dilateVoxels` invocations in the CLI log.
The saving is ~6.5 s of ~70 s, and scales with the number of DAO resolutions.

Peak RSS of the full DAO run costs **more** than the baseline, not less: 5 interleaved reps
against a freshly built 08bfa51 binary (same machine, same flags, 0.2 s VmHWM sampling) give
+63 to +82 MB per run (median +74). That is the carried margin itself — 2,236,937 × 24 B of
`Vec3` ≈ 54 MB retained on the `Plan`, plus allocator overhead — and it is the honest price of
the pattern: bounded by the plan count, and it dies with the plan. A GUI session holding N
parked plans holds N × ~54 MB of carried margins (plans die at `resetPlan()`, `resetAllDoses()`
and patient switches; `ImportedPlanDoseView` can install several built plans per import). Storing
voxel indices (8 B/voxel, reconverted in the generator) or a `shared_ptr<const std::vector<Vec3>>`
so parked plans share one buffer would shrink or share that cost — a separate decision, not
implemented here. What *is* gone is the rejected singleton design's ~128 MB permanent input-copy
tax: the value lives only on the plan that owns it. (An earlier claim of −86 MB was measured
against a mislabelled baseline binary — a build of the rejected singleton, not 08bfa51 — and is
withdrawn.)

DAO objective, gradient-norm and MU values are bit-identical before and after; only the elapsed
time column of the optimizer table moves.

Earlier profiling reported two ~25 s dilations inside `plan --from-rtplan`. That does not reproduce
after the VoxelDilation rewrite: the path dilates once. The remaining duplication is per DAO
stage, which is what this pattern removes.

## Usage Example

```cpp
// Create generator
PhotonIMRTStfGenerator gen(0.0, 40.0, 360.0, 7.0, isocenter);
gen.setMachine(machine);
gen.setFieldSize({100.0, 100.0});
gen.setRadiationMode("photons");

// Optional: set couch angles (paired with gantry)
gen.setCouchAngles({0, 0, 10, 10, 20, 20, 30, 30, 0});  // explicit list
// Or: gen.setCouchAngles(0.0, 5.0, 45.0);                // start/step/stop

// Set target voxels for target-aware ray generation
std::vector<Vec3> targetCoords;
for (auto idx : targetStructure->getVoxelIndices()) {
    targetCoords.push_back(grid.voxelToPatient(indexToVec3(idx)));
}
gen.setTargetVoxelCoords(targetCoords);
gen.setCTResolution(grid.getSpacing());

// Generate full STF
Stf stf = gen.generateStf();
stf.printSummary();
// Output: numBeams, total rays, total bixels per beam
```

## Integration with Pipeline

The steering module sits between plan creation and dose calculation:

```
Plan (with StfProperties)
    │
    ▼
PhotonIMRTStfGenerator::generateStf()
    │
    ▼
Stf (beams with rays)
    │
    ▼
DoseCalculationPipeline::run(plan, stf, ...)
  └─ PencilBeamEngine::buildFluenceModel() → FluenceDoseOperator
```

For phase-space machines, the steering module is bypassed — `PhaseSpaceBeamSource` directly provides beam geometry.

## Related Documentation

- [Core Module](core.md) — STF, Beam, Ray, StfProperties data structures
- [Geometry Module](geometry.md) — VoxelDilation for target margin expansion
- [Dose Module](dose.md) — Uses Stf as input for dose calculation
