# I/O Module (`optirad_io`)

The I/O module handles data import and export: DICOM-RT file processing, RT-STRUCT parsing, and machine configuration loading.

**Library:** `optirad_io`  
**Dependencies:** `optirad_core`, `optirad_geometry`, `nlohmann_json`  
**Optional:** DCMTK (DICOM support), TBB (parallel RT-STRUCT parsing)

## Files

| File | Description |
|------|-------------|
| `IDataImporter.hpp` | Abstract importer interface |
| `IDataExporter.hpp` | Abstract exporter interface |
| `DicomImporter.hpp/cpp` | DICOM import (DCMTK-based) |
| `DicomExporter.hpp/cpp` | DICOM RT export |
| `RTStructParser.hpp/cpp` | RT-STRUCT file parser |
| `MachineLoader.hpp/cpp` | Machine JSON loader |

## Interfaces

### IDataImporter

Abstract interface for data import.

```cpp
class IDataImporter {
public:
    virtual ~IDataImporter() = default;
    virtual bool canImport(const std::string& path) const = 0;
    virtual std::unique_ptr<Patient> importPatient(const std::string& path) = 0;
    virtual std::unique_ptr<StructureSet> importStructures(const std::string& path) = 0;
};
```

### IDataExporter

Abstract interface for data export.

```cpp
class IDataExporter {
public:
    virtual ~IDataExporter() = default;
    virtual bool exportDose(const DoseVolume& dose, const std::string& path) = 0;
    virtual bool exportPlan(const Plan& plan, const std::string& path) = 0;
};
```

## Classes

### DicomImporter

DICOM-RT importer using the DCMTK library. Handles all four standard DICOM-RT object types.

**Inherits:** `IDataImporter`

```cpp
class DicomImporter : public IDataImporter {
    // IDataImporter overrides
    bool canImport(const std::string& path) const override;
    std::unique_ptr<Patient> importPatient(const std::string& path) override;
    std::unique_ptr<StructureSet> importStructures(const std::string& path) override;

    // Full import — loads everything from a DICOM directory
    std::unique_ptr<PatientData> importAll(const std::string& dirPath);

    // Individual loaders
    bool loadDirectory(const std::string& dirPath);
    bool loadCTSeries(const std::string& dirPath);
    bool loadRTStruct(const std::string& filePath);
    bool loadRTPlan(const std::string& filePath);
    bool loadRTDose(const std::string& filePath);

    std::unique_ptr<Volume<int16_t>> importCTVolume();
    std::unique_ptr<StructureSet> importStructuresWithContours();
};
```

#### Supported DICOM Types

| DICOM Type | SOP Class UID | Description |
|------------|---------------|-------------|
| CT Image Storage | `1.2.840.10008.5.1.4.1.1.2` | CT slices (HU values) |
| RT Structure Set | `1.2.840.10008.5.1.4.1.1.481.3` | ROI contours |
| RT Plan | `1.2.840.10008.5.1.4.1.1.481.5` | Treatment plan parameters |
| RT Dose | `1.2.840.10008.5.1.4.1.1.481.2` | Dose distribution |

#### Import Pipeline

```
DICOM Directory
    │
    ├── loadDirectory()          → Scan and classify DICOM files
    │
    ├── loadCTSeries()           → Sort slices by position, build 3D volume
    │   └── importCTVolume()     → Create Volume<int16_t> with Grid
    │
    ├── loadRTStruct()           → Parse RT-STRUCT file
    │   └── importStructuresWithContours() → Create StructureSet with contours
    │
    ├── loadRTPlan()             → Parse beam parameters (optional)
    │
    └── loadRTDose()             → Parse dose grid (optional)
```

The `importAll()` convenience method executes the full pipeline and returns a complete `PatientData` object with HU→ED conversion already applied.

The GUI Patient panel imports in background stages: **CT + RTDOSE**, then
**structures** (including BODY generation and rasterization), then **RTPLAN**
(including beam and delivery preparation). Each completed stage is published on
the GUI thread, so images can be inspected while the remaining data loads.
The import dialog closes when loading starts; stage bars and the current operation
remain visible in the Patient panel. Planning tasks and repeat imports are blocked
until loading finishes. A failed image import preserves the previous patient;
failures in later stages keep the data already loaded and report the error.

For staged callers, `importImages(dirPath, status)` returns CT/patient data and
caches RTDOSE for `takeImportedDose()`. Next,
`importPreparedStructures(ct, status)` returns the rasterized structure set, and
`importRTPlan()` reads the optional plan. The optional status callbacks describe
the current operation; stages without measurable progress use animated bars.

When an RTDOSE is imported, `DicomContext` also records its identity and integrity attributes —
`rtDoseSOPInstanceUID`, `rtDoseFrameOfReferenceUID`, `rtDoseReferencedRTPlanUID`,
`rtDoseDoseType`, `rtDoseDoseUnits`, `rtDoseDoseSummationType`, and `rtDoseDoseGridScaling` together
with `rtDoseHasDoseGridScaling` (false when the tag is absent, since the importer's 1.0 is only a
default). These feed the RTDOSE integrity gate of `EffectiveOutputCalibration`
(`src/validation/`), which refuses to treat an RTDOSE that references a different plan, has a
non-PHYSICAL dose type, dose units other than GY, or lacks `DoseGridScaling` as a calibration
reference. A second gate arm, `checkPrescriptionSanity()`, runs on the loaded dose grid at the
panel call site and refuses an RTDOSE whose maximum is below 90 % of the plan prescription
(partial/boost-only grids; see `docs/gui.md`).

`importRTPlan()` also cross-checks the fraction count when the first FractionGroup carries
`DosePerFraction` (300A,0087): if `TargetPrescriptionDose / DosePerFraction` disagrees with
`NumberOfFractionsPlanned` by more than 1 %, a warning is pushed to `ImportedPlan::warnings`
(surfaced by the Patient panel through `Logger::warn`). This is the Burdenko-019 class — a header
count of 3 against a 67.65 Gy prescription at 2.04 Gy/fraction, which scales every delivered dose
because `machineMuPerWeight` divides by the fraction count. The importer **never** corrects the
count: choosing between the header and the prescription arithmetic is a clinical decision. The plan
label (free text such as `Arc3_2Gy_33Fr:1`) is deliberately not parsed, and the RT Frame of
Reference Sequence `PlannedFrameCount` is not used (absent from the cohort and from this DCMTK's
dictionary). No RTPLAN in the Burdenko cohort carries 300A,0087, so this check never fires on the
cohort; it guards future/vendor-compliant imports.

Known false-refuse case for the prescription-sanity arm: a multi-course plan whose
`TargetPrescriptionDose` covers one course while the RTDOSE sums the whole course (or the reverse)
trips the 90 % floor and is refused. For calibration purposes that verdict is arguably correct —
the gate compares the grid against the prescription it can actually see, and a mismatch between
those two scopes means the reference is not the plan's full-course dose.

#### Conditional Compilation

When DCMTK is not available (`OPTIRAD_HAS_DCMTK` not defined), the importer provides stub implementations that log an error and return nullptr.

### DicomExporter

Exports treatment plan and dose data to DICOM-RT format.

```cpp
class DicomExporter : public IDataExporter {
    bool exportRTPlan(const Plan& plan, const Stf& stf,
                      const std::vector<LeafSequenceResult>& sequences,
                      const DicomContext& context, const std::string& outputDir,
                      std::string* outSOPInstanceUID = nullptr) override;
    bool exportVmatPlan(const Plan& plan, const ArcSequenceResult& sequence,
                        const DicomContext& context, const std::string& outputDir,
                        std::string* outSOPInstanceUID = nullptr);
    bool exportRTDose(const DoseMatrix& dose, const DicomContext& context,
                      const std::string& outputDir, const std::string& label = "",
                      const std::string& referencedRTPlanSOPInstanceUID = "");
    static std::string generateUID();
};
```

Both RT Plan exports run a presence check over the mandatory type 1/2 attributes
they intend to write (dataset level, per beam, per control point) before saving and
refuse the file if any is missing — `putAndInsert*` return codes are not checked at
the call sites.

Both RT Plan exports — the static/SMLC path (`exportRTPlan`) and the dynamic/VMAT
path (`exportVmatPlan`) — emit the same conformance modules, built by three shared
file-local helpers in `DicomExporter.cpp` so the two paths cannot drift:

* `writeToleranceTableSequence` — `ToleranceTableSequence` (300A,0040): table 1
  labelled `OptiRad`, gantry/collimator 0.1°, couch 1°, MLCX 2 mm, jaws 1 mm.
* `writePatientSetupSequence` — `PatientSetupSequence` (300A,0180): setup 1,
  label and `PatientPosition` (0018,5100) copied from `DicomContext::patientPosition`.
  That field is filled by the **single** read of the tag in the import, in
  `DicomImporter::importCTVolume()` *after* the CT series has been sorted by
  slice position, which also feeds `Grid::setPatientPosition`; `importPatient()`
  deliberately does not read the tag. The two consumers can therefore never
  disagree (empty → `HFS`). The exporter never invents a position: asserting
  `HFS` for an FFS/HFP patient would be a wrong value on a treatment file, not a
  missing one.
* `writeDoseReferenceSequence` — `DoseReferenceSequence` (300A,0010): a
  `COORDINATES`/`TARGET` reference at the isocenter (`isocenterDS`, from
  `StfProperties::isoCenters`) carrying `TargetPrescriptionDose`. Conditional on a
  positive prescription: `TargetPrescriptionDose` is type 1C under
  `DoseReferenceType` `TARGET`, so an empty prescription would produce a
  non-conformant item and the sequence is omitted instead.

Every `BeamSequence` item of both exports then carries
`ReferencedToleranceTableNumber` = 1 and `ReferencedPatientSetupNumber` = 1, and the
presence check (`kRtPlanTopLevelTags` / `kRtPlanBeamTags`) enforces all of them. The
content is identical for the two paths: the tolerance values describe machine
delivery accuracy, not the delivery technique, and a static plan's beams share the
one setup and the one isocenter reference just as a dynamic plan's arcs do.

Both exports write `RTPlanGeometry` = `PATIENT`, for which `ReferencedStructureSetSequence`
is type 1C. It is written from `DicomContext::rtStructSOPInstanceUID`; when the context
carries none (a standalone export with no import to reference), the file is still written
but a warning is logged, because conformance checkers will flag the missing reference.

RT Plan export (IMRT step-and-shoot) writes `BeamMeterset` in machine MU per fraction:
segment weights deliver the whole course and are multiplied by `Plan::machineMuPerWeight()`
= 100 × (SAD / 1000 mm)² / fractions (matRad photon calibration). Control point
`CumulativeMetersetWeight` values stay relative to `FinalCumulativeMetersetWeight`.

VMAT RT Plan export (`exportVmatPlan`) writes one `BeamType DYNAMIC` beam per arc,
referenced from a single FractionGroup. Conventions — do not drift them without
checking `DicomImporter::importRTPlan` and `ImportedPlanConverter` (the round-trip
test `VmatExportTest` enforces them):

* **Meterset**: `FinalCumulativeMetersetWeight` = 1 and every CP
  `CumulativeMetersetWeight` is the normalized cumulative weight in [0, 1]
  (first CP 0, last CP 1 — normative PS3.3 C.8.8.14.1). Delivered MU at a CP is
  `BeamMeterset × weight`, so the FractionGroup `ReferencedBeamSequence`
  `BeamMeterset` carries each arc's machine MU per fraction (arc MU in weight
  units × `machineMuPerWeight()`), the same calibration as the static export.
* **Control points** use one of two layouts, selected by
  `DicomContext::vmatCentreAngleLayout` (CLI: `exportRTPlan --layout
  pair-boundary|centre-angle`):
  * **pair-boundary** (default): `2 × slices` CPs. CP 0 sits at the arc start
    angle (weight 0, first slice's aperture). For slice *k*, CP 2k+1 sits at
    the slice's end angle with its cumulative weight and its own aperture;
    CP 2k+2 repeats that angle and weight with slice k+1's aperture. The gantry
    holds at each boundary while the MLC moves at zero dose. This is the
    proven-round-trip layout: it reconstructs within DICOM DS field rounding
    (≤ 0.005 mm on leaf positions, ~1e-6 on normalized weights) under either
    aperture sampler.
  * **centre-angle** (Eclipse-compatible): `slices + 2` CPs — CP 0 at the arc
    start (weight 0, first slice's aperture), one CP per slice at its centre
    angle carrying the cumulative weight delivered through the slice, and a
    final CP at the arc stop (weight 1, last slice's aperture). Lossless
    re-import relies on the Voronoi sampler below; the export logs a warning.
* **Aperture sampling** in `ImportedPlanConverter::toArcSequence` is
  Voronoi/boundary-interval: each control point owns the gantry interval from
  the midpoint of the previous gap to the midpoint of the next one (first/last
  extending to the arc ends), and adjacent control points with identical
  apertures merge so each slice keeps one owner. The merge keys on the aperture
  alone (banks and jaws), so adjacent control points with identical apertures
  collapse into a single reconstructed slice even when their gantry angles
  differ; the reconstructed slice count can therefore be **lower** than
  `lround(span / controlPointSpacingDeg)`. A CP at a slice centre (the
  Eclipse N+2 layout) therefore owns exactly its slice instead of blurring two
  neighbours, and the pair-boundary layout reproduces the same slices the old
  midpoint sampler did. `toVmatSettings` derives the CP spacing from the same
  Voronoi tiling the sampler uses — total gantry travel divided by the number of
  non-degenerate slices — so the reported spacing and the reconstructed slices
  cannot disagree. Zero-travel boundary pairs add no travel, and the half-width
  steps at centre-angle arc ends are the first and last slices of that travel;
  for a non-uniform arc the value is the **mean** slice width, not a per-slice
  guarantee.
* **`VmatSettings::controlPointSpacingDeg` after an import is that MEAN
  delivered slice width, not a per-slice angular step — and it is the mean of
  the FINEST arc, not of every arc.** `VmatSettings` holds ONE scalar
  spacing for the whole plan, so `toVmatSettings` takes the **minimum across the
  arcs** of their per-arc means: the arc with the narrowest slices wins and the
  coarser arcs are simply not represented by the stored value. `ArcGeometry::
  controlPoints` uses that scalar to build a **uniform** grid of
  `lround(span / controlPointSpacingDeg)` slices per arc, so the grid is an
  **approximation** in two separate ways: for a non-uniform arc (its own mean is
  a mean, not a per-slice step), and for a **heterogeneous multi-arc plan**
  (a grid derived from one arc's mean cannot describe the others — a 358°/180
  arc alongside a 180°/90 arc stores 1.988889 deg, which builds 91 slices over
  the 180° arc rather than its delivered 90). In both cases the grid's slice
  count can differ from the number of slices the Voronoi sampler reconstructs,
  and its slice angles and widths are not the delivered ones. What IS delivered
  is unaffected: `toArcSequence` ignores the plan's grid and always reconstructs
  the RTPLAN's own slices, and `ArcPipeline::prepareSequence` builds the
  control-point STF from that sequence, so a grid disagreement means the plan's
  **settings** are an approximation, not that the computed dose is wrong.
  `ImportedPlanConverter::arcPlanMismatches` therefore asks whether the scalar
  could plausibly **be** this RTPLAN's spacing rather than whether it reproduces
  every arc's count. Per arc, the spacings that build its reconstructed count
  `n` over its span `s` form the interval `(s / (n + 0.5), s / (n - 0.5)]`
  (open above when `n == 1`, since the plan's grid never holds fewer than one
  control point). A spacing **outside every arc's interval** cannot have come
  from this RTPLAN and is reported as a `"the plan's X deg control point spacing
  builds K control points, the RTPLAN reconstructs M slices"` mismatch, naming
  the remedy — `plan --from-rtplan` / 'Apply RTPLAN settings', plus a specific
  value **only when one value satisfies all arcs at once** (the intersection of
  the intervals is non-empty); when the arcs' intervals are disjoint the message
  states that no single value reproduces them all, since recommending one arc's
  mean would break the others. A spacing **inside some arc's interval but not
  this arc's** is a `Logger::warn`, not a mismatch: that is the heterogeneous
  case, and the plan is legitimate. A spacing that differs from the derived mean
  but still builds the same grid count is silent: e.g. a 1.99 deg plan spacing
  against a 358°/180-slice arc (1.988889 deg mean) rounds to the same 180-point
  grid, while the 2.0 deg default builds 179 points, lies outside
  `(358/180.5, 358/179.5] = (1.98338, 1.99443]` and is flagged.
* **MLCX** `LeafJawPositions` = `[bankA…, bankB…]` in mm at isocenter, ordered
  like `LeafPositionBoundaries` (Leaf 1 first), 0.01 mm precision — identical to
  the static export and to what the importer reads. `ASYMX`/`ASYMY` positions are
  an **OptiRad artifact**: we do not model jaws, so they are synthesized to bound
  each aperture (ASYMX from the leaf tips, ASYMY from the leaf-stack boundaries),
  widened outward to the 0.01 mm grid so rounding can never clip the aperture.
* **Multi-arc** plans are multiple DYNAMIC beams in one FractionGroup, which is
  what the Eclipse plans in `data/dicom` do. There is no session representation to
  choose: the RT Plan IOD (PS3.3 A.20.3) has no session module — session
  structures belong to the Treatment Record IODs (C.8.8.19/C.8.8.21) — and
  `TreatmentSessionsSequence`, `SessionFractionSequence`,
  `ImagingMachineMetersetToleranceSequence` and `DeliveryType` are not keywords in
  the standard at all (absent from PS3.6 and pydicom's dictionary); DCMTK 3.6.6
  has no `DRTTreatmentSessionSequence` class outside ion beam. Tolerances use
  `ToleranceTableSequence` (gantry/collimator 0.1°, couch 1°, MLC 2 mm, jaws 1 mm
  — Eclipse's values). `TreatmentDeliveryType` (300A,00CE, type 3) is written as
  `TREATMENT`.
* Geometry (energy, dose rate, collimator angle, couch, isocenter) is written in
  CP 0 only; `GantryAngle` and `GantryRotationDirection` (CW/CC) are on every CP.
  FFF machines get `PrimaryFluenceModeSequence` NON_STANDARD/"FFF".
* The dose reference is a `COORDINATES`/`TARGET` point at the isocenter carrying
  `TargetPrescriptionDose`. `PlanningOrganDoseType` is not written: no such
  attribute exists in the current standard's group 300A dictionary (the only
  `*DoseType` attributes there are Beam, AlternateBeam, HighDoseTechnique and
  Reference), and the Eclipse plans in `data/dicom` do not carry it either.
* An arc whose slices carry zero MU is exported with all control points at weight
  1 (there is no dose to distribute); the exporter warns at export time.

### RTStructParser

Specialized parser for DICOM RT-STRUCT files. Extracts ROI definitions, contour data, and structure properties.

```cpp
class RTStructParser {
    std::unique_ptr<StructureSet> parse(const std::string& filePath);
};
```

**Internal operations:**
1. Extract ROI names and numbers from the RT-STRUCT
2. Parse contour sequences for each ROI (contour points in LPS coordinates)
3. Extract structure colors (RGB)
4. Determine structure type (TARGET/OAR/EXTERNAL) from DICOM RT ROI type or name heuristics

**TBB parallelism:** When TBB is available (`OPTIRAD_HAS_TBB`), structure parsing is parallelized across ROIs (and contours within an ROI) using `tbb::parallel_for`. DCMTK's item accessors (`getItem`, `findAndGet*`) lazily mutate internal list state and are **not** thread-safe, so the parser first walks each sequence sequentially and deep-copies every `DcmItem`; the parallel phase only touches these private copies. This keeps the speedup while guaranteeing that repeated parses of the same file are bit-identical (regression test: `tests/io/test_rtstruct_determinism.cpp`).

### MachineLoader

Loads machine configurations from JSON files. All methods are static.

```cpp
class MachineLoader {
    // Load by radiation mode + machine name (auto-detects path)
    static Machine load(const std::string& radiationMode,
                        const std::string& machineName,
                        const std::string& dataDir);

    // Load from explicit file path
    static Machine loadFromFile(const std::string& filePath);

    // Load using compiled-in default data dir (OPTIRAD_DATA_DIR)
    static Machine load(const std::string& radiationMode,
                        const std::string& machineName);
};
```

#### Machine Type Auto-Detection

The loader auto-detects the machine type based on the file system layout:

| Layout | Machine Type | Description |
|--------|-------------|-------------|
| `data/machines/machine_<mode>_<name>.json` | `Generic` | Single JSON file with pencil beam parameters |
| `data/machines/<name>/` (directory) | `PhaseSpace` | JSON config + IAEA phase-space files |

#### Generic Machine JSON Format

```json
{
  "meta": {
    "radiationMode": "photons",
    "SAD": 1000.0,
    "SCD": 500.0,
    "machineType": "Generic"
  },
  "data": {
    "energy": 6.0,
    "betas": [0.3252, 0.0160, 0.0051],
    "m": 0.0051,
    "output_cGy_per_MU": 1.0,
    "penumbraFWHMatIso": 5.0,
    "primaryFluence": [[0, 1.0], [50, 0.98], ...],
    "kernelPos": [0, 5, 10, ...],
    "kernel": [
      { "SSD": 900, "kernel1": [...], "kernel2": [...], "kernel3": [...] }
    ]
  },
  "constraints": { ... },
  "geometry": { ... }
}
```

#### Derived beam models (`inherits`)

A generic machine JSON may carry a top-level `"inherits": "<BaseName>"` key. The loader first loads
`machine_<mode>_<BaseName>.json` from the same folder (chains up to depth 4), then applies the child's
own `meta`/`data`/`constraints`/`MLC` keys **on top of the parent's values, per key** — nothing is
reset, so a child that defines only `data.output_cGy_per_MU` keeps the parent's kernels, fluences,
MLC geometry and constraints exactly. `meta` keys merge the same way: the child's `description` and
`name` replace the parent's, keys the child omits (e.g. `created_on`, `SCD`) survive from the parent.
Two shipped children use this: `TrueBeamSTx_6FFF` (overrides the beam mode and fluence/depth-dose
model) and `TrueBeamSTx_6X_2004` (overrides only the absolute output; see below).

#### Absolute output calibration (`output_cGy_per_MU`)

The pencil-beam kernels are normalized to unit integral and `Plan::machineMuPerWeight()` converts
weight units to machine MU with the matRad convention (1 weight unit per fraction = 100 MU at
SAD = 1000 mm), so the dose engine models a beam commissioned to **1 cGy per MU at reference by
construction**. A beam commissioned to a different output needs the optional `output_cGy_per_MU`
key: the machine output in cGy per MU at the reference depth and field, divided by that 1 cGy/MU
convention. It lives in `data` next to `energy`/`betas`/`m` in the generic schema (it is a
`MachineData` property); the phase-space schema carries the same key as `machine.output_cGy_per_MU`
next to the other beam properties.

* **Default 1.0** (key absent): every existing machine file, golden anchor and patient result is
  bit-identical, because multiplying by exactly 1.0 is bit-exact at every step of the dose math.
* **Validation**: the loader rejects a value outside **[0.5, 2.0]** with an error naming the file and the
  key. The realistic failure modes are a decimal-place slip (0.0876 for 0.876, which would silently scale
  every dose by an order of magnitude), a zero or negative output, and a non-numeric value — the last two
  are caught by the range gate and a `type_error` wrapper respectively. `NaN`/`Infinity` never reach the
  gate from a file: strict `json::parse` rejects both literals with `parse_error.101` before any key is
  read. The gate still tests finiteness because `MachineData` can be populated programmatically, bypassing
  the parser.
* **Semantics**: the factor multiplies every gray the dose engine produces — optimization objectives,
  delivered VMAT dose, SMLC deliverable dose and the direct-deposition path alike — because the
  objectives are in Gy against a prescription in Gy, so a wrong Gy/MU makes the optimizer converge to
  the wrong absolute dose too. It never touches the MU bookkeeping: `machineMuPerWeight()`, reported
  MU, delivery timing, the DICOM meterset values and the leaf-speed/MU-rate bounds stay in machine MU.
  See [Dose Calculation Module](dose.md#absolute-mu-calibration) for where it is applied.

A value other than 1.0 is a **commissioning measurement**, not a tuning knob: it should come from a
calibrated ionization-chamber output measurement of that beam. The other shipped machine files omit the
key (= 1.0); the 0.876 inferred for a 2004-era 6 MV SRS beam during an audit is *not* a recommendation
to ship it.

The one shipped file that carries the key is `machine_photons_TrueBeamSTx_6X_2004.json`, a cohort-
estimated value rather than a commissioning measurement: an `inherits` child of `TrueBeamSTx_6X`
that restates only `output_cGy_per_MU: 0.900`, the median per-plan effective output (std 0.0094,
23/24 plans within ±2 %) estimated with the Q2 estimator (`EffectiveOutputCalibration`) over a 24-plan
vendor-RTDOSE cohort. *The 24-plan subset is attributed*: `data/dicom/` holds **30** Burdenko plans,
every one of them carrying RTDOSE + RTPLAN + RTSTRUCT, every one with a parseable
`TargetPrescriptionDose` and a readable RTDOSE maximum, so no completeness test selects 24 of them.
One filter does reproduce the count exactly — restricting to **3-arc** plans leaves precisely 24, all
of them 6-beam — but nothing in the tree records that as the criterion, so treat it as a candidate
reading, not as the documented filter. What the data on disk does establish: RTPLAN
`InstanceCreationDate` spans **2004-05-06 to 2005-10-21** (May 2004, not August), prescriptions run
**36.9 to 67.65 Gy** (not 69.1), and `NumberOfBeams` per fraction group is 5, 6 or 7. The machine is
named in the data, but as **`TrueBeamSN3221`** (beam-level `TreatmentMachineName`, all 30 plans) —
which says TrueBeam, not "STx"; the STx part is *attributed*. The "2–4 arcs" claim **is** verifiable:
`RTPlanRoboticArmSequence` is absent, but the number of `DYNAMIC` entries in `BeamSequence` is 2, 3 or
4 (1, 24 and 5 plans respectively) and agrees with every plan's free-text `RTPlanLabel`. The
"no dependence on beam count, dose level or date" finding cannot be re-derived, because the subset it
was measured on cannot be recovered. Applying the
per-patient factors moved median gamma(3 %/3 mm) from 87.35 % to 98.85 % (computed with per-patient
factors; the single cohort median will score slightly differently). *The cohort figures in this
paragraph are attributed, not reproducible by a single in-repo command* — regenerate the calibration
by running the per-plan estimator over the cohort (import each patient, run "Compute dose from RTPLAN
leaves", read the logged factor, take the median); the gamma figures additionally need
`optirad_validate` against each vendor RTDOSE. The file is offered as a
starting point for plans on that machine era; **per-plan Q2 estimation is still recommended** and the
value has not been checked against an ionization-chamber commissioning measurement.

#### Density curve (`hu_to_red`)

A machine file may replace the code's HU → relative-electron-density mapping. The key is an optional
`hu_to_red` array of `{"hu": <int>, "red": <double>}` knots, ascending in `hu`, at least two of them;
it lives in `data` in the generic schema and in `machine` in the phase-space schema, exactly like
`output_cGy_per_MU` above, and is a `MachineData` property (`MachineData::huToRed`).

```json
"data": {
  "hu_to_red": [
    {"hu": -1000, "red": 0.001},
    {"hu":    0, "red": 1.000},
    {"hu": 1000, "red": 1.400}
  ]
}
```

* **Key absent → the shipped curve.** Every shipped machine file omits it, so every existing patient
  result, golden anchor and PDD is bit-identical. The curve type is `HuToRedCurve`
  (`src/core/HuToRedCurve.hpp`); the shipped instance is `HuToRedCurve::defaultCurve()`.
* **Validation**, by `HuToRedCurve::fromKnots`, with an error naming the file and the key: fewer than
  two knots, `hu` not strictly ascending (duplicates included), `hu` outside the int16 range a CT
  stores HU in, `red` non-finite, `red` outside **(0, 2.0]**, `red` decreasing from one knot to the
  next (plateaus are legal), and a curve whose densest knot is below RED 1.0. The bounds are a
  constraint on the input, not a measurement of which tissues exist: the densest material a
  diagnostic CT resolves in a patient is cortical bone at RED ≈ 1.4, so the realistic failure being
  refused is a decimal-place slip (1.4 written 14.0, or 1.4 written 0.14), which would move every
  radiological depth by an order of magnitude while still looking like a curve. The last two checks
  are what keep a patient surface reachable at all: HU is defined from attenuation relative to
  water, so a curve that never reaches RED 1.0 maps water below water and contradicts the definition
  of its own input. The lower bound is exclusive because a density of exactly 0 is invisible to ray
  tracing; see [Core Module](core.md) for why the shipped floor is 0.001. A non-integer `hu` is
  refused rather than truncated, and the int16 range is checked on the JSON integer before it is read
  into an `int`, because a value that wraps *into* the accepted band would otherwise dose on a knot
  nobody wrote.
* **Semantics**: the curve replaces the density the patient's CT is mapped to, so it changes radiological
  depth, attenuation, the geometric surface and every dose number. The engine aligns the patient's ED
  volume with the machine's curve at dose time and skips the pass when the volume already carries it.
  The re-conversion is one branchless pass over the CT: *attributed, not reproducible by an in-repo
  command* — measured once on a 51.9 M-voxel head CT (Burdenko-001) with a scratch harness that imports
  the CT and times `PatientData::applyElectronDensityCurve` directly and inside
  `PencilBeamEngine::buildFluenceModel`: ~14 ms for a refill, ~0.3 µs for the no-op branch, and ~32 ms
  added to a ~909 ms fluence-model build (the refill plus the CUDA ray-tracer's density re-upload).
  The no-op is why every shipped machine pays nothing. See [Core Module](core.md) for the curve itself.
* **This is not a commissioned mapping.** A curve carried by a machine file has the same generic,
  uncalibrated status as the shipped one and does not acquire validity by having been written down;
  the loader logs which of the two it is using, in those words. The canonical statement of the status
  is [Core Module — HU → Electron Density Conversion](core.md).
* **The curve defines the patient surface, and that coupling is load-bearing.** The density threshold
  that sets the surface, the HU it crosses under the shipped curve and the kernel-SSD granularity that
  makes the crossing audible in the dose are stated once in
  [Dose Module — Requirements carried into the collapsed-cone work](dose.md). A machine-supplied curve
  inherits that coupling exactly as it inherits the curve's status, which is why it is not a cosmetic
  setting; anyone changing one should read that section first.

No shipped machine file carries the key. To exercise it, copy a generic machine JSON and add the
array; the loader's log line says which curve that machine will dose on.

#### MLC section

Both machine schemas carry an optional `"MLC"` object (`num_leaves`, `leaf_width_mm`,
`num_inner_pairs`, `max_travel_mm`, `interdigitation`, `leaf_position_resolution_mm`,
`tongue_and_groove_width_mm`, `leaf_tip_radius_mm`, `leaf_transmission`,
`apply_leaf_transmission`). `leaf_transmission` is the **primary** photon transmission fraction
through closed leaf material at the beam energy (0.018 = 1.8 % for 6 MV Varian dual-stack MLCs). It is
**data only**: the dose engines apply it only when the file also sets `"apply_leaf_transmission": true`
(`MachineGeometry::effectiveLeafTransmission()`), which is **off by default** — see
[Sequencing Module](sequencing.md#leaf-transmission--opt-in-model-for-both-delivery-modes). When opted
in, **both** delivery modes model it: the VMAT deliverable-dose model as `T + f (1 - T)` on each
bixel's geometric open fraction f, and the SMLC one as `T * MU_beam + (1 - T) * w_del` on the
sequenced weight. It is *not* an interleaf-leakage term — leakage and tongue-and-groove shielding are
not modelled — and a missing `leaf_transmission` key means 0 (perfect blocking). The loader rejects a
value that is not finite or outside [0, 1) (JSON accepts `NaN`/`Infinity` literals, whose range
comparisons are all false) with an error naming the machine file, whether or not the switch is on.

The shipped `machine_photons_Generic.json` and `machine_photons_TrueBeamSTx_6X.json` carry
`leaf_transmission: 0.018` with `"apply_leaf_transmission": false`. Set the switch to `true` in a
machine file to enable the model for that machine.

#### Phase-Space Machine Layout

```
data/machines/Varian_TrueBeam6MV/
├── machine.json                 # Machine configuration
├── beam1.IAEAheader             # IAEA header file
├── beam1.IAEAphsp               # IAEA binary phase-space data
├── beam2.IAEAheader
├── beam2.IAEAphsp
└── ...
```

## Usage Example

```cpp
// Import DICOM
DicomImporter importer;
if (importer.canImport("/path/to/dicom")) {
    auto patientData = importer.importAll("/path/to/dicom");
}

// Load machine
auto machine = MachineLoader::load("photons", "Generic");
auto psMachine = MachineLoader::load("photons", "Varian_TrueBeam6MV");
```

## Related Documentation

- [Core Module](core.md) — PatientData, Machine structures populated by IO
- [Phase-Space Module](phsp.md) — IAEA file format details for phase-space machines
