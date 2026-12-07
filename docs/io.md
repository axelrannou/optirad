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

#### Conditional Compilation

When DCMTK is not available (`OPTIRAD_HAS_DCMTK` not defined), the importer provides stub implementations that log an error and return nullptr.

### DicomExporter

Exports treatment plan and dose data to DICOM-RT format.

```cpp
class DicomExporter {
    bool exportRTPlan(const Plan& plan, const std::string& outputPath);
    bool exportRTDose(const DoseMatrix& dose, const std::string& outputPath);
};
```

RT Plan export (IMRT step-and-shoot) writes `BeamMeterset` in machine MU per fraction:
segment weights deliver the whole course and are multiplied by `Plan::machineMuPerWeight()`
= 100 × (SAD / 1000 mm)² / fractions (matRad photon calibration). Control point
`CumulativeMetersetWeight` values stay relative to `FinalCumulativeMetersetWeight`.
VMAT RT Plan export is not implemented yet.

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

#### MLC section

Both machine schemas carry an optional `"MLC"` object (`num_leaves`, `leaf_width_mm`,
`num_inner_pairs`, `max_travel_mm`, `interdigitation`, `leaf_position_resolution_mm`,
`tongue_and_groove_width_mm`, `leaf_tip_radius_mm`, `leaf_transmission`). `leaf_transmission` is the
**primary** photon transmission fraction through closed leaf material at the beam energy
(0.018 = 1.8 % for 6 MV Varian dual-stack MLCs); it is applied by **both** delivery modes — the VMAT
deliverable-dose model as `T + f (1 - T)` on each bixel's geometric open fraction f, and the SMLC one as
`T * MU_beam + (1 - T) * w_del` on the sequenced weight (see [Sequencing Module](sequencing.md)).
It is *not* an interleaf-leakage term — leakage and tongue-and-groove shielding are not modelled —
and a missing key means 0 (perfect blocking). The loader rejects a value that is not finite or outside
[0, 1) (JSON accepts `NaN`/`Infinity` literals, whose range comparisons are all false) with an error
naming the machine file.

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
